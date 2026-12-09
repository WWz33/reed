//! `reed index`: build a CSI (default) or TBI index for an existing BGZF
//! VCF, like `bcftools index` (02-cli.md §1).
//!
//! Parallel (03-performance.md O4): the reader cuts BGZF chunks and records
//! each block's `(compressed, inflated)` sizes; workers inflate the chunk and
//! walk its record starts, converting each to a virtual offset; the ordered
//! sink adds the records in chunk order (`Indexer::add` stays serial but
//! cheap). A record's chunk runs from its start to the next record's start —
//! the convention the sequential scan and the filter writer share.

// Casts in this file are bounded by construction: Carried record prefixes are bounded by the 1 GiB record ceiling.
#![allow(clippy::cast_possible_truncation)]

use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use reed_core::{ChunkId, ContigId};
use reed_engine::error::EngineError;

use crate::context::RunContext;

use reed_engine::frame_chain::{FrameChain, SharedChain};
use reed_engine::pipeline::{ChunkJob, OrderedSink, run};
use reed_io::bcf::{FrameStep, frame_chunk, record_len, record_site};
use reed_io::chunk::framing::RecordFraming;
use reed_io::chunk::{ChunkBytes, inflate_chunk};
use reed_io::vcf::fixed::parse_pos1;
use reed_io::vcf::line::LineRef;
use reed_io::vcf::site::{ContigTable, indexed_span_len};
use reed_io::write::index::Indexer;

pub use reed_io::write::index::WriteIndex;

/// A transport-layer failure inside the index driver.
fn job(err: reed_io::IoError) -> EngineError {
    EngineError::from(err)
}

/// Result of `reed index`.
#[derive(Clone, Debug, Default)]
#[non_exhaustive]
pub struct IndexOutcome {
    /// Index written.
    pub path: PathBuf,
    /// Records indexed.
    pub n_records: u64,
    /// The engine run's stage metrics (the `--timing` renderer, V25-08b).
    pub metrics: reed_engine::metrics::StageMetrics,
}

/// One record start (in chunk order).
#[derive(Clone, Copy, Debug)]
pub(super) struct RecordStart {
    tid: ContigId,
    pos1: u64,
    ref_len: u32,
    /// Virtual offset of the record's first byte.
    voff: u64,
}

/// A record prefix that may end mid-column, carried to the reducer
/// undecoded (doc_v10 D10-5): workers never parse a fragment whose bytes
/// are not yet whole — the reducer decodes the assembled record exactly
/// once.
#[derive(Clone, Debug)]
pub(super) struct CarriedLine {
    /// Virtual offset of the record's first byte.
    pub voff: u64,
    /// The record's leading bytes so far.
    pub bytes: Vec<u8>,
}

/// A chunk's first line: either already decoded (BCF, where the frame chain
/// guarantees the record's bytes are whole) or carried undecoded (text,
/// where the line may end mid-column).
pub(super) enum HeadEntry {
    /// Decoded on the worker because the record completed within the chunk.
    Decoded(RecordStart),
    /// Carried for the reducer to decode once the record is whole.
    Carried(CarriedLine),
}

/// A chunk's slice of the record-start sequence.
#[derive(Default)]
pub(super) struct IndexPartial {
    /// The chunk's first line (a fresh record, or the tail of one that
    /// started earlier).
    head: Option<HeadEntry>,
    /// Records that start and end in the body (complete lines: decoded on
    /// the worker).
    body: Vec<RecordStart>,
    /// The trailing partial line, carried undecoded (it starts a record but
    /// its columns may not all be present yet).
    tail: Option<CarriedLine>,
}

/// Worker scratch.
struct IndexScratch {
    inflater: reed_io::bgzf::inflate::Inflater,
    text: Vec<u8>,
    contigs: ContigTable,
}

/// Maps inflated-text offsets back to virtual offsets through the chunk's
/// block table (doc_v28 V28-27: the walk lives in reed-io's BGZF addressing).
type VoMap<'a> = reed_io::bgzf::address::BlockTable<'a>;

/// Decodes one complete record line into its start entry (the worker's body
/// path and the reducer's carried-fragment path share this).
fn decode_record(
    record: &[u8],
    voff: u64,
    contigs: &mut ContigTable,
) -> Result<RecordStart, EngineError> {
    let Some(lr) = LineRef::parse(record) else {
        return Err(EngineError::job("record line has fewer than 8 columns"));
    };
    let Some(tid) = contigs.id_of(lr.chrom()) else {
        return Err(EngineError::job(format!(
            "{}: contig is not declared in the header",
            String::from_utf8_lossy(lr.chrom())
        )));
    };
    let pos1 = parse_pos1(lr.pos_text(), lr.chrom()).map_err(EngineError::from)?;
    // (doc_v20 S42) the indexed span follows INFO/END for symbolic ALTs
    // (htslib's r_len), so `-r` queries find spanning deletions; the BCF
    // index path reads rlen from the file bytes instead (record_site).
    let ref_len = u32::try_from(indexed_span_len(
        pos1,
        lr.reference(),
        lr.alts(),
        lr.info_text(),
    ))
    .unwrap_or(1)
    .max(1);
    Ok(RecordStart {
        tid,
        pos1,
        ref_len,
        voff,
    })
}

/// The chunk job: inflate → walk record starts → virtual offsets.
///
/// Fragment ownership follows doc_v10 N5: a line that may be incomplete
/// (the chunk's head/tail) is carried as bytes + start offset and decoded
/// by the reducer, once its bytes are whole. Only complete body lines are
/// decoded here.
struct IndexJob {
    contig_names: Arc<[Vec<u8>]>,
}

impl ChunkJob for IndexJob {
    type Partial = IndexPartial;
    type Scratch = Option<IndexScratch>;

    fn run_chunk(
        &self,
        chunk: &ChunkBytes,
        _body: &[u8],
        scratch: &mut Self::Scratch,
    ) -> Result<Self::Partial, EngineError> {
        let scratch = scratch.get_or_insert_with(|| IndexScratch {
            inflater: reed_io::bgzf::inflate::Inflater::new(),
            text: Vec::new(),
            contigs: ContigTable::new(self.contig_names.iter().cloned()),
        });
        let view = {
            let IndexScratch { inflater, text, .. } = scratch;
            inflate_chunk(chunk, inflater, text).map_err(job)?
        };
        let map = VoMap::new(&chunk.blocks);
        let chunk_start = chunk.compressed_start;
        let contigs = &mut scratch.contigs;
        let mut partial = IndexPartial::default();

        // The head fragment: carried, never decoded (it may end mid-column
        // and may be the tail of a record that started earlier).
        if let Some(head) = view.head.clone() {
            let bytes = &view.text[head.clone()];
            if !bytes.is_empty() {
                partial.head = Some(HeadEntry::Carried(CarriedLine {
                    voff: map.voff(chunk_start, head.start).raw(),
                    bytes: bytes.to_vec(),
                }));
            }
        }
        let body = view.body.clone();
        // Body lines, one at a time (complete by construction).
        let mut off = body.start;
        while off < body.end {
            let rest = &view.text[off..body.end];
            let nl = rest.iter().position(|&b| b == b'\n').unwrap_or(rest.len());
            let record = &rest[..nl];
            if !record.is_empty() {
                partial.body.push(decode_record(
                    record,
                    map.voff(chunk_start, off).raw(),
                    contigs,
                )?);
            }
            off += nl + 1;
        }
        // The trailing partial line: carried, never decoded (it starts a
        // record but its columns may not all be present yet).
        if let Some(tail) = view.tail.clone() {
            let bytes = &view.text[tail.clone()];
            if !bytes.is_empty() {
                partial.tail = Some(CarriedLine {
                    voff: map.voff(chunk_start, tail.start).raw(),
                    bytes: bytes.to_vec(),
                });
            }
        }
        Ok(partial)
    }

    fn run_seam(
        &self,
        _id: ChunkId,
        _line: &[u8],
        _scratch: &mut Self::Scratch,
    ) -> Result<Self::Partial, EngineError> {
        // The reducer assembles and decodes the crossing record itself from
        // the carried head/tail fragments (N5), so the engine-stitched line
        // needs no work here. The engine's stitcher still runs — it is what
        // rejects an unterminated final record (doc_v9 D9-3) and caps a
        // pathological newline-free fragment at MAX_RECORD_BYTES, which
        // bounds the sink's carry too (its fragment sees the same bytes
        // first).
        Ok(IndexPartial::default())
    }
}

/// The BCF index job: same entries as the text job, but the framing walks
/// length prefixes and the chain carries the crossing record's start.
pub(super) struct BcfIndexJob {
    chain: SharedChain,
}

impl ChunkJob for BcfIndexJob {
    type Partial = IndexPartial;
    type Scratch = ();

    fn framing(&self) -> RecordFraming {
        RecordFraming::Raw
    }

    fn run_chunk(
        &self,
        chunk: &ChunkBytes,
        text: &[u8],
        _scratch: &mut Self::Scratch,
    ) -> Result<Self::Partial, EngineError> {
        let chunk_id = chunk.id.get();
        let skip = if chunk_id == 0 {
            usize::try_from(chunk.first_in_block_offset).unwrap_or(0)
        } else {
            0
        };
        let map = VoMap::new(&chunk.blocks);
        let chunk_start = chunk.compressed_start;
        let mut carried = self.chain.wait(chunk_id)?;
        let mut partial = IndexPartial::default();
        let mut guard = self.chain.publish_guard(chunk_id + 1);
        if skip >= text.len() {
            guard.publish(reed_engine::frame_chain::Carried::default());
            return Ok(partial);
        }
        // doc_v28 V28-25: the seam arithmetic is shared with the filter's BCF
        // input; this job keeps its 24-byte carry cap and its own decode.
        let (body_start, body_end) =
            match frame_chunk(&carried.head, carried.prefix_len as usize, text, skip) {
                FrameStep::PrefixIncomplete => {
                    return Err(EngineError::job("BCF record length prefix is truncated"));
                }
                FrameStep::Spans { .. } => {
                    // The record still spans this chunk: keep the header bytes.
                    let mut head = carried.head;
                    let extra = 24_usize.saturating_sub(head.len()).min(text.len());
                    head.extend_from_slice(&text[..extra]);
                    carried.prefix_len += text.len() as u64;
                    guard.publish(reed_engine::frame_chain::Carried {
                        head,
                        prefix_len: carried.prefix_len,
                        voff: carried.voff,
                    });
                    return Ok(partial);
                }
                FrameStep::Complete {
                    body_start,
                    body_end,
                } => (body_start, body_end),
            };
        if carried.prefix_len > 0 {
            partial.head = Some(HeadEntry::Decoded(entry_at(
                &carried.head,
                text,
                carried.voff,
            )?));
        }
        // Publish the crossing record of the next chunk (its first 24 bytes
        // carry everything the index decodes).
        let mut head = text[body_end..].to_vec();
        head.truncate(24);
        guard.publish(reed_engine::frame_chain::Carried {
            head,
            prefix_len: (text.len() - body_end) as u64,
            voff: map.voff(chunk_start, body_end).raw(),
        });
        let mut q = body_start;
        while q < body_end {
            let len = record_len(&text[q..]).expect("invariant: walked records are complete");
            // The shared block starts after the 8-byte length prefix.
            let (tid, pos0, rlen) = record_site(&text[q + 8..]).map_err(EngineError::from)?;
            partial.body.push(RecordStart {
                tid: ContigId(
                    u32::try_from(tid)
                        .map_err(|_| EngineError::job("negative BCF contig index"))?,
                ),
                pos1: reed_io::bcf::pos1_from_pos0(pos0)
                    .map_err(EngineError::from)?
                    .value(),
                ref_len: u32::try_from(rlen).unwrap_or(1).max(1),
                voff: map.voff(chunk_start, q).raw(),
            });
            q += len;
        }
        Ok(partial)
    }

    fn run_seam(
        &self,
        _id: ChunkId,
        _line: &[u8],
        _scratch: &mut Self::Scratch,
    ) -> Result<Self::Partial, EngineError> {
        Err(EngineError::job(
            "internal: the BCF index never receives seam lines",
        ))
    }
}

/// Decodes a crossing record's entry: `head` holds the record's leading
/// bytes (length prefix included), completed by the start of `text` when
/// the previous chunk held fewer than 20 bytes.
fn entry_at(head: &[u8], text: &[u8], voff: u64) -> Result<RecordStart, EngineError> {
    // chrom/pos/rlen sit at record offsets 8..20.
    let mut buf = [0_u8; 20];
    let held = head.len().min(20);
    buf[..held].copy_from_slice(&head[..held]);
    if held < 20 {
        // The record's own bytes continue after the carried prefix; the
        // missing bytes are the *first* ones of this chunk.
        let missing = 20 - held;
        if text.len() < missing {
            return Err(EngineError::job("BCF record header spans multiple chunks"));
        }
        buf[held..].copy_from_slice(&text[..missing]);
    }
    let (tid, pos0, rlen) = record_site(&buf[8..]).map_err(EngineError::from)?;
    Ok(RecordStart {
        tid: ContigId(
            u32::try_from(tid).map_err(|_| EngineError::job("negative BCF contig index"))?,
        ),
        pos1: reed_io::bcf::pos1_from_pos0(pos0)
            .map_err(EngineError::from)?
            .value(),
        ref_len: u32::try_from(rlen).unwrap_or(1).max(1),
        voff,
    })
}

/// The ordered sink: decodes the carried fragments the workers handed over
/// undecoded (doc_v10 D10-5), pairs consecutive starts into chunks and feeds
/// the indexer; the last record ends at `eof_voff`.
struct IndexSink {
    indexer: Indexer,
    path: PathBuf,
    contig_names: Arc<[Vec<u8>]>,
    /// The contig table the reducer decodes carried text lines through.
    contigs: ContigTable,
    pending: Option<RecordStart>,
    /// The record spanning the current chunk boundary: its bytes so far and
    /// the virtual offset of its first byte. `Some` iff the previous chunk
    /// ended mid-line (doc_v10 N5) — the engine's stitcher tracks the same
    /// condition, so the two agree on truncation.
    carry: Option<CarriedLine>,
    last_pos1: Option<(ContigId, u64)>,
    n_records: u64,
    eof_voff: u64,
    out: Arc<Mutex<Option<u64>>>,
    /// The finished index and its target path, held until the BCF frame
    /// chain proves the input is complete (doc_v28 V28-06).
    pending_write: Arc<Mutex<Option<(Indexer, PathBuf)>>>,
}

impl IndexSink {
    fn push(&mut self, entry: RecordStart) -> Result<(), EngineError> {
        // The tid comes from BCF file bytes (`record_site`), so it is not
        // bounded by construction: reject one that is not declared in the
        // header before the slice indexes below use it (doc_v20 R3) — the
        // panic used to escape `run_index` on the sequential path.
        if entry.tid.get() as usize >= self.contig_names.len() {
            return Err(EngineError::job(format!(
                "record references contig id {} not declared in the header",
                entry.tid.get()
            )));
        }
        if let Some((tid, pos1)) = self.last_pos1
            && tid == entry.tid
            && entry.pos1 < pos1
        {
            let name =
                String::from_utf8_lossy(&self.contig_names[entry.tid.get() as usize]).into_owned();
            return Err(EngineError::job(format!(
                "{name}:{}: positions are not ascending (indexing needs sorted input)",
                entry.pos1
            )));
        }
        self.last_pos1 = Some((entry.tid, entry.pos1));
        if let Some(prev) = self.pending.replace(entry) {
            self.add(prev, entry.voff)?;
        }
        self.n_records += 1;
        Ok(())
    }

    fn add(&mut self, entry: RecordStart, end: u64) -> Result<(), EngineError> {
        // The CSI path never touches the name: no per-record String (A6-12).
        let name = &self.contig_names[entry.tid.get() as usize];
        self.indexer
            .add(name, entry.tid, entry.pos1, entry.ref_len, entry.voff, end)
            .map_err(job)
    }

    /// Decodes one assembled text line and pushes it.
    fn push_line(&mut self, line: &[u8], voff: u64) -> Result<(), EngineError> {
        let entry = decode_record(line, voff, &mut self.contigs)?;
        self.push(entry)
    }

    /// Feeds one possibly-incomplete record fragment: appends it to the open
    /// record (or opens one) and decodes the record the moment its newline
    /// arrives. Fragments arrive in stream order, so every record is decoded
    /// exactly once, whole (doc_v10 N5).
    fn feed(&mut self, bytes: Vec<u8>, voff: u64) -> Result<(), EngineError> {
        let (line, start) = match self.carry.take() {
            Some(mut open) => {
                open.bytes.extend_from_slice(&bytes);
                (open.bytes, open.voff)
            }
            None => (bytes, voff),
        };
        if line.last() == Some(&b'\n') {
            self.push_line(&line, start)?;
        } else {
            self.carry = Some(CarriedLine {
                voff: start,
                bytes: line,
            });
        }
        Ok(())
    }
}

impl OrderedSink<IndexPartial> for IndexSink {
    fn accept(&mut self, _id: ChunkId, partial: &mut IndexPartial) -> Result<(), EngineError> {
        if let Some(head) = partial.head.take() {
            match head {
                // BCF: the frame chain completed the record's leading bytes,
                // so the worker could decode it (the BCF path is unchanged).
                HeadEntry::Decoded(entry) => self.push(entry)?,
                // Text: assemble with the carried fragment first.
                HeadEntry::Carried(line) => self.feed(line.bytes, line.voff)?,
            }
        }
        // Body lines are complete by construction; the only way a record is
        // still open past the head is a whole-chunk fragment (empty body).
        debug_assert!(
            self.carry.is_none() || partial.body.is_empty(),
            "invariant: an open record spans the whole chunk"
        );
        for entry in &partial.body {
            self.push(*entry)?;
        }
        if let Some(tail) = partial.tail.take() {
            self.feed(tail.bytes, tail.voff)?;
        }
        Ok(())
    }

    fn finish(mut self) -> Result<u64, EngineError> {
        // An open carry here would be an unterminated final record; the
        // engine's stitcher (which sees the same fragments) already rejected
        // it with TRUNCATED_INPUT before `finish` runs (doc_v9 D9-3).
        debug_assert!(
            self.carry.is_none(),
            "invariant: the engine rejects an unterminated final record first"
        );
        if let Some(last) = self.pending.take() {
            self.add(last, self.eof_voff)?;
        }
        let IndexSink {
            indexer,
            path,
            n_records,
            out,
            pending_write,
            ..
        } = self;
        // Do not write the index yet: the driver writes it only after the
        // BCF tail check succeeds. Writing here replaced the previous index
        // before the run reported a truncated input (doc_v28 V28-06).
        *pending_write
            .lock()
            .expect("invariant: pending-index slot not poisoned") = Some((indexer, path));
        *out.lock().expect("invariant: index slot not poisoned") = Some(n_records);
        Ok(n_records)
    }
}

/// Builds an index for `input`, writing it next to the input (or at
/// `output`).
///
/// # Errors
///
/// Transport failures, malformed records, unsorted input (positions must not
/// go backwards within a contig), and output failures.
pub fn run_index(
    input: &Path,
    flavor: WriteIndex,
    output: Option<&Path>,
    ctx: &RunContext<'_>,
) -> Result<IndexOutcome, crate::error::Error> {
    if !flavor.is_some() {
        return Err(crate::error::Error::usage("no index flavor selected"));
    }
    let path = match output {
        Some(p) => p.to_path_buf(),
        None => {
            let mut s = input.as_os_str().to_os_string();
            s.push(flavor.suffix());
            PathBuf::from(s)
        }
    };
    // The compressed file size bounds the last record's chunk.
    let eof_voff = reed_io::bgzf::address::VirtualOffset::at_block_start(
        std::fs::metadata(input).map_err(EngineError::Io)?.len(),
    )
    .raw();
    // `reed index` writes tabix/CSI indexes, which address BGZF blocks; a
    // plain VCF or a regular gzip stream has none, so indexing it would
    // silently produce all-zero virtual offsets (doc_v7 D7-3).
    let format = crate::input::detect_format(input).map_err(job)?;
    if !matches!(
        format,
        reed_io::format::Format::VcfBgzf | reed_io::format::Format::Bcf
    ) {
        return Err(crate::error::Error::usage(
            "reed index needs a BGZF-compressed VCF or BCF input \
             (recompress plain VCF/regular gzip with bgzip)",
        ));
    }
    let opened = crate::input::open(Some(input)).map_err(job)?;
    let is_bcf = opened.is_bcf();
    // Tabix has no BCF flavour (doc_v7 D7-15; the filter path already
    // refuses this combination). Writing a VCF-format .tbi for a BCF would
    // be an index no reader can use.
    if is_bcf && flavor == WriteIndex::Tbi {
        return Err(crate::error::Error::usage(
            "BCF input supports only a CSI index (-c, not -t): Tabix has no BCF flavour",
        ));
    }
    let contig_names: Arc<[Vec<u8>]> = Arc::from(
        opened
            .facts()
            .contig_names
            .iter()
            .map(|n| n.as_bytes().to_vec())
            .collect::<Vec<_>>()
            .into_boxed_slice(),
    );
    // BCF records are keyed by the dictionary tid, so the CSI's reference
    // sequence table must use that same order. It differs from the header
    // line order whenever the header carries explicit `IDX=` values
    // (doc_v28 V28-02, V28-28). Text input keeps plain header order; its
    // written header carries no `IDX=`, so the two agree there.
    let index_names: Arc<[Vec<u8>]> = if is_bcf {
        Arc::from(
            opened
                .facts()
                .header
                .contig_names_in_dict_order()
                .into_iter()
                .map(String::into_bytes)
                .collect::<Vec<_>>()
                .into_boxed_slice(),
        )
    } else {
        Arc::clone(&contig_names)
    };
    let indexer = Indexer::new(flavor, &index_names).map_err(job)?;
    let out: Arc<Mutex<Option<u64>>> = Arc::new(Mutex::new(None));
    let pending_write: Arc<Mutex<Option<(Indexer, PathBuf)>>> = Arc::new(Mutex::new(None));
    let sink = IndexSink {
        indexer,
        path: path.clone(),
        contigs: ContigTable::new(index_names.iter().cloned()),
        contig_names: Arc::clone(&index_names),
        pending: None,
        carry: None,
        last_pos1: None,
        n_records: 0,
        eof_voff,
        out: Arc::clone(&out),
        pending_write: Arc::clone(&pending_write),
    };
    let budget = ctx.budget;
    let abort = ctx.abort;
    let (mut source, _facts, _meta) = opened.into_parts();
    let report = if is_bcf {
        let chain = Arc::new(FrameChain::new(abort.clone()));
        chain.publish(0, reed_engine::frame_chain::Carried::default());
        let job = BcfIndexJob {
            chain: Arc::clone(&chain),
        };
        let report = run(source.as_mut(), &job, sink, budget, abort)?;
        chain.finish();
        if chain
            .peek(report.n_chunks)
            .is_some_and(|carried| !carried.is_empty())
        {
            return Err(crate::error::Error::from(EngineError::Job(
                "BCF input ends inside a record (truncated file)".into(),
            )));
        }
        report
    } else {
        let job = IndexJob {
            contig_names: Arc::clone(&contig_names),
        };
        run(source.as_mut(), &job, sink, budget, abort)?
    };
    let metrics = report.metrics;
    let (indexer, index_path) = pending_write
        .lock()
        .expect("invariant: pending-index slot not poisoned")
        .take()
        .expect("invariant: sink finish stored the pending index");
    indexer.write(&index_path).map_err(job)?;
    let n_records = out
        .lock()
        .expect("invariant: index slot not poisoned")
        .take()
        .expect("invariant: sink finish stored the count");
    Ok(IndexOutcome {
        path,
        n_records,
        metrics,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use reed_engine::budget::{MemBudget, ThreadBudget};

    /// A chunk source with a test-sized chunk target (production is 1 MiB;
    /// the fixtures here are a few KB, so seams need a tiny target).
    struct SmallChunkSource {
        reader: reed_io::chunk::bgzf::BgzfChunkReader<std::io::Cursor<Vec<u8>>>,
    }

    impl reed_io::chunk::ChunkSource for SmallChunkSource {
        fn next_chunk(&mut self) -> Result<Option<ChunkBytes>, reed_io::IoError> {
            self.reader.next_chunk()
        }
    }

    /// doc_v10 D10-5: chunk cuts are block-aligned, so records spanning a
    /// chunk seam are the norm once records approach the chunk size. The
    /// text index must carry the crossing record to the reducer and decode
    /// it exactly once, when its bytes are complete (the pattern
    /// `BcfIndexJob` already uses). The old worker-side eager parse of the
    /// head/tail fragments failed with "record line has fewer than 8
    /// columns" on every seam-crossing record.
    #[test]
    fn index_handles_records_spanning_chunk_seams() {
        let mut text = String::from(
            "##fileformat=VCFv4.3\n\
             ##contig=<ID=chr1,length=100000>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n",
        );
        for i in 0..60_u64 {
            let _ = std::fmt::Write::write_fmt(
                &mut text,
                format_args!("chr1\t{}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n", 10 + i * 3),
            );
        }
        // 32-byte BGZF blocks force the chunk cuts (target 40) mid-record.
        let mut deflater =
            reed_io::bgzf::deflate::Deflater::new(6).expect("invariant: level 6 is valid");
        let mut bytes = Vec::new();
        for block in text.as_bytes().chunks(32) {
            deflater
                .deflate_block(block, &mut bytes)
                .expect("invariant: block fits");
        }
        bytes.extend_from_slice(&reed_io::bgzf::block::EOF_BLOCK);
        let eof_voff = (bytes.len() as u64) << 16;

        let dir = std::env::temp_dir().join(format!("reed-index-seams-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("invariant: temp dir");

        let build = |path: PathBuf, threads: usize| -> u64 {
            let mut reader = reed_io::chunk::bgzf::BgzfChunkReader::with_chunk_target(
                std::io::Cursor::new(bytes.clone()),
                40,
            );
            let mut inflater = reed_io::bgzf::inflate::Inflater::new();
            reader
                .scan_header(&mut inflater)
                .expect("invariant: header present");
            let mut source = SmallChunkSource { reader };

            let contig_names: Arc<[Vec<u8>]> = Arc::from(vec![b"chr1".to_vec()].into_boxed_slice());
            let indexer = Indexer::new(WriteIndex::Csi, &contig_names).expect("invariant: csi");
            let out: Arc<Mutex<Option<u64>>> = Arc::new(Mutex::new(None));
            let pending_write: Arc<Mutex<Option<(Indexer, PathBuf)>>> = Arc::new(Mutex::new(None));
            let sink = IndexSink {
                indexer,
                path: path.clone(),
                contigs: ContigTable::new(contig_names.iter().cloned()),
                contig_names: Arc::clone(&contig_names),
                pending: None,
                carry: None,
                last_pos1: None,
                n_records: 0,
                eof_voff,
                out: Arc::clone(&out),
                pending_write: Arc::clone(&pending_write),
            };
            let budget = ThreadBudget {
                threads,
                mem: MemBudget::from_bytes(64 << 20),
            };
            let abort = reed_engine::abort::abort_for(&budget);
            let job = IndexJob {
                contig_names: Arc::clone(&contig_names),
            };
            run(&mut source, &job, sink, &budget, &abort.signal)
                .expect("seam-crossing records must index");
            let (indexer, index_path) = pending_write
                .lock()
                .expect("invariant: pending-index slot not poisoned")
                .take()
                .expect("invariant: sink stored the pending index");
            indexer
                .write(&index_path)
                .expect("invariant: write test index");
            out.lock()
                .expect("invariant: slot not poisoned")
                .take()
                .expect("invariant: sink stored the count")
        };

        let four = build(dir.join("four.csi"), 4);
        assert_eq!(four, 60, "every record is indexed once (4 threads)");
        let one = build(dir.join("one.csi"), 1);
        assert_eq!(one, 60, "every record is indexed once (sequential)");
        assert_eq!(
            std::fs::read(dir.join("four.csi")).expect("invariant: 4-thread index"),
            std::fs::read(dir.join("one.csi")).expect("invariant: sequential index"),
            "the parallel and sequential indexes must be byte-identical"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// doc_v20 R3: a BCF record's tid comes straight from the file bytes;
    /// one that is not declared in the header must come back as a job
    /// error, not panic the `contig_names` slice index (the panic escapes
    /// `run_index` on the sequential path, which has no catch_unwind).
    #[test]
    fn r3_sink_rejects_tid_beyond_the_header_contigs() {
        let contig_names: Arc<[Vec<u8>]> = Arc::from(vec![b"chr1".to_vec()].into_boxed_slice());
        let indexer = Indexer::new(WriteIndex::Csi, &contig_names).expect("invariant: csi");
        let out: Arc<Mutex<Option<u64>>> = Arc::new(Mutex::new(None));
        let mut sink = IndexSink {
            indexer,
            // Never written: the bad record errors before `finish`.
            path: PathBuf::from("r3-unused.csi"),
            contigs: ContigTable::new(contig_names.iter().cloned()),
            contig_names: Arc::clone(&contig_names),
            pending: None,
            carry: None,
            last_pos1: None,
            n_records: 0,
            eof_voff: 1 << 20,
            out: Arc::clone(&out),
            pending_write: Arc::new(Mutex::new(None)),
        };
        // tid 7 against one declared contig: the first push parks the
        // record, the second feeds it to `add`, whose
        // `contig_names[tid as usize]` used to panic (doc_v20 R3).
        let bad = RecordStart {
            tid: ContigId(7),
            pos1: 1,
            ref_len: 1,
            voff: 0,
        };
        let next = RecordStart {
            tid: ContigId(0),
            pos1: 10,
            ref_len: 1,
            voff: 9,
        };
        let err = sink
            .push(bad)
            .and_then(|()| sink.push(next))
            .expect_err("an out-of-range tid must be a job error, not a panic");
        let msg = err.to_string();
        assert!(
            msg.contains("contig id 7"),
            "error must name the tid: {msg}"
        );
    }
}
