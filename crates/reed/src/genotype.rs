//! Reading a VCF into a dense genotype matrix (doc_v17).
//!
//! Both `reed pca` and `reed distance` need the same thing: every biallelic
//! site's dosage per sample, in input order. Sharing one implementation
//! avoids the "two parsers drift apart" failure mode.

use reed_core::ChunkId;
use reed_engine::abort::AbortSignal;
use reed_engine::budget::ThreadBudget;
use reed_engine::error::EngineError;
use reed_engine::pipeline::{ChunkJob, OrderedSink};
use reed_io::vcf::line::{RecordClass, classify_line};
use reed_io::{IoError, Locus};
/// The sites and dosages collected from the input.
///
/// Dosages are stored site-major (`n_sites x n_samples`), which is the layout
/// the facade expects after a transpose at the end.
#[derive(Default)]
pub(crate) struct GenotypeBlock {
    /// Sites collected, in input order. Only the count is consumed
    /// downstream (doc_v20 R6: the per-site `(chrom, pos)` vectors were
    /// dead allocations).
    pub(crate) n_sites: usize,
    /// Row-major dosages: `n_sites * n_samples`, `NaN` for missing.
    pub(crate) dosages: Vec<f64>,
}

impl GenotypeBlock {
    pub(crate) fn merge(&mut self, other: Self) {
        self.n_sites += other.n_sites;
        self.dosages.extend(other.dosages);
    }
}

/// A malformed record line, mirroring the scanner's `IoError::MalformedRecord`
/// (`genotype_scan.rs`). The locus is built from whatever columns are
/// present, with `pos1 = 0` when POS does not parse (the `parse_pos1`
/// convention) — the whole line is not re-parsed just to name it.
fn malformed_line(line: &[u8], reason: impl Into<String>) -> EngineError {
    let chrom_end = line.iter().position(|&b| b == b'\t').unwrap_or(line.len());
    let chrom = &line[..chrom_end];
    let pos_start = (chrom_end + 1).min(line.len());
    let pos_end = line[pos_start..]
        .iter()
        .position(|&b| b == b'\t')
        .map_or(line.len(), |rel| pos_start + rel);
    let pos1 = std::str::from_utf8(&line[pos_start..pos_end])
        .ok()
        .and_then(|t| t.parse().ok())
        .unwrap_or(0);
    EngineError::from(IoError::MalformedRecord {
        byte_offset: None,
        line_no: None,
        locus: Locus {
            contig_name: String::from_utf8_lossy(chrom).into_owned(),
            pos1,
        },
        reason: reason.into(),
    })
}

/// One sample's dosage from its raw sample column: resolve the GT subfield
/// through the shared FORMAT layout (never assume it is the first subfield —
/// doc_v25 V25-02), then parse it. `line` names the record for the
/// allele-domain error (doc_v25 V25-01). Both the body and seam paths call
/// this, so the two copies cannot drift.
fn dosage_from_column(
    line: &[u8],
    column: &[u8],
    gt_index: Option<usize>,
    n_alt: usize,
) -> Result<f64, EngineError> {
    let raw = reed_io::vcf::format_layout::gt_subfield(column, gt_index).unwrap_or(&b"."[..]);
    match PcaJob::dosage(raw, n_alt) {
        Ok(v) => Ok(v.unwrap_or(f64::NAN)),
        Err(allele) => Err(malformed_line(
            line,
            format!("GT allele index {allele} exceeds ALT count {n_alt}"),
        )),
    }
}

#[derive(Default)]
pub(crate) struct PcaScratch {
    /// Per-sample dosages of the current record, reused across records
    /// (doc_v24 V24-07). The old `gt`/`n_alt` fields were written but never
    /// read.
    values: Vec<f64>,
    /// The FORMAT descriptor table the native BCF reader reuses across
    /// records (doc_v28 V28-15/V28-16).
    formats: reed_io::bcf::FormatTable,
}

pub(crate) struct PcaJob {
    pub(crate) n_samples: usize,
    pub(crate) keep: Vec<bool>,
    /// Only biallelic records contribute; multiallelic sites are skipped.
    pub(crate) allow_multiallelic: bool,
    /// Keep monomorphic (all-REF) biallelic sites in the matrix.
    ///
    /// PCA and the GRM drop them: a degenerate column standardizes to zero,
    /// so it cannot contribute. plink's `--genome` instead counts them in
    /// each pair's `nn` (a monomorphic site is IBS2 for every pair), and
    /// dropping them shifts PI_HAT by up to 0.40 on a fixture with
    /// monomorphic sites (doc_v30 §4.3, N-2). `distance` keeps them;
    /// nothing else does.
    pub(crate) keep_monomorphic: bool,
    /// The input's BCF dictionary, when the input is BCF and the native
    /// record hook is active (doc_v28 V28-15).
    pub(crate) bcf_input: Option<std::sync::Arc<reed_io::bcf::BcfDict>>,
}

impl PcaJob {
    /// The native BCF record entry point (doc_v28 V28-15): the framed records
    /// arrive already inflated, so the GT column is read without rendering
    /// the whole record to text and re-scanning it.
    ///
    /// The dosage rule is exactly the text path's (`PcaJob::dosage`): two
    /// allele slots, both called, each `0`/`1`; anything else is missing. No
    /// ploidy policy applies — a haploid or half call is missing data here,
    /// not a run error — so this reads the raw GT elements instead of the
    /// policy-applying [`reed_io::bcf::decode_record_gt`].
    pub(crate) fn run_bcf_records(
        &self,
        _chunk: &reed_io::chunk::ChunkBytes,
        records: &[&[u8]],
        scratch: &mut PcaScratch,
    ) -> Result<GenotypeBlock, EngineError> {
        let Some(dict) = self.bcf_input.as_ref() else {
            return Err(EngineError::job(
                "internal: the native BCF path needs the input dictionary",
            ));
        };
        let mut out = GenotypeBlock::default();
        for bytes in records {
            let rec = reed_io::bcf::record_ref(bytes).map_err(EngineError::from)?;
            let header = reed_io::bcf::site_header(&rec).map_err(EngineError::from)?;
            let n_alt = header.n_allele.saturating_sub(1);
            if n_alt == 0 || (n_alt > 1 && !self.allow_multiallelic) {
                continue;
            }
            let contig = dict
                .contig(header.chrom)
                .ok_or_else(|| EngineError::job("BCF contig index is not in the dictionary"))?;
            // doc_v30 R03: the telomere sentinel is decoded in one place.
            let pos1 = header.pos1().map_err(EngineError::from)?.value();
            let field = reed_io::bcf::gt_field(
                &rec,
                &header,
                reed_io::bcf::format_key(dict, b"GT"),
                Some(&mut scratch.formats),
            )
            .map_err(EngineError::from)?;
            let Some((ty, count, start)) = field else {
                // No GT field: every sample is missing, so the site has no
                // ALT dosage and contributes nothing.
                continue;
            };
            let width = reed_io::bcf::type_width(ty);
            if count == 0 || width == 0 {
                // `(NULL, 0)` / a non-integer GT column reads as all-missing.
                continue;
            }
            scratch.values.clear();
            scratch.values.reserve(self.n_samples);
            let stride = width * count;
            for s in 0..header.n_sample {
                if !self.keep[s] {
                    continue;
                }
                let data = &rec.indiv[start + s * stride..start + (s + 1) * stride];
                let (slots, n) =
                    reed_io::bcf::gt_raw_alleles(ty, count, data, header.n_allele, contig, pos1)
                        .map_err(EngineError::from)?;
                let dosage = match (slots[0], slots[1], n) {
                    // Two called indices: the dosage is their sum, exactly the
                    // `PcaJob::dosage` rule (`a + b`).
                    (Some(a), Some(b), 2) => f64::from(u32::from(a) + u32::from(b)),
                    // Missing, half-called, haploid or polyploid: missing data.
                    _ => f64::NAN,
                };
                scratch.values.push(dosage);
            }
            if scratch.values.is_empty() {
                continue;
            }
            if !scratch.values.iter().any(|v| !v.is_nan() && *v > 0.0) {
                continue;
            }
            out.n_sites += 1;
            out.dosages.extend_from_slice(&scratch.values);
        }
        Ok(out)
    }

    /// Parses the GT column of one sample into `0/1/2` or `NaN`.
    ///
    /// Returns `Ok(None)` when the genotype is not a diploid biallelic call
    /// (missing, haploid, polyploid). `Err` carries the allele index when
    /// it names an allele beyond the record's ALT count: that is malformed
    /// input, not missing data (doc_v25 V25-01) — the caller fails the run
    /// like the scanner does.
    pub(crate) fn dosage(raw: &[u8], n_alt: usize) -> Result<Option<f64>, u32> {
        let mut a = 0u32;
        let mut b = 0u32;
        let mut seen = 0usize;
        for token in raw.split(|&c| c == b'/' || c == b'|') {
            if seen >= 2 {
                return Ok(None);
            }
            if token == b"." || token.is_empty() {
                return Ok(None);
            }
            let mut value = 0u32;
            for &c in token {
                if !c.is_ascii_digit() {
                    return Ok(None);
                }
                let Some(next) = value
                    .checked_mul(10)
                    .and_then(|v| v.checked_add(u32::from(c - b'0')))
                else {
                    // An index that no longer fits u32 names no allele any
                    // record declares; report it at the u32 ceiling.
                    return Err(u32::MAX);
                };
                value = next;
            }
            if value as usize > n_alt {
                return Err(value);
            }
            if seen == 0 {
                a = value;
            } else {
                b = value;
            }
            seen += 1;
        }
        if seen != 2 {
            return Ok(None);
        }
        Ok(Some(f64::from(a + b)))
    }
}

impl ChunkJob for PcaJob {
    type Partial = GenotypeBlock;
    type Scratch = PcaScratch;

    fn run_chunk(
        &self,
        _chunk: &reed_io::chunk::ChunkBytes,
        body: &[u8],
        scratch: &mut Self::Scratch,
    ) -> Result<Self::Partial, EngineError> {
        let mut out = GenotypeBlock::default();
        for line in body.split(|&c| c == b'\n') {
            if line.first() == Some(&b'#') {
                continue;
            }
            // doc_v25 V25-03: one classification for every record consumer.
            // A genuine blank line (CRLF residue) is skipped like stats does;
            // a malformed record stays fatal (doc_v20 R6: dropping it silently
            // yields a wrong matrix on a truncated or mismatched file).
            let lr = match classify_line(line, self.n_samples) {
                RecordClass::Record(lr) => lr,
                RecordClass::Blank => continue,
                RecordClass::Malformed(why) => {
                    return Err(malformed_line(
                        line,
                        format!("record line is malformed ({})", why.label()),
                    ));
                }
            };
            // Allele count gate: only biallelic sites have a 0/1/2 dosage.
            let alts = lr.alts();
            let n_alt = if alts == b"." {
                0
            } else {
                alts.split(|&c| c == b',').count()
            };
            if n_alt == 0 || (n_alt > 1 && !self.allow_multiallelic) {
                continue;
            }
            let gt_index = reed_io::vcf::format_layout::gt_index(lr.format_text());
            // doc_v28 V28-24: one borrowed-span pass over the sample region
            // instead of a hand-rolled tab cursor.
            scratch.values.clear();
            scratch.values.reserve(self.n_samples);
            for (i, span) in lr.sample_ranges().take(self.n_samples).enumerate() {
                if !self.keep[i] {
                    continue;
                }
                let column = &line[span];
                scratch
                    .values
                    .push(dosage_from_column(line, column, gt_index, n_alt)?);
            }
            if scratch.values.is_empty() {
                continue;
            }
            // Skip sites with no variation at all: they contribute nothing and
            // would make the standardization degenerate. `distance` keeps
            // them so PI_HAT's `nn` matches plink (doc_v30 §4.3, N-2).
            if !self.keep_monomorphic {
                let mut any_alt = false;
                for v in &scratch.values {
                    if !v.is_nan() && *v > 0.0 {
                        any_alt = true;
                        break;
                    }
                }
                if !any_alt {
                    continue;
                }
            }
            out.n_sites += 1;
            out.dosages.extend_from_slice(&scratch.values);
        }
        Ok(out)
    }

    fn run_seam(
        &self,
        _id: ChunkId,
        line: &[u8],
        scratch: &mut Self::Scratch,
    ) -> Result<Self::Partial, EngineError> {
        // A record spanning a chunk boundary: process it like any other line.
        let mut out = GenotypeBlock::default();
        if line.first() == Some(&b'#') {
            return Ok(out);
        }
        // doc_v25 V25-03: the seam goes through the same classification as the
        // body (blank skipped, malformed fatal). doc_v20 R6: a malformed seam
        // record is an error, like the body path.
        let lr = match classify_line(line, self.n_samples) {
            RecordClass::Record(lr) => lr,
            RecordClass::Blank => return Ok(out),
            RecordClass::Malformed(why) => {
                return Err(malformed_line(
                    line,
                    format!("record line is malformed ({})", why.label()),
                ));
            }
        };
        let alts = lr.alts();
        let n_alt = if alts == b"." {
            0
        } else {
            alts.split(|&c| c == b',').count()
        };
        if n_alt == 0 || (n_alt > 1 && !self.allow_multiallelic) {
            return Ok(out);
        }
        let gt_index = reed_io::vcf::format_layout::gt_index(lr.format_text());
        scratch.values.clear();
        scratch.values.reserve(self.n_samples);
        for (i, span) in lr.sample_ranges().take(self.n_samples).enumerate() {
            if !self.keep[i] {
                continue;
            }
            let column = &line[span];
            scratch
                .values
                .push(dosage_from_column(line, column, gt_index, n_alt)?);
        }
        if scratch.values.is_empty() {
            return Ok(out);
        }
        if !self.keep_monomorphic {
            let mut any_alt = false;
            for v in &scratch.values {
                if !v.is_nan() && *v > 0.0 {
                    any_alt = true;
                    break;
                }
            }
            if !any_alt {
                return Ok(out);
            }
        }
        out.n_sites += 1;
        out.dosages.extend_from_slice(&scratch.values);
        Ok(out)
    }
}

/// Collects the blocks in chunk order into one matrix.
pub(crate) struct CollectSink {
    pub(crate) acc: GenotypeBlock,
    /// Upper bound on the collected dosage bytes (doc_v20 review of S76).
    /// The block is accumulated site by site, so checking only after the
    /// scan (as the first version of the fix did) still lets the full
    /// allocation happen before the refusal. `None` means unbounded.
    pub(crate) max_bytes: Option<u64>,
    /// Samples per site in the collected layout.
    pub(crate) n_samples: usize,
    /// Set when the cap was hit; the caller turns it into a usage error
    /// after the scan aborts (an `EngineError` from the sink would be
    /// classified as a runtime failure, not a command-line one).
    pub(crate) exceeded: std::sync::Arc<std::sync::atomic::AtomicBool>,
}

impl CollectSink {
    /// Bytes the collected dosages occupy once `n_sites` sites are in.
    fn bytes_for(&self, n_sites: usize) -> u64 {
        (n_sites as u64)
            .saturating_mul(self.n_samples as u64)
            .saturating_mul(std::mem::size_of::<f64>() as u64)
    }

    fn over_budget(&self, n_sites: usize) -> bool {
        self.max_bytes
            .is_some_and(|max| self.bytes_for(n_sites) > max)
    }
}

impl OrderedSink<GenotypeBlock> for CollectSink {
    fn accept(&mut self, _id: ChunkId, partial: &mut GenotypeBlock) -> Result<(), EngineError> {
        self.acc.merge(std::mem::take(partial));
        if self.over_budget(self.acc.n_sites) {
            // Stop the scan now; `collect_via_engine` reports the usage
            // error after the abort unwinds.
            self.exceeded
                .store(true, std::sync::atomic::Ordering::Release);
            return Err(EngineError::job("dosage matrix exceeded --memory"));
        }
        Ok(())
    }

    fn finish(self) -> Result<u64, EngineError> {
        Ok(self.acc.n_sites as u64)
    }
}

pub(crate) fn collect_via_engine(
    opened: crate::OpenedInput,
    job: PcaJob,
    sink: CollectSink,
    budget: &ThreadBudget,
    abort: &AbortSignal,
) -> Result<GenotypeBlock, crate::Error> {
    // The engine's sink consumes the accumulator, so stash the result in a
    // shared cell while `finish` runs.
    use std::sync::{Arc, Mutex};
    let slot: Arc<Mutex<Option<GenotypeBlock>>> = Arc::new(Mutex::new(None));

    struct StashSink {
        inner: CollectSink,
        slot: Arc<Mutex<Option<GenotypeBlock>>>,
    }
    impl OrderedSink<GenotypeBlock> for StashSink {
        fn accept(&mut self, id: ChunkId, partial: &mut GenotypeBlock) -> Result<(), EngineError> {
            self.inner.accept(id, partial)
        }
        fn finish(self) -> Result<u64, EngineError> {
            let n = self.inner.acc.n_sites as u64;
            *self.slot.lock().expect("invariant: sink slot") = Some(self.inner.acc);
            Ok(n)
        }
    }

    let stash = StashSink {
        inner: sink,
        slot: Arc::clone(&slot),
    };
    // doc_v21 M1: every other entry point wraps its job in `InputJob`, which
    // renders BCF records to text; a bare `PcaJob` has `RecordFraming::Newline`
    // and splits raw BCF bytes on '\n' (documented-input command failure). Wrap
    // unconditionally — on text input `InputJob` is a transparent passthrough.
    // doc_v28 V28-15: a BCF input goes through the native record hook, so
    // the GT column is not rendered to text and re-scanned.
    let wrapped = if job.bcf_input.is_some() {
        crate::bcf_input::InputJob::with_bcf_records(
            job,
            &opened,
            abort,
            budget,
            PcaJob::run_bcf_records,
        )
    } else {
        crate::bcf_input::InputJob::new(job, &opened, abort, budget)
    };
    let (mut source, _facts, _meta) = opened.into_parts();
    let report = reed_engine::pipeline::run(source.as_mut(), &wrapped, stash, budget, abort)
        .map_err(crate::Error::from)?;
    wrapped
        .finish(report.n_chunks, true)
        .map_err(crate::Error::from)?;
    let block = slot
        .lock()
        .expect("invariant: sink slot")
        .take()
        .unwrap_or_default();
    Ok(block)
}

#[cfg(test)]
mod tests {
    use super::*;
    use reed_io::chunk::{ChunkBytes, ChunkPayload};

    fn job(n_samples: usize) -> PcaJob {
        PcaJob {
            n_samples,
            keep: vec![true; n_samples],
            allow_multiallelic: false,
            keep_monomorphic: false,
            bcf_input: None,
        }
    }

    /// `run_chunk` ignores the chunk bytes themselves; a placeholder is all
    /// the in-process call needs.
    fn chunk_bytes() -> ChunkBytes {
        ChunkBytes {
            id: ChunkId(0),
            compressed: ChunkPayload::Owned(vec![].into()),
            first_in_block_offset: 0,
            plain: true,
            compressed_start: 0,
            blocks: Vec::new(),
            truncate_to: None,
        }
    }

    /// doc_v20 R6: a record whose sample-column count disagrees with the
    /// header must fail the run (mirroring the scanner's
    /// `IoError::MalformedRecord`), not be skipped — the skip silently
    /// shrinks the PCA/distance matrix on a truncated or mismatched file.
    #[test]
    fn r6_run_chunk_errors_on_sample_column_mismatch() {
        let job = job(2);
        let mut scratch = PcaScratch::default();
        // One sample column where the header declared two.
        let body = b"chr1\t101\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n";
        let Err(err) = job.run_chunk(&chunk_bytes(), body, &mut scratch) else {
            panic!("a sample-column mismatch must fail the chunk, not be skipped (doc_v20 R6)")
        };
        let msg = err.to_string();
        assert!(msg.contains("chr1:101"), "error must name the locus: {msg}");
        assert!(
            msg.contains("sample-column count"),
            "error must name the mismatch: {msg}"
        );
    }

    /// doc_v20 R6: a truncated record line (fewer than eight columns) must
    /// fail the run, not be skipped.
    #[test]
    fn r6_run_chunk_errors_on_unparseable_line() {
        let job = job(2);
        let mut scratch = PcaScratch::default();
        let body = b"chr1\t102\t.\tA\n";
        let Err(err) = job.run_chunk(&chunk_bytes(), body, &mut scratch) else {
            panic!("an unparseable line must fail the chunk (doc_v20 R6)")
        };
        let msg = err.to_string();
        assert!(msg.contains("chr1:102"), "error must name the locus: {msg}");
        assert!(
            msg.contains("8 columns"),
            "error must name the reason: {msg}"
        );
    }

    /// doc_v25 V25-03: a genuine blank line in the body (`"\r"` left by a CRLF
    /// split) is not a record and must be skipped, not fail the run. The same
    /// file is accepted by convert/stats/filter; pca had its own line checks.
    #[test]
    fn v25_03_run_chunk_skips_a_crlf_blank_line() {
        let job = job(2);
        let mut scratch = PcaScratch::default();
        let body = b"chr1\t107\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\r\n\r\n\
chr1\t108\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n";
        let block = job
            .run_chunk(&chunk_bytes(), body, &mut scratch)
            .expect("a blank line must not fail the chunk (doc_v25 V25-03)");
        assert_eq!(block.n_sites, 2, "both records must be counted");
    }

    /// doc_v25 V25-03: a blank seam line (`"\n"` or `"\r\n"` from the
    /// stitcher) is skipped; before the fix it failed with "fewer than 8
    /// columns" depending on where the chunk boundary landed.
    #[test]
    fn v25_03_run_seam_skips_a_blank_line() {
        let job = job(2);
        for blank in [b"\n".as_slice(), b"\r\n", b"\r", b""] {
            let block = job
                .run_seam(ChunkId(1), blank, &mut PcaScratch::default())
                .unwrap_or_else(|err| panic!("blank seam {blank:?} must be skipped, got: {err}"));
            assert_eq!(block.n_sites, 0);
        }
    }

    /// doc_v20 R6: the seam path (a record spanning a chunk boundary)
    /// rejects the same malformed lines as the body path.
    #[test]
    fn r6_run_chunk_errors_on_unparseable_pos() {
        // doc_v20 review of R6: dropping the POS parse also dropped the
        // check. `filter`/`stats` reject this line; pca/distance must too.
        let job = job(1);
        let body = b"chr1\tX\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n";
        let Err(err) = job.run_chunk(&chunk_bytes(), body, &mut PcaScratch::default()) else {
            panic!("a non-numeric POS must fail the chunk");
        };
        assert!(err.to_string().contains("POS"), "{err}");
    }

    #[test]
    fn r6_run_seam_errors_on_sample_column_mismatch() {
        let job = job(2);
        let mut scratch = PcaScratch::default();
        let line = b"chr1\t103\t.\tA\tG\t50\tPASS\t.\tGT\t0/1";
        let Err(err) = job.run_seam(ChunkId(1), line, &mut scratch) else {
            panic!("a sample-column mismatch must fail the seam (doc_v20 R6)")
        };
        assert!(
            err.to_string().contains("chr1:103"),
            "error must name the locus: {err}"
        );
    }

    /// doc_v25 V25-01 (F1): an allele index beyond the record's ALT count is
    /// malformed input for PCA too, not missing data. `0/9` on a single-ALT
    /// record used to become NaN and silently drop the sample (and a
    /// haploid `9` dropped the whole site via the no-variation skip).
    #[test]
    fn v25_01_run_chunk_rejects_gt_allele_beyond_the_alt_count() {
        let job = job(2);
        let mut scratch = PcaScratch::default();
        let body = b"chr1\t104\t.\tA\tG\t50\tPASS\t.\tGT\t0/9\t0/1\n";
        let Err(err) = job.run_chunk(&chunk_bytes(), body, &mut scratch) else {
            panic!("an out-of-domain GT allele must fail the chunk (doc_v25 V25-01)")
        };
        let msg = err.to_string();
        assert!(msg.contains("chr1:104"), "error must name the locus: {msg}");
        assert!(msg.contains("exceeds ALT count 1"), "{msg}");
    }

    /// doc_v25 V25-01 (F1): the haploid shape reaches the same refusal —
    /// `GT 9` used to return `-1`-style missing (NaN) instead of an error.
    #[test]
    fn v25_01_run_chunk_rejects_haploid_gt_allele_beyond_the_alt_count() {
        let job = job(2);
        let mut scratch = PcaScratch::default();
        let body = b"chr1\t105\t.\tA\tG\t50\tPASS\t.\tGT\t9\t0/1\n";
        let Err(err) = job.run_chunk(&chunk_bytes(), body, &mut scratch) else {
            panic!("a haploid out-of-domain GT allele must fail the chunk (doc_v25 V25-01)")
        };
        let msg = err.to_string();
        assert!(msg.contains("chr1:105"), "error must name the locus: {msg}");
        assert!(msg.contains("exceeds ALT count 1"), "{msg}");
    }

    /// doc_v25 V25-01 (F1): the seam path (a record spanning a chunk
    /// boundary) rejects the same record as the body path.
    #[test]
    fn v25_01_run_seam_rejects_gt_allele_beyond_the_alt_count() {
        let job = job(2);
        let mut scratch = PcaScratch::default();
        let line = b"chr1\t106\t.\tA\tG\t50\tPASS\t.\tGT\t0/9\t0/1";
        let Err(err) = job.run_seam(ChunkId(1), line, &mut scratch) else {
            panic!("an out-of-domain GT allele must fail the seam (doc_v25 V25-01)")
        };
        let msg = err.to_string();
        assert!(msg.contains("chr1:106"), "error must name the locus: {msg}");
        assert!(msg.contains("exceeds ALT count 1"), "{msg}");
    }
}
