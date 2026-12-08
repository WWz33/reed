//! Text → BCF encoding through noodles (doc_v3 02-bcf.md B2).
//!
//! One `BcfEncoder` per worker: [`BcfEncoder::write_header`] primes noodles'
//! internal `StringMaps` once, and every surviving record is parsed into an
//! owned `RecordBuf` (whose missing FORMAT strings are patched to htslib's
//! literal `.` first) and encoded. The bytes then flow through the existing
//! `BlockWriter` like any other output.

use noodles::vcf::variant::io::Write as _;
use noodles::vcf::variant::record_buf::samples::{Keys, Samples, sample::Value};

use crate::error::{IoError, Locus};
use noodles::vcf;

/// The per-worker encoder: noodles' BCF writer over a byte buffer.
pub struct BcfEncoder {
    writer: noodles::bcf::io::Writer<std::io::Cursor<Vec<u8>>>,
    scratch: Vec<u8>,
    /// FORMAT keys the header types as String (noodles rejects an
    /// all-missing string field; htslib writes the literal `.`).
    string_keys: Vec<String>,
}

impl BcfEncoder {
    /// Creates the encoder; [`BcfEncoder::write_header`] must run before the
    /// first record (it builds the dictionary→id `StringMaps`).
    ///
    /// Infallible: the writer is created over an owned cursor, so there is no
    /// I/O to fail and the old `Result` only invited `?` at every call site
    /// (doc_v28 V28-18).
    #[must_use]
    pub fn new() -> Self {
        let buffer = std::io::Cursor::new(Vec::new());
        Self {
            writer: noodles::bcf::io::Writer::from(buffer),
            scratch: Vec::with_capacity(1 << 16),
            string_keys: Vec::new(),
        }
    }

    /// Writes the header once, building the string maps every record is
    /// keyed against; the serialized bytes are dropped (the caller writes
    /// the BCF file header itself).
    ///
    /// # Errors
    ///
    /// noodles' header serialization.
    pub fn write_header(&mut self, header: &vcf::Header) -> Result<(), IoError> {
        self.string_keys = header
            .formats()
            .iter()
            .filter(|(key, map)| {
                key.as_str() != "GT"
                    && map.ty() == noodles::vcf::header::record::value::map::format::Type::String
            })
            .map(|(key, _)| key.to_string())
            .collect();
        self.writer.write_header(header).map_err(IoError::from)?;
        let buffer = self.writer.get_mut();
        buffer.set_position(0);
        buffer.get_mut().clear();
        Ok(())
    }

    /// Encodes one VCF text record (newline included) and appends the BCF
    /// bytes to `out`.
    ///
    /// # Errors
    ///
    /// [`IoError::MalformedRecord`] when the text does not parse, and
    /// [`IoError::Io`] from the encoder.
    pub fn encode_record(
        &mut self,
        header: &vcf::Header,
        line: &[u8],
        out: &mut Vec<u8>,
    ) -> Result<(), IoError> {
        self.scratch.clear();
        self.scratch.extend_from_slice(line);
        // The borrowed record avoids per-value allocations; it only fails on
        // a String FORMAT field whose values are all missing (noodles builds
        // no width for it), which the owned fallback patches.
        let mut reader = vcf::io::Reader::new(&self.scratch[..]);
        let mut record = vcf::Record::default();
        reader
            .read_record(&mut record)
            .map_err(|e| IoError::MalformedRecord {
                byte_offset: None,
                line_no: None,
                locus: Locus {
                    contig_name: "<bcf-encode>".into(),
                    pos1: 0,
                },
                reason: e.to_string(),
            })?;
        match self.writer.write_variant_record(header, &record) {
            Ok(()) => {}
            Err(e) if is_missing_strings(&e) => {
                let mut reader = vcf::io::Reader::new(&self.scratch[..]);
                let mut owned = vcf::variant::RecordBuf::default();
                reader.read_record_buf(header, &mut owned).map_err(|e| {
                    IoError::MalformedRecord {
                        byte_offset: None,
                        line_no: None,
                        locus: Locus {
                            contig_name: "<bcf-encode>".into(),
                            pos1: 0,
                        },
                        reason: e.to_string(),
                    }
                })?;
                fix_missing_strings(&self.string_keys, &mut owned);
                self.writer
                    .write_variant_record(header, &owned)
                    .map_err(IoError::from)?;
            }
            Err(e) => return Err(IoError::from(e)),
        }
        let buffer = self.writer.get_mut();
        out.extend_from_slice(buffer.get_ref().as_slice());
        buffer.set_position(0);
        buffer.get_mut().clear();
        Ok(())
    }
}

/// Whether the encoder refused a record because a String FORMAT field had
/// no values at all (noodles' wording).
fn is_missing_strings(e: &std::io::Error) -> bool {
    e.kind() == std::io::ErrorKind::InvalidInput && e.to_string().contains("missing String values")
}

/// htslib stores a missing FORMAT string as the literal `.`; noodles keeps
/// `None` (and rejects a field whose values are all missing). Patch the
/// values so both encoders agree.
fn fix_missing_strings(string_keys: &[String], record: &mut vcf::variant::RecordBuf) {
    if string_keys.is_empty() {
        return;
    }
    let samples = record.samples_mut();
    let (keys, mut values): (Keys, Vec<Vec<Option<Value>>>) = std::mem::take(samples).into();
    let key_names: Vec<&str> = keys.as_ref().iter().map(String::as_str).collect();
    for row in &mut values {
        for (i, value) in row.iter_mut().enumerate() {
            let is_string = key_names
                .get(i)
                .is_some_and(|k| string_keys.iter().any(|s| s == k));
            if value.is_none() && is_string {
                *value = Some(Value::String(".".into()));
            }
        }
    }
    *record.samples_mut() = Samples::new(keys, values);
}

impl Default for BcfEncoder {
    fn default() -> Self {
        Self::new()
    }
}

/// The complete BCF file header bytes: `BCF\x02\x02`, the little-endian
/// length of the header text (NUL included), and the text itself
/// (doc_v3 02-bcf.md §3.2).
///
/// One implementation for every BCF writer: `reed filter -Ob` used to
/// assemble the magic and length prefix by hand (doc_v25 08 §3 ②).
///
/// # Errors
///
/// [`bcf_header_text`]'s rendering errors, or a header text beyond `u32`.
pub fn bcf_file_header(header: &vcf::Header) -> Result<Vec<u8>, IoError> {
    let text = bcf_header_text(header)?;
    let mut out = Vec::with_capacity(text.len() + 9);
    out.extend_from_slice(b"BCF\x02\x02");
    out.extend_from_slice(
        &u32::try_from(text.len())
            .map_err(|_| IoError::Message("BCF header exceeds 4 GiB".into()))?
            .to_le_bytes(),
    );
    out.extend_from_slice(&text);
    Ok(out)
}

/// Renders the BCF file header text (NUL-terminated) with an explicit
/// `IDX=` on every FILTER/INFO/FORMAT line (doc_v3 02-bcf.md §3.3).
///
/// BCF records store dictionary *indices*, so the writer's encoder and
/// htslib's reader must agree on them. noodles builds the ids in
/// `StringMaps::try_from`; writing those ids out pins htslib to the same
/// numbering no matter how the text lines are ordered.
///
/// # Errors
///
/// Character rendering and noodles' header serialization.
pub fn bcf_header_text(header: &vcf::Header) -> Result<Vec<u8>, IoError> {
    let maps = vcf::header::StringMaps::try_from(header)
        .map_err(|e| IoError::Message(format!("BCF header maps: {e}")))?;
    let mut raw = Vec::new();
    vcf::io::Writer::new(&mut raw)
        .write_header(header)
        .map_err(IoError::from)?;
    let mut out = Vec::with_capacity(raw.len() + 512);
    for line in raw.split_inclusive(|&b| b == b'\n') {
        const KINDS: [&[u8]; 4] = [b"##contig=<", b"##FILTER=<", b"##INFO=<", b"##FORMAT=<"];
        let kind = KINDS.iter().find(|k| line.starts_with(k)).copied();
        let Some(kind) = kind else {
            out.extend_from_slice(line);
            continue;
        };
        let is_contig = kind == b"##contig=<";
        // The payload starts with `ID=value,` (or ends right after the value).
        let rest = &line[kind.len()..];
        let value = rest
            .strip_prefix(b"ID=")
            .ok_or_else(|| IoError::Message("BCF header line does not start with ID=".into()))?;
        let id_len = value
            .iter()
            .position(|&b| b == b',' || b == b'>')
            .unwrap_or(value.len());
        let id = std::str::from_utf8(&value[..id_len])
            .map_err(|_| IoError::Message("BCF header ID is not UTF-8".into()))?;
        // Contigs use their own dictionary: an explicit `IDX=` pins the
        // record's tid, and the written header must pin htslib to the same
        // index. Without this line, htslib re-numbers contigs by header
        // order and every record can move to another chromosome (V28-01).
        let index = if is_contig {
            maps.contigs().get_index_of(id)
        } else {
            maps.strings().get_index_of(id)
        };
        let idx = index.ok_or_else(|| {
            let what = if is_contig { "contig" } else { "tag" };
            IoError::Message(format!("BCF header {what} {id:?} is not in its dictionary"))
        })?;
        // Insert `,IDX=n` before the closing '>'.
        let close = line.iter().rposition(|&b| b == b'>').unwrap_or(line.len());
        out.extend_from_slice(&line[..close]);
        let _ = std::io::Write::write_fmt(&mut out, format_args!(",IDX={idx}"));
        out.extend_from_slice(&line[close..]);
    }
    out.push(b'\0');
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn file_header_prepends_the_magic_and_counts_the_nul() {
        let header: vcf::Header = "##fileformat=VCFv4.2\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            .parse()
            .expect("invariant: header");
        let text = bcf_header_text(&header).expect("invariant: text");
        let bytes = bcf_file_header(&header).expect("invariant: bytes");
        assert_eq!(&bytes[..5], b"BCF\x02\x02");
        let len = u32::from_le_bytes(bytes[5..9].try_into().expect("invariant: 4 bytes"));
        assert_eq!(len as usize, text.len());
        assert_eq!(&bytes[9..], text.as_slice());
        assert_eq!(bytes.last(), Some(&0), "the text is NUL-terminated");
    }

    /// doc_v28 V28-01: an explicit contig `IDX=` must be written back, and
    /// it must match the dictionary the record encoder uses.
    #[test]
    fn contig_idx_is_written_and_roundtrips() {
        let header: vcf::Header = "##fileformat=VCFv4.2\n\
            ##contig=<ID=chr2,length=200,IDX=1>\n\
            ##contig=<ID=chr1,length=100,IDX=0>\n\
            ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n"
            .parse()
            .expect("invariant: header");
        let text = bcf_header_text(&header).expect("invariant: text");
        let rendered = String::from_utf8(text.clone()).expect("invariant: utf8");
        assert!(
            rendered.contains("##contig=<ID=chr2,length=200,IDX=1>"),
            "{rendered}"
        );
        assert!(
            rendered.contains("##contig=<ID=chr1,length=100,IDX=0>"),
            "{rendered}"
        );
        let dict = crate::bcf::BcfDict::from_header(&text).expect("invariant: dict");
        assert_eq!(dict.contig(1), Some(b"chr2".as_slice()));
        assert_eq!(dict.contig(0), Some(b"chr1".as_slice()));
    }
}
