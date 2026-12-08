//! Fixed-column fast parsers (`docs/spec/architecture.md` §6.4): POS is a
//! hand-written decimal; QUAL uses std float parsing; FILTER is a byte
//! comparison.

use crate::error::IoError;

/// Parses the POS column (1-based unsigned decimal). `contig_name` only
/// feeds the error locus, which is built when the error actually happens
/// (A6-11: no per-record `String` on the happy path).
///
/// The value grammar lives in `reed_core::vcf::fixed` (doc_v30 R12); this
/// wrapper only attaches the located error.
///
/// # Errors
///
/// [`IoError::MalformedRecord`] on empty or non-digit text.
pub fn parse_pos1(text: &[u8], contig_name: &[u8]) -> Result<u64, IoError> {
    if let Some(pos1) = reed_core::vcf::fixed::parse_pos1_number(text) {
        return Ok(pos1);
    }
    let reason = if text.is_empty() || text.len() > 19 {
        "POS is empty or too long"
    } else {
        "POS contains a non-digit"
    };
    Err(IoError::MalformedRecord {
        byte_offset: None,
        line_no: None,
        locus: crate::Locus {
            contig_name: String::from_utf8_lossy(contig_name).into_owned(),
            pos1: 0,
        },
        reason: reason.to_string(),
    })
}

/// Parses the QUAL column; `.` is no quality score. `locus` is the record's
/// already-parsed `(contig, POS)` pair, borrowed for the error path only.
///
/// The value grammar lives in `reed_core::vcf::fixed` (doc_v30 R12); this
/// wrapper only attaches the located error the transport reports.
///
/// # Errors
///
/// [`IoError::MalformedRecord`] when the text is neither `.` nor a float.
pub fn parse_qual(text: &[u8], locus: (&[u8], u64)) -> Result<Option<f32>, IoError> {
    use reed_core::vcf::fixed::QualValue;
    let err = |reason: &'static str| IoError::MalformedRecord {
        byte_offset: None,
        line_no: None,
        locus: crate::Locus {
            contig_name: String::from_utf8_lossy(locus.0).into_owned(),
            pos1: locus.1,
        },
        reason: reason.to_string(),
    };
    match reed_core::vcf::fixed::parse_qual(text) {
        QualValue::Missing => Ok(None),
        QualValue::Value(value) => Ok(Some(value)),
        QualValue::Malformed if std::str::from_utf8(text).is_err() => Err(err("QUAL is not ASCII")),
        QualValue::Malformed => Err(err("QUAL is not a number")),
    }
}

/// Whether the FILTER column passes (`PASS`, byte-exact).
#[must_use]
pub fn is_pass(text: &[u8]) -> bool {
    text == b"PASS"
}

#[cfg(test)]
mod tests {
    use super::*;

    const CHROM: &[u8] = b"chr1";

    #[test]
    fn pos_parses_and_rejects() {
        assert_eq!(parse_pos1(b"12345", CHROM).unwrap(), 12_345);
        assert_eq!(parse_pos1(b"0", CHROM).unwrap(), 0);
        assert!(parse_pos1(b"", CHROM).is_err());
        assert!(parse_pos1(b"12x", CHROM).is_err());
        assert!(parse_pos1(b"12345678901234567890", CHROM).is_err());
    }

    /// A real malformed-record path: the fixed-column POS parser attaches
    /// the semantic locus (`contig:pos`) and leaves the stream position
    /// absent rather than fabricating one.
    #[test]
    fn malformed_pos_reports_its_locus() {
        let err = parse_pos1(b"12x", CHROM).expect_err("a non-digit POS is malformed");
        assert!(matches!(err, IoError::MalformedRecord { .. }));
        let text = err.to_string();
        assert!(text.contains("chr1:0"), "{text}");
        assert!(text.contains("non-digit"), "{text}");
        assert!(!text.contains("byte offset"), "{text}");
    }

    #[test]
    fn qual_dot_is_none() {
        assert_eq!(parse_qual(b".", (CHROM, 1)).unwrap(), None);
        assert_eq!(parse_qual(b"99.5", (CHROM, 1)).unwrap(), Some(99.5));
        assert_eq!(parse_qual(b"0", (CHROM, 1)).unwrap(), Some(0.0));
        assert!(parse_qual(b"abc", (CHROM, 1)).is_err());
    }

    #[test]
    fn pass_is_byte_exact() {
        assert!(is_pass(b"PASS"));
        assert!(!is_pass(b"pass"));
        assert!(!is_pass(b"PASS;LowQual"));
        assert!(!is_pass(b"."));
    }
}
