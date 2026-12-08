//! Transport-layer errors with locus context (`docs/spec/architecture.md` §6,
//! §15). Supersedes the legacy `ReadError` once the old window path
//! retires.

use std::fmt;

/// A genomic position for error context (1-based, VCF convention).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Locus {
    /// Contig name.
    pub contig_name: String,
    /// 1-based position.
    pub pos1: u64,
}

impl fmt::Display for Locus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}", self.contig_name, self.pos1)
    }
}

/// A capability an input lacks but the command needs (doc_v30 R06).
///
/// This is a command-line problem, not a data problem: the caller chose a
/// mode (regions, two passes) the input cannot serve. The facade maps it to
/// its usage class (exit 2) instead of a runtime failure.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Needed {
    /// Random access to the input; stdin cannot seek.
    Seek,
    /// A `.csi`/`.tbi` sidecar next to the input.
    Index,
    /// BGZF/BCF framing; plain VCF and regular gzip have no block offsets.
    Bgzf,
    /// A second pass over the same bytes; stdin is read once.
    Replay,
}

impl fmt::Display for Needed {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Seek => "a seekable input",
            Self::Index => "an index (.csi or .tbi)",
            Self::Bgzf => "BGZF/BCF framing",
            Self::Replay => "a replayable input",
        })
    }
}

/// Errors from the reed-io transport layer.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum IoError {
    /// The input is not a supported format.
    #[error("unsupported input: {0}")]
    UnsupportedInput(
        /// What was wrong with the bytes.
        &'static str,
    ),
    /// The input lacks a capability the command needs (doc_v30 R06).
    #[error("unsupported input: needs {needed}; {fix}")]
    Capability {
        /// Which capability is missing.
        needed: Needed,
        /// How the operator can provide it.
        fix: &'static str,
    },
    /// Reading from or writing to the underlying stream failed.
    #[error("io error: {0}")]
    Io(
        /// The original OS error, kept for `source()`.
        #[source]
        std::io::Error,
    ),
    /// A message-only transport failure with no typed inner error.
    #[error("io error: {0}")]
    Message(String),
    /// A BGZF block or chunk is malformed.
    #[error("malformed BGZF data{}: {reason}", locus.as_ref().map_or(String::new(), |l| format!(" at {l}")))]
    MalformedBgzf {
        /// Where the failure was noticed.
        locus: Option<Locus>,
        /// What is wrong.
        reason: String,
    },
    /// A BGZF block failed inside libdeflate; the typed error stays
    /// reachable through `source()`.
    #[error("malformed BGZF data{}: {reason}", locus.as_ref().map_or(String::new(), |l| format!(" at {l}")))]
    MalformedBgzfDecompress {
        /// Where the failure was noticed.
        locus: Option<Locus>,
        /// Human-readable rendering of the failure.
        reason: &'static str,
        /// The original libdeflate error.
        #[source]
        source: libdeflater::DecompressionError,
    },
    /// A record line is malformed.
    #[error("malformed record at {locus}: {reason}")]
    MalformedRecord {
        /// Where the failure was noticed.
        locus: Locus,
        /// What is wrong.
        reason: String,
    },
    /// A genotype violates the declared input policy.
    #[error("policy rejected genotype at {locus}: {reason}")]
    PolicyRejected {
        /// Where the failure was noticed.
        locus: Locus,
        /// Which policy and why.
        reason: &'static str,
    },
    /// A header problem (missing #CHROM line, duplicated sample, ...).
    #[error("header error: {0}")]
    Header(String),
}

impl From<std::io::Error> for IoError {
    fn from(err: std::io::Error) -> Self {
        Self::Io(err)
    }
}

impl From<libdeflater::DecompressionError> for IoError {
    fn from(err: libdeflater::DecompressionError) -> Self {
        let reason = match &err {
            libdeflater::DecompressionError::InsufficientSpace => {
                "inflate output buffer too small (block exceeds BGZF limits)"
            }
            libdeflater::DecompressionError::BadData => "corrupt deflate stream",
        };
        Self::MalformedBgzfDecompress {
            locus: None,
            reason,
            source: err,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn io_source_keeps_the_original_kind() {
        let err: IoError =
            std::io::Error::new(std::io::ErrorKind::PermissionDenied, "denied").into();
        let source = std::error::Error::source(&err).expect("IoError::Io must expose its source");
        let io = source
            .downcast_ref::<std::io::Error>()
            .expect("the source must be the original io::Error");
        assert_eq!(io.kind(), std::io::ErrorKind::PermissionDenied);
    }

    #[test]
    fn decompression_error_is_a_typed_source() {
        let err = IoError::from(libdeflater::DecompressionError::BadData);
        let source = std::error::Error::source(&err)
            .expect("a libdeflater error must stay reachable from source()");
        assert!(matches!(
            source.downcast_ref::<libdeflater::DecompressionError>(),
            Some(libdeflater::DecompressionError::BadData)
        ));
    }
}
