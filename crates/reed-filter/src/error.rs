//! The crate's single error type (`docs/spec/naming.md` §2.7: one `*Error`
//! per crate, defined in `error.rs` like the other layers).

use std::fmt;

/// Unified error type. Construction-time validation reports [`FilterError::Spec`];
/// runtime failures report Io/Format/Decode.
#[derive(Debug)]
#[non_exhaustive]
pub enum FilterError {
    /// An I/O failure while reading or writing.
    Io(std::io::Error),
    /// Spec construction/parsing failed. Validation happens here, never as a runtime panic.
    Spec(String),
    /// A model-layer validation failure folded into spec construction; the
    /// typed error stays reachable through `source()`.
    Core(reed_core::error::CoreError),
    /// The canonical spec or report JSON could not be serialized; the
    /// serializer failure stays reachable through `source()`.
    Json {
        /// Which serialization step failed.
        context: &'static str,
        /// The serializer's typed error.
        source: serde_json::Error,
    },
    /// A capability the input lacks but the command needs (doc_v30 R06):
    /// the command line can fix it, so the facade maps it to usage (exit 2).
    Usage(String),
    /// Input format unsupported or unrecognized.
    Format(String),
    /// Per-record decode failure, located by site.
    Decode {
        /// Contig name from the record.
        contig: String,
        /// 1-based record position.
        pos: u64,
        /// The underlying decode failure.
        msg: String,
    },
}

impl fmt::Display for FilterError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FilterError::Io(e) => write!(f, "io error: {e}"),
            FilterError::Spec(msg) => write!(f, "invalid filter spec: {msg}"),
            FilterError::Core(e) => write!(f, "invalid filter spec: {e}"),
            FilterError::Json { context, source } => {
                write!(f, "invalid filter spec: {context}: {source}")
            }
            FilterError::Usage(msg) => write!(f, "{msg}"),
            FilterError::Format(msg) => write!(f, "unsupported input format: {msg}"),
            FilterError::Decode { contig, pos, msg } => {
                write!(f, "decode failed at {contig}:{pos}: {msg}")
            }
        }
    }
}

impl std::error::Error for FilterError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            FilterError::Io(e) => Some(e),
            FilterError::Core(e) => Some(e),
            FilterError::Json { source, .. } => Some(source),
            FilterError::Spec(_)
            | FilterError::Usage(_)
            | FilterError::Format(_)
            | FilterError::Decode { .. } => None,
        }
    }
}

impl From<std::io::Error> for FilterError {
    fn from(e: std::io::Error) -> Self {
        FilterError::Io(e)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn io_variant_exposes_the_original_error() {
        let err = FilterError::Io(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            "denied",
        ));
        let source = std::error::Error::source(&err).expect("FilterError::Io must expose source");
        let io = source
            .downcast_ref::<std::io::Error>()
            .expect("the source must be the original io::Error");
        assert_eq!(io.kind(), std::io::ErrorKind::PermissionDenied);
    }
}
