//! The facade's single error type (doc_v5 08 §6.2, doc_v6 Y6): wraps the
//! lower crates' errors and classifies them for the front end's exit-code
//! mapping (docs/spec/cli.md §9: Usage = 2, Runtime = 1). Nothing here
//! prints or decides process exits — that is the CLI's job.
//!
//! The variants are sealed (doc_v11 N5): the payload types belong to the
//! lower crates, so exposing them would freeze those crates into the
//! facade's stability promise. Callers classify with [`Error::kind`] and
//! read with `Display`/`source`.

use reed_core::error::CoreError;
use reed_engine::error::EngineError;
use reed_filter::error::FilterError;
use reed_io::error::IoError;

/// One error type across every `run_*` entry point.
#[derive(Debug)]
pub struct Error(Box<ErrorInner>);

/// The sealed payload of an [`Error`].
#[derive(Debug)]
enum ErrorInner {
    /// A model-layer failure (group/interval/sample construction).
    Core(CoreError),
    /// A transport failure (open, read, decode).
    Io(IoError),
    /// An engine failure (worker panic, memory budget, abort).
    Engine(EngineError),
    /// A filter-spec failure.
    Spec(FilterError),
    /// A usage failure the operator can fix on the command line: a bad flag
    /// combination, a missing population, a failed invariant-site
    /// declaration (cli.md §9, exit 2).
    Usage(String),
    /// A lower-layer failure the facade does not re-wrap: graph, reduce and
    /// other optional backends (doc_v25 V25-08). Always runtime (exit 1) —
    /// the data decided it, so replaying the command line cannot fix it.
    Foreign(Box<dyn std::error::Error + Send + Sync>),
}

/// The exit-code class of an [`Error`] (cli.md §9: 2 = usage, 1 = runtime).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorKind {
    /// Exit 2: the command line or input declaration is at fault.
    Usage,
    /// Exit 1: the run failed for reasons the command line cannot fix.
    Runtime,
}

impl Error {
    /// Wraps a message as a usage failure.
    #[must_use]
    pub fn usage(msg: impl Into<String>) -> Self {
        Self(Box::new(ErrorInner::Usage(msg.into())))
    }

    /// Wraps a backend error as a runtime failure (exit 1): the data, not
    /// the command line, decided the outcome (doc_v25 V25-08).
    #[must_use]
    pub fn foreign(err: impl std::error::Error + Send + Sync + 'static) -> Self {
        Self(Box::new(ErrorInner::Foreign(Box::new(err))))
    }

    /// The exit-code class (cli.md §9). Request-construction failures are
    /// usage: the `run_*` validation stages throw `Error::usage` there, and
    /// the model-layer `CoreError` variants are all request-shaped, so both
    /// are `Usage`. Runtime failures (I/O, decode with its `contig:pos`, the
    /// engine stages) are not — a `Spec` carrying a transport or per-record
    /// decode error rides the runtime class with them.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match &*self.0 {
            ErrorInner::Usage(_)
            | ErrorInner::Core(_)
            | ErrorInner::Spec(
                FilterError::Spec(_)
                | FilterError::Core(_)
                | FilterError::Json { .. }
                | FilterError::Format(_)
                | FilterError::Usage(_),
            )
            | ErrorInner::Engine(EngineError::Usage(_))
            // A capability the input lacks is a command-line choice the
            // operator can fix (doc_v30 R06), not a data failure.
            | ErrorInner::Io(IoError::Capability { .. }) => ErrorKind::Usage,
            ErrorInner::Io(_)
            | ErrorInner::Spec(FilterError::Io(_) | FilterError::Decode { .. })
            | ErrorInner::Engine(_)
            | ErrorInner::Foreign(_) => ErrorKind::Runtime,
        }
    }
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match &*self.0 {
            ErrorInner::Core(e) => write!(f, "{e}"),
            ErrorInner::Io(e) => write!(f, "{e}"),
            ErrorInner::Engine(e) => write!(f, "{e}"),
            ErrorInner::Spec(e) => write!(f, "{e}"),
            ErrorInner::Usage(msg) => write!(f, "{msg}"),
            ErrorInner::Foreign(err) => write!(f, "{err}"),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match &*self.0 {
            ErrorInner::Core(e) => Some(e),
            ErrorInner::Io(e) => Some(e),
            ErrorInner::Engine(e) => Some(e),
            ErrorInner::Spec(e) => Some(e),
            ErrorInner::Usage(_) => None,
            ErrorInner::Foreign(err) => Some(err.as_ref()),
        }
    }
}

impl From<CoreError> for Error {
    fn from(e: CoreError) -> Self {
        Self(Box::new(ErrorInner::Core(e)))
    }
}

impl From<IoError> for Error {
    fn from(e: IoError) -> Self {
        Self(Box::new(ErrorInner::Io(e)))
    }
}

impl From<EngineError> for Error {
    fn from(e: EngineError) -> Self {
        Self(Box::new(ErrorInner::Engine(e)))
    }
}

impl From<FilterError> for Error {
    fn from(e: FilterError) -> Self {
        Self(Box::new(ErrorInner::Spec(e)))
    }
}

/// Raw I/O (`?` in the CLI translation layer) enters the same `Io` class as
/// the typed transport errors.
impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Self(Box::new(ErrorInner::Io(IoError::from(e))))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn usage_and_spec_are_usage_the_rest_runtime() {
        assert_eq!(Error::usage("x").kind(), ErrorKind::Usage);
        assert_eq!(
            Error::from(CoreError::UnknownSample {
                sample_name: "s".into()
            })
            .kind(),
            ErrorKind::Usage
        );
        assert_eq!(
            Error::from(FilterError::Spec("s".into())).kind(),
            ErrorKind::Usage
        );
        // doc_v30 R06: a missing input capability is fixable on the command
        // line, so it rides the usage class with the other request errors.
        assert_eq!(
            Error::from(IoError::Capability {
                needed: reed_io::Needed::Index,
                fix: "build one",
            })
            .kind(),
            ErrorKind::Usage
        );
        assert_eq!(
            Error::from(FilterError::Usage("needs an index".into())).kind(),
            ErrorKind::Usage
        );
        assert_eq!(Error::from(EngineError::Aborted).kind(), ErrorKind::Runtime);
        assert_eq!(
            Error::from(FilterError::Io(std::io::Error::other("x"))).kind(),
            ErrorKind::Runtime,
            "a transport failure is runtime, not a usage error"
        );
        assert_eq!(
            Error::from(FilterError::Decode {
                contig: "chr1".into(),
                pos: 7,
                msg: "x".into()
            })
            .kind(),
            ErrorKind::Runtime,
            "decode carries contig:pos and exits 1 (cli.md §9)"
        );
        assert_eq!(
            Error::from(std::io::Error::other("x")).kind(),
            ErrorKind::Runtime
        );
    }

    /// The variants are sealed: the payload types stay nameable by the
    /// facade's own code but are not part of the public surface (N5).
    #[test]
    fn source_chain_reaches_the_payload() {
        let e = Error::from(EngineError::Aborted);
        assert!(std::error::Error::source(&e).is_some());
        assert!(std::error::Error::source(&Error::usage("x")).is_none());
        assert_eq!(Error::usage("x").to_string(), "x");
    }

    #[test]
    fn source_chain_reaches_an_io_error_through_the_facade() {
        let e = Error::from(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            "denied",
        ));
        let transport = std::error::Error::source(&e).expect("the IoError layer");
        let io = std::error::Error::source(transport).expect("the io::Error layer");
        assert_eq!(
            io.downcast_ref::<std::io::Error>()
                .expect("the original io::Error")
                .kind(),
            std::io::ErrorKind::PermissionDenied
        );
    }

    #[test]
    fn source_chain_reaches_an_io_error_through_a_filter_error() {
        let e = Error::from(FilterError::Io(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            "denied",
        )));
        let filter = std::error::Error::source(&e).expect("the FilterError layer");
        let io = std::error::Error::source(filter).expect("the io::Error layer");
        assert_eq!(
            io.downcast_ref::<std::io::Error>()
                .expect("the original io::Error")
                .kind(),
            std::io::ErrorKind::PermissionDenied
        );
    }
}
