//! Downstream probe for the formal extension port (v0.7 F-08).
//!
//! This test lives outside the `reed-io` crate and implements
//! [`ChunkSource`] with only the public API, proving that the facade's input
//! abstraction stays implementable downstream. The other two public traits in
//! this crate, `LocusSource` and `IndexQuery`, are sealed on purpose; their
//! rustdoc says so and no negative compile test is attempted.

use reed_io::IoError;
use reed_io::chunk::{ChunkBytes, ChunkSource};

/// A source that ends immediately.
struct EmptySource;

impl ChunkSource for EmptySource {
    fn next_chunk(&mut self) -> Result<Option<ChunkBytes>, IoError> {
        Ok(None)
    }
}

#[test]
fn chunk_source_is_implementable_downstream() {
    let mut source = EmptySource;
    assert!(source.next_chunk().expect("probe read succeeds").is_none());
}
