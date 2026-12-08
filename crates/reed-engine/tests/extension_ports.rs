//! Downstream probe for the formal extension ports (v0.7 F-08).
//!
//! This test lives outside the `reed-engine` crate and implements
//! [`ChunkJob`] and [`OrderedSink`] with only the public API, proving that the
//! documented extension contract is actually implementable downstream.
#![allow(dead_code)] // The probe exists to prove the signatures compile.

use reed_core::ChunkId;
use reed_engine::{ChunkJob, EngineError, OrderedSink};
use reed_io::chunk::ChunkBytes;

/// A minimal job: counts the bytes it is handed.
struct ProbeJob;

impl ChunkJob for ProbeJob {
    type Partial = u64;
    type Scratch = ();

    fn run_chunk(
        &self,
        _chunk: &ChunkBytes,
        body: &[u8],
        _scratch: &mut Self::Scratch,
    ) -> Result<Self::Partial, EngineError> {
        Ok(u64::try_from(body.len()).unwrap_or(u64::MAX))
    }

    fn run_seam(
        &self,
        _id: ChunkId,
        line: &[u8],
        _scratch: &mut Self::Scratch,
    ) -> Result<Self::Partial, EngineError> {
        Ok(u64::try_from(line.len()).unwrap_or(u64::MAX))
    }
}

/// A minimal sink: sums the partials in order.
#[derive(Default)]
struct ProbeSink {
    total: u64,
}

impl OrderedSink<u64> for ProbeSink {
    fn accept(&mut self, _id: ChunkId, partial: &mut u64) -> Result<(), EngineError> {
        self.total = self.total.saturating_add(*partial);
        *partial = 0;
        Ok(())
    }

    fn finish(self) -> Result<u64, EngineError> {
        Ok(self.total)
    }
}

#[test]
fn extension_ports_are_implementable_downstream() {
    let job = ProbeJob;
    let mut scratch = ();
    assert_eq!(
        job.run_seam(ChunkId(0), b"x\n", &mut scratch)
            .expect("probe seam succeeds"),
        2
    );

    let mut sink = ProbeSink::default();
    let mut partial = 2;
    sink.accept(ChunkId(0), &mut partial)
        .expect("probe accept succeeds");
    assert_eq!(sink.finish().expect("probe finish succeeds"), 2);
}
