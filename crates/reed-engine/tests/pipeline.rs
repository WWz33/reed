//! Engine acceptance tests (`docs/spec/architecture.md` §19 M3): ordered
//! reduction under arbitrary worker completion order, panic containment,
//! abort, memory-budget enforcement, seam chain-stitching, and thread-count
//! invariance.

use std::io::Write;
use std::time::Duration;

use reed_core::ChunkId;
use reed_engine::abort::{AbortSignal, abort};
use reed_engine::budget::{MemBudget, ThreadBudget};
use reed_engine::error::EngineError;
use reed_engine::pipeline::{ChunkJob, OrderedSink, run};
use reed_io::bgzf::deflate::Deflater;
use reed_io::chunk::{ChunkBytes, ChunkSource};

/// Collects the exact byte sequence of every record line, in arrival order.
/// The sink re-folds each line exactly as a serial scan would, so any line
/// dropped, duplicated, or reordered changes the digest.
#[derive(Default)]
struct CountJob;

impl ChunkJob for CountJob {
    type Partial = Vec<Vec<u8>>;
    type Scratch = ();

    fn run_chunk(
        &self,
        _chunk: &ChunkBytes,
        body: &[u8],
        _scratch: &mut Self::Scratch,
    ) -> Result<Self::Partial, EngineError> {
        Ok(lines_of(body))
    }

    fn run_seam(
        &self,
        _id: reed_core::ChunkId,
        line: &[u8],
        _scratch: &mut Self::Scratch,
    ) -> Result<Self::Partial, EngineError> {
        Ok(lines_of(line))
    }
}

fn lines_of(bytes: &[u8]) -> Vec<Vec<u8>> {
    bytes
        .split(|&b| b == b'\n')
        .filter(|l| !l.is_empty())
        .map(Vec::from)
        .collect()
}

/// Folds lines exactly as `fold_lines` below, in the order the engine
/// delivers partials.
#[derive(Default)]
struct VecSink {
    fold: u64,
    n_lines: u64,
}

fn fold_line(mut fold: u64, line: &[u8]) -> u64 {
    for &b in line {
        fold = (fold ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
    }
    fold.wrapping_add(1)
}

fn fold_lines(bytes: &[u8]) -> u64 {
    // Same zero seed as VecSink::fold: both sides fold identically.
    let mut fold = 0_u64;
    for line in bytes.split(|&b| b == b'\n') {
        if line.is_empty() {
            continue;
        }
        fold = fold_line(fold, line);
    }
    fold
}

impl OrderedSink<Vec<Vec<u8>>> for VecSink {
    fn accept(&mut self, _id: ChunkId, partial: &mut Vec<Vec<u8>>) -> Result<(), EngineError> {
        for line in partial.drain(..) {
            self.fold = fold_line(self.fold, &line);
            self.n_lines += 1;
        }
        Ok(())
    }

    fn finish(self) -> Result<u64, EngineError> {
        Ok(self.fold)
    }
}

/// Sink for jobs with `Partial = ()`.
#[derive(Default)]
struct UnitSink;

impl OrderedSink<()> for UnitSink {
    fn accept(&mut self, _id: ChunkId, _partial: &mut ()) -> Result<(), EngineError> {
        Ok(())
    }

    fn finish(self) -> Result<u64, EngineError> {
        Ok(0)
    }
}

/// In-memory chunk source.
struct VecSource {
    chunks: std::vec::IntoIter<ChunkBytes>,
}

impl ChunkSource for VecSource {
    fn next_chunk(&mut self) -> Result<Option<ChunkBytes>, reed_io::IoError> {
        Ok(self.chunks.next())
    }
}

/// Compresses `text` into chunks of `chunk_bytes` uncompressed text each,
/// cutting block boundaries mid-line to force seams.
fn make_chunks(text: &[u8], chunk_bytes: usize) -> Vec<ChunkBytes> {
    let mut deflater = Deflater::new(6).expect("invariant: level 6 is valid");
    let mut chunks = Vec::new();
    for (id, piece) in text.chunks(chunk_bytes).enumerate() {
        let mut compressed = Vec::new();
        deflater
            .deflate_block(piece, &mut compressed)
            .expect("invariant: test block fits");
        // Real sources ship a complete block table (one entry per member,
        // empty members as `(size, 0)`) — inflate_chunk walks it.
        let block_len = u32::try_from(compressed.len()).expect("invariant: test block fits u32");
        let blocks = vec![
            (
                block_len,
                u32::try_from(piece.len()).expect("invariant: test block fits u32"),
            ),
            (
                u32::try_from(reed_io::bgzf::block::EOF_BLOCK.len())
                    .expect("invariant: EOF marker fits u32"),
                0,
            ),
        ];
        compressed.extend_from_slice(&reed_io::bgzf::block::EOF_BLOCK);
        chunks.push(ChunkBytes {
            id: ChunkId(id as u64),
            compressed: compressed.into_boxed_slice().into(),
            first_in_block_offset: 0,
            plain: false,
            compressed_start: 0,
            blocks,
            truncate_to: None,
        });
    }
    chunks
}

fn fixture_text(n_records: usize) -> Vec<u8> {
    let mut text = Vec::new();
    for i in 0..n_records {
        writeln!(
            &mut text,
            "chr1\t{}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t1|0\t./.",
            100 + i * 3
        )
        .expect("invariant: write to Vec");
    }
    text
}

fn budget(threads: usize) -> ThreadBudget {
    ThreadBudget {
        threads,
        mem: MemBudget::from_bytes(u64::MAX),
    }
}

#[test]
fn output_is_invariant_across_thread_counts() {
    let text = fixture_text(2_000);
    let chunks = make_chunks(&text, 700); // seams + multiple chunks
    let expected = {
        let mut source = VecSource {
            chunks: chunks.clone().into_iter(),
        };
        let abort = abort();
        run(
            &mut source,
            &CountJob,
            VecSink::default(),
            &budget(1),
            &abort.signal,
        )
        .expect("invariant: run")
    };
    for threads in [2_usize, 3, 7, 16] {
        let mut source = VecSource {
            chunks: chunks.clone().into_iter(),
        };
        let abort = abort();
        let report = run(
            &mut source,
            &CountJob,
            VecSink::default(),
            &budget(threads),
            &abort.signal,
        )
        .expect("invariant: parallel run matches sequential");
        assert_eq!(
            report.sink_report, expected.sink_report,
            "threads={threads}"
        );
        assert_eq!(report.n_chunks, expected.n_chunks, "threads={threads}");
    }
    // Sanity: the fixture must have produced records and multiple chunks.
    assert!(expected.n_chunks > 2, "test must span multiple chunks");
}

/// Regression (01-review D1): a slow chunk must not let later chunk ids
/// overflow the reorder window. The reducer used to pull finished results
/// into the ring while chunk 0 was still running, freeing result-channel
/// slots until ids exceeded the ring capacity and the `insert` assert
/// panicked. With real tickets the reader blocks at the token budget, so
/// the run completes instead.
#[test]
fn slow_first_chunk_does_not_overflow_the_reorder_window() {
    struct DelayFirstJob;
    impl ChunkJob for DelayFirstJob {
        type Partial = Vec<Vec<u8>>;
        type Scratch = ();
        fn run_chunk(
            &self,
            chunk: &ChunkBytes,
            body: &[u8],
            _scratch: &mut Self::Scratch,
        ) -> Result<Self::Partial, EngineError> {
            if chunk.id.get() == 0 {
                std::thread::sleep(Duration::from_millis(500));
            }
            Ok(lines_of(body))
        }
        fn run_seam(
            &self,
            _id: ChunkId,
            line: &[u8],
            _scratch: &mut Self::Scratch,
        ) -> Result<Self::Partial, EngineError> {
            Ok(lines_of(line))
        }
    }
    // Far more chunks than the old window (tickets + workers), so the
    // fast chunks would overflow the ring while chunk 0 sleeps.
    let text = fixture_text(8_000);
    let chunks = make_chunks(&text, 500);
    assert!(
        chunks.len() >= 60,
        "test needs many chunks, got {}",
        chunks.len()
    );
    let n_chunks = chunks.len() as u64;
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let report = run(
        &mut source,
        &DelayFirstJob,
        VecSink::default(),
        &budget(8),
        &abort.signal,
    )
    .expect("invariant: slow chunk must not overflow the reorder window");
    assert_eq!(report.n_chunks, n_chunks);
}

#[test]
fn seam_records_are_counted_exactly_once() {
    // 50 records compressed as one block each is too coarse; 100-byte
    // chunks guarantee mid-line cuts and thus seams.
    let text = fixture_text(50);
    let all_chunks = make_chunks(&text, 100);
    let n_chunks = all_chunks.len() as u64;
    assert!(
        n_chunks > 10,
        "test needs many seam-rich chunks, got {n_chunks}"
    );
    let mut seq_source = VecSource {
        chunks: all_chunks.clone().into_iter(),
    };
    let abort2 = abort();
    let seq = run(
        &mut seq_source,
        &CountJob,
        VecSink::default(),
        &budget(1),
        &abort2.signal,
    )
    .expect("invariant: sequential reference");
    let mut source = VecSource {
        chunks: all_chunks.into_iter(),
    };
    let abort = abort();
    let report = run(
        &mut source,
        &CountJob,
        VecSink::default(),
        &budget(4),
        &abort.signal,
    )
    .expect("invariant: run with seams");
    assert_eq!(
        report.sink_report, seq.sink_report,
        "parallel must equal sequential"
    );
    assert_eq!(
        seq.sink_report,
        fold_lines(&text),
        "sequential must equal a serial scan"
    );
    assert_eq!(report.n_chunks, n_chunks);
}

#[test]
fn worker_panic_becomes_worker_panicked() {
    struct PanickyJob;
    impl ChunkJob for PanickyJob {
        type Partial = ();
        type Scratch = ();
        // The panic *message* is the contract under test (the engine
        // captures it verbatim), so an explicit `panic!` is required here.
        #[allow(clippy::panic, clippy::manual_assert)]
        fn run_chunk(
            &self,
            chunk: &ChunkBytes,
            _body: &[u8],
            (): &mut (),
        ) -> Result<(), EngineError> {
            if chunk.id.get() == 1 {
                panic!("boom on chunk 1");
            }
            Ok(())
        }
        fn run_seam(
            &self,
            _id: reed_core::ChunkId,
            _line: &[u8],
            (): &mut (),
        ) -> Result<(), EngineError> {
            Ok(())
        }
    }
    let text = fixture_text(200);
    let chunks = make_chunks(&text, 500);
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let err = run(
        &mut source,
        &PanickyJob,
        UnitSink,
        &budget(3),
        &abort.signal,
    )
    .unwrap_err();
    match err {
        EngineError::WorkerPanicked { chunk, message } => {
            assert_eq!(chunk.get(), 1);
            assert_eq!(message, "boom on chunk 1");
        }
        other => panic!("expected WorkerPanicked, got {other:?}"),
    }
}

/// doc_v15 D15-40: a panicking input source surfaces as the typed
/// `ReaderPanicked` instead of unwinding out of the scope with a raw panic
/// (which bypassed the single error exit; exit 101 in the CLI).
#[test]
fn reader_panic_becomes_reader_panicked() {
    struct PanickySource {
        chunks: std::vec::IntoIter<ChunkBytes>,
        good_chunks: usize,
    }
    impl ChunkSource for PanickySource {
        // The panic message is the contract under test, so the assert is
        // deliberately allowed to unwind.
        fn next_chunk(&mut self) -> Result<Option<ChunkBytes>, reed_io::IoError> {
            assert!(self.good_chunks != 0, "boom in the reader");
            self.good_chunks -= 1;
            Ok(self.chunks.next())
        }
    }
    let text = fixture_text(200);
    let chunks = make_chunks(&text, 500);
    let mut source = PanickySource {
        chunks: chunks.into_iter(),
        good_chunks: 1,
    };
    let abort = abort();
    let err = run(
        &mut source,
        &CountJob,
        VecSink::default(),
        &budget(3),
        &abort.signal,
    )
    .unwrap_err();
    match err {
        EngineError::ReaderPanicked { message } => {
            assert_eq!(message, "boom in the reader");
        }
        other => panic!("expected ReaderPanicked, got {other:?}"),
    }
}

#[test]
fn external_abort_stops_the_run() {
    struct SlowJob;
    impl ChunkJob for SlowJob {
        type Partial = ();
        type Scratch = ();
        fn run_chunk(
            &self,
            _chunk: &ChunkBytes,
            _body: &[u8],
            (): &mut (),
        ) -> Result<(), EngineError> {
            std::thread::sleep(Duration::from_millis(5));
            Ok(())
        }
        fn run_seam(
            &self,
            _id: reed_core::ChunkId,
            _line: &[u8],
            (): &mut (),
        ) -> Result<(), EngineError> {
            Ok(())
        }
    }
    let text = fixture_text(5_000);
    let chunks = make_chunks(&text, 500);
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    // Abort shortly after the run starts; the pipeline must observe it at
    // its next blocking point and return Aborted.
    {
        let handle = abort.handle.clone();
        std::thread::spawn(move || {
            std::thread::sleep(Duration::from_millis(50));
            handle.trigger();
        });
    }
    let result = run(&mut source, &SlowJob, UnitSink, &budget(4), &abort.signal);
    assert!(matches!(result, Err(EngineError::Aborted)));
}

#[test]
fn memory_budget_stops_the_run() {
    // Chunks compress to a few dozen bytes; a 64 B budget trips as soon as
    // more than one chunk is in flight (tickets = 2 × workers).
    let text = fixture_text(2_000);
    let chunks = make_chunks(&text, 2_000);
    assert!(chunks.len() > 3, "test needs several chunks");
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let b = ThreadBudget {
        threads: 4,
        mem: MemBudget::from_bytes(64),
    };
    let result = run(
        &mut source,
        &CountJob,
        VecSink::default(),
        &b,
        &abort.signal,
    );
    assert!(
        matches!(result, Err(EngineError::MemBudgetExceeded { .. })),
        "expected MemBudgetExceeded, got {result:?}"
    );
}

#[test]
fn source_errors_propagate() {
    struct FailingSource;
    impl ChunkSource for FailingSource {
        fn next_chunk(&mut self) -> Result<Option<ChunkBytes>, reed_io::IoError> {
            Err(reed_io::IoError::Message("disk exploded".into()))
        }
    }
    let mut source = FailingSource;
    let abort = abort();
    let err = run(
        &mut source,
        &CountJob,
        VecSink::default(),
        &budget(3),
        &abort.signal,
    )
    .unwrap_err();
    // C5: the transport error keeps its type (doc_v2 03 §4.4), so the locus
    // and source chain survive to the caller.
    assert!(
        matches!(
            err,
            EngineError::Input(reed_io::IoError::Message(ref m)) if m.contains("disk exploded")
        ),
        "unexpected error: {err:?}"
    );
}

#[test]
fn partials_arrive_in_chunk_order_at_the_sink() {
    // A job that records its own chunk id; the sink asserts ids increase.
    struct IdSink {
        last_id: u64,
        n_seams: u64,
    }
    impl OrderedSink<u64> for IdSink {
        fn accept(&mut self, _id: ChunkId, partial: &mut u64) -> Result<(), EngineError> {
            if *partial == u64::MAX {
                self.n_seams += 1;
                return Ok(());
            }
            // Chunk ids arrive strictly ascending (seam markers excluded).
            assert!(
                *partial > self.last_id || self.last_id == 0,
                "chunk ids must arrive in order: {} after {}",
                partial,
                self.last_id
            );
            self.last_id = *partial;
            Ok(())
        }
        fn finish(self) -> Result<u64, EngineError> {
            Ok(self.last_id)
        }
    }
    // Sleep per chunk id parity forces out-of-order worker completion.
    struct SleepJob;
    impl ChunkJob for SleepJob {
        type Partial = u64;
        type Scratch = ();
        fn run_chunk(
            &self,
            chunk: &ChunkBytes,
            _body: &[u8],
            (): &mut (),
        ) -> Result<u64, EngineError> {
            if chunk.id.get().is_multiple_of(2) {
                std::thread::sleep(Duration::from_millis(2));
            }
            Ok(chunk.id.get())
        }
        fn run_seam(
            &self,
            _id: reed_core::ChunkId,
            _line: &[u8],
            (): &mut (),
        ) -> Result<u64, EngineError> {
            Ok(u64::MAX)
        }
    }
    let text = fixture_text(3_000);
    let chunks = make_chunks(&text, 600);
    let n_chunks = chunks.len();
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let report = run(
        &mut source,
        &SleepJob,
        IdSink {
            last_id: 0,
            n_seams: 0,
        },
        &budget(6),
        &abort.signal,
    )
    .expect("invariant: ordered delivery");
    assert_eq!(report.sink_report, (n_chunks - 1) as u64);
}

/// R3 gate (03-architecture.md §4.2): the memory budget is backpressure —
/// the run *completes* with a small pool, and the observed in-flight peak
/// stays within the budget.
#[test]
fn memory_budget_bounds_in_flight_bytes() {
    // Chunks of ~1 KB compressed (footprint ≈ 8 KB each): a 64 KB pool
    // admits at most a handful in flight, and the run still finishes.
    let text = fixture_text(20_000);
    let chunks = make_chunks(&text, 1_000);
    assert!(chunks.len() > 20, "test needs many chunks");
    let budget_bytes: u64 = 64 * 1024;
    let b = ThreadBudget {
        threads: 4,
        mem: MemBudget::from_bytes(budget_bytes),
    };
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let report = run(
        &mut source,
        &CountJob,
        VecSink::default(),
        &b,
        &abort.signal,
    )
    .expect("invariant: backpressure completes the run");
    assert!(
        report.metrics.in_flight_peak_bytes <= budget_bytes,
        "in-flight peak {} must respect the budget {budget_bytes}",
        report.metrics.in_flight_peak_bytes
    );
    assert!(
        report.metrics.in_flight_peak_bytes > 0,
        "peak must be observed"
    );
}

/// S4 gate: the sequential path (`threads <= 2`) must produce the same bytes
/// as the parallel path, including seam records.
#[test]
fn sequential_and_parallel_outputs_agree() {
    let text = fixture_text(3_000);
    let chunks = make_chunks(&text, 700);
    let reference = {
        let mut source = VecSource {
            chunks: chunks.clone().into_iter(),
        };
        let abort = abort();
        run(
            &mut source,
            &CountJob,
            VecSink::default(),
            &budget(8),
            &abort.signal,
        )
        .expect("invariant: parallel run")
    };
    for threads in [1_usize, 2] {
        let mut source = VecSource {
            chunks: chunks.clone().into_iter(),
        };
        let abort = abort();
        let report = run(
            &mut source,
            &CountJob,
            VecSink::default(),
            &budget(threads),
            &abort.signal,
        )
        .expect("invariant: sequential run");
        assert_eq!(
            report.sink_report, reference.sink_report,
            "threads={threads} must equal the parallel fold"
        );
        assert_eq!(report.n_chunks, reference.n_chunks, "threads={threads}");
        assert_eq!(report.sink_report, fold_lines(&text), "threads={threads}");
    }
}

/// S3 gate: a record split across more than ten chunks reassembles exactly.
#[test]
fn stitcher_reassembles_records_across_ten_chunks() {
    // 100-byte records in 10-byte chunks: every record spans ~10 seams.
    let text = fixture_text(100);
    let chunks = make_chunks(&text, 10);
    assert!(chunks.len() > 100, "test needs many seam-rich chunks");
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let report = run(
        &mut source,
        &CountJob,
        VecSink::default(),
        &budget(4),
        &abort.signal,
    )
    .expect("invariant: seam-heavy run");
    assert_eq!(report.sink_report, fold_lines(&text));
}

/// S1/S2 gate: with `threads = 8 × cores` and a tiny memory budget, an
/// external abort returns `Aborted` promptly instead of hanging on a permit
/// wait, and every permit is returned (no in-flight residue).
#[test]
fn abort_at_eight_times_the_cores_returns_without_leaking_permits() {
    struct SlowJob;
    impl ChunkJob for SlowJob {
        type Partial = ();
        type Scratch = ();
        fn run_chunk(
            &self,
            _chunk: &ChunkBytes,
            _body: &[u8],
            (): &mut (),
        ) -> Result<(), EngineError> {
            // Long enough that the abort lands mid-run even with 8 × cores
            // workers chewing through the chunk list.
            std::thread::sleep(Duration::from_millis(50));
            Ok(())
        }
        fn run_seam(
            &self,
            _id: reed_core::ChunkId,
            _line: &[u8],
            (): &mut (),
        ) -> Result<(), EngineError> {
            Ok(())
        }
    }
    let text = fixture_text(20_000);
    let chunks = make_chunks(&text, 500);
    let cores = std::thread::available_parallelism().map_or(4, std::num::NonZeroUsize::get);
    let b = ThreadBudget {
        threads: cores * 8,
        mem: MemBudget::from_bytes(64 * 1024),
    };
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    {
        let handle = abort.handle.clone();
        std::thread::spawn(move || {
            std::thread::sleep(Duration::from_millis(100));
            handle.trigger();
        });
    }
    let started = std::time::Instant::now();
    let result = run(&mut source, &SlowJob, UnitSink, &b, &abort.signal);
    let elapsed = started.elapsed();
    assert!(
        matches!(result, Err(EngineError::Aborted)),
        "expected Aborted, got {result:?}"
    );
    assert!(
        elapsed < Duration::from_secs(2),
        "abort must return within 2 s, took {elapsed:?}"
    );
    assert!(
        abort.signal.is_aborted(),
        "the flag stays set after the run"
    );
}

/// S2 gate: after a worker panic the run fails promptly, and the panic is
/// the recorded cause (not a downstream `Aborted`). The permit accounting
/// itself is locked by the `permit_guard_returns_its_bytes_on_drop` unit
/// test, since the engine cannot return metrics on the error path.
#[test]
fn worker_panic_returns_every_permit() {
    struct PanickyJob;
    impl ChunkJob for PanickyJob {
        type Partial = ();
        type Scratch = ();
        #[allow(clippy::panic, clippy::manual_assert)]
        fn run_chunk(
            &self,
            chunk: &ChunkBytes,
            _body: &[u8],
            (): &mut (),
        ) -> Result<(), EngineError> {
            if chunk.id.get() == 1 {
                panic!("boom on chunk 1");
            }
            Ok(())
        }
        fn run_seam(
            &self,
            _id: reed_core::ChunkId,
            _line: &[u8],
            (): &mut (),
        ) -> Result<(), EngineError> {
            Ok(())
        }
    }
    let text = fixture_text(20_000);
    let chunks = make_chunks(&text, 1_000);
    assert!(chunks.len() > 20, "test needs many chunks");
    let b = ThreadBudget {
        threads: 4,
        mem: MemBudget::from_bytes(64 * 1024),
    };
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let started = std::time::Instant::now();
    let err = run(&mut source, &PanickyJob, UnitSink, &b, &abort.signal).unwrap_err();
    assert!(
        matches!(err, EngineError::WorkerPanicked { chunk, .. } if chunk.get() == 1),
        "expected WorkerPanicked on chunk 1, got {err:?}"
    );
    assert!(
        started.elapsed() < Duration::from_secs(2),
        "the panic must stop the run promptly, took {:?}",
        started.elapsed()
    );
    assert!(abort.signal.is_aborted(), "the panic must abort the run");
}

/// S5 gate: the split metrics are populated on a real run (inflate and job
/// time non-zero, wait counters consistent).
#[test]
fn stage_metrics_split_inflate_and_job_time() {
    let text = fixture_text(20_000);
    let chunks = make_chunks(&text, 1_000);
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let report = run(
        &mut source,
        &CountJob,
        VecSink::default(),
        &budget(4),
        &abort.signal,
    )
    .expect("invariant: run");
    let m = &report.metrics;
    assert!(
        m.inflate_time > Duration::ZERO,
        "inflate time must be measured"
    );
    assert!(m.job_time > Duration::ZERO, "job time must be measured");
    assert!(
        m.worker_busy >= m.inflate_time + m.job_time,
        "busy covers both"
    );
    assert_eq!(m.in_flight_final_bytes, 0, "no permit may stay checked out");
    assert_eq!(m.n_chunks_read, report.n_chunks, "every chunk is accounted");
}

// ---------------------------------------------------------------------------
// doc_v9 (01-review.md §5): reducer-side error paths must return, not hang.
// The pre-existing fault-injection tests all used fixtures smaller than the
// ticket window, where the reader reaches EOF before the reducer errors; a
// reducer error with the reader blocked on a ticket (many chunks) deadlocked
// the scope join. Every case runs at both scales (index.md §1.3).
// ---------------------------------------------------------------------------

/// Records every delivered line; can fail or panic on a chosen chunk.
struct InjectableSink {
    n_lines: u64,
    fail_at: Option<u64>,
    panic_at: Option<u64>,
}

impl OrderedSink<Vec<Vec<u8>>> for InjectableSink {
    fn accept(&mut self, _id: ChunkId, partial: &mut Vec<Vec<u8>>) -> Result<(), EngineError> {
        if let Some(at) = self.fail_at
            && self.n_lines >= at
        {
            return Err(EngineError::job("sink exploded"));
        }
        #[allow(clippy::panic, reason = "the panic is the fault under test")]
        if let Some(at) = self.panic_at
            && self.n_lines >= at
        {
            panic!("sink panicked");
        }
        self.n_lines += partial.len() as u64;
        Ok(())
    }
    fn finish(self) -> Result<u64, EngineError> {
        Ok(self.n_lines)
    }
}

/// A job whose `run_seam` always fails (D9-1b).
struct FailSeamJob;

impl ChunkJob for FailSeamJob {
    type Partial = Vec<Vec<u8>>;
    type Scratch = ();
    fn run_chunk(
        &self,
        _chunk: &ChunkBytes,
        body: &[u8],
        _s: &mut (),
    ) -> Result<Self::Partial, EngineError> {
        Ok(lines_of(body))
    }
    fn run_seam(
        &self,
        _id: ChunkId,
        _line: &[u8],
        _s: &mut (),
    ) -> Result<Self::Partial, EngineError> {
        Err(EngineError::job("seam exploded"))
    }
}

/// Sink that fails on the *first* delivered chunk.
struct FirstChunkFailSink;
impl OrderedSink<Vec<Vec<u8>>> for FirstChunkFailSink {
    fn accept(&mut self, _id: ChunkId, _p: &mut Vec<Vec<u8>>) -> Result<(), EngineError> {
        Err(EngineError::job("first chunk exploded"))
    }
    fn finish(self) -> Result<u64, EngineError> {
        Ok(0)
    }
}

fn elapsed_secs(started: std::time::Instant) -> f64 {
    started.elapsed().as_secs_f64()
}

/// D9-3: an unterminated final record is rejected, not silently dropped, on
/// both the sequential and parallel paths.
#[test]
fn unterminated_final_record_is_rejected() {
    let mut text = fixture_text(50);
    assert_eq!(text.pop(), Some(b'\n'), "strip the final newline");
    for threads in [1_usize, 4] {
        for chunk_bytes in [40_000usize, 200] {
            let chunks = make_chunks(&text, chunk_bytes);
            let mut source = VecSource {
                chunks: chunks.into_iter(),
            };
            let abort = abort();
            let err = run(
                &mut source,
                &CountJob,
                VecSink::default(),
                &budget(threads),
                &abort.signal,
            )
            .expect_err("an unterminated final record must fail the run");
            assert!(
                err.to_string().contains("ends inside a record"),
                "threads={threads} chunks={chunk_bytes}: got {err:?}"
            );
        }
    }
}

/// The complement of the rejection: a normal newline-terminated input still
/// delivers every record (guards against over-tightening D9-3).
#[test]
fn terminated_input_delivers_every_record() {
    let text = fixture_text(50);
    for threads in [1_usize, 4] {
        let chunks = make_chunks(&text, 200);
        let mut source = VecSource {
            chunks: chunks.into_iter(),
        };
        let abort = abort();
        let report = run(
            &mut source,
            &CountJob,
            VecSink::default(),
            &budget(threads),
            &abort.signal,
        )
        .expect("a terminated input must succeed");
        assert_eq!(report.sink_report, fold_lines(&text), "threads={threads}");
    }
}

#[test]
fn reducer_sink_error_returns_instead_of_hanging() {
    for (n_records, chunk_bytes) in [(2_000usize, 40_000usize), (20_000, 300)] {
        let text = fixture_text(n_records);
        let chunks = make_chunks(&text, chunk_bytes);
        let mut source = VecSource {
            chunks: chunks.into_iter(),
        };
        let abort = abort();
        let started = std::time::Instant::now();
        let err = run(
            &mut source,
            &CountJob,
            InjectableSink {
                n_lines: 0,
                fail_at: Some(5),
                panic_at: None,
            },
            &budget(4),
            &abort.signal,
        )
        .unwrap_err();
        assert!(
            elapsed_secs(started) < 5.0,
            "HANG on {n_records} records: reducer sink error did not return"
        );
        // The recorded cause, not the Aborted consequence (§2.2 要点 2).
        match err {
            EngineError::Job(ref m) if m.to_string().contains("sink exploded") => {}
            other => panic!("expected the sink error, got {other:?}"),
        }
    }
}

#[test]
fn reducer_seam_error_returns_instead_of_hanging() {
    for (n_records, chunk_bytes) in [(2_000usize, 40_000usize), (20_000, 300)] {
        let text = fixture_text(n_records);
        let chunks = make_chunks(&text, chunk_bytes);
        let mut source = VecSource {
            chunks: chunks.into_iter(),
        };
        let abort = abort();
        let started = std::time::Instant::now();
        let err = run(
            &mut source,
            &FailSeamJob,
            VecSink::default(),
            &budget(4),
            &abort.signal,
        )
        .unwrap_err();
        assert!(
            elapsed_secs(started) < 5.0,
            "HANG on {n_records} records: run_seam error did not return"
        );
        match err {
            EngineError::Job(ref m) if m.to_string().contains("seam exploded") => {}
            other => panic!("expected the seam error, got {other:?}"),
        }
    }
}

#[test]
fn reducer_panic_returns_instead_of_hanging() {
    for (n_records, chunk_bytes) in [(2_000usize, 40_000usize), (20_000, 300)] {
        let text = fixture_text(n_records);
        let chunks = make_chunks(&text, chunk_bytes);
        let mut source = VecSource {
            chunks: chunks.into_iter(),
        };
        let abort = abort();
        let started = std::time::Instant::now();
        let err = run(
            &mut source,
            &CountJob,
            InjectableSink {
                n_lines: 0,
                fail_at: None,
                panic_at: Some(5),
            },
            &budget(4),
            &abort.signal,
        )
        .unwrap_err();
        assert!(
            elapsed_secs(started) < 5.0,
            "HANG on {n_records} records: reducer panic did not return"
        );
        match err {
            EngineError::ReducerPanicked { ref message, .. } => {
                assert!(
                    message.contains("sink panicked"),
                    "panic message lost: {message}"
                );
            }
            other => panic!("expected ReducerPanicked, got {other:?}"),
        }
        assert!(abort.signal.is_aborted(), "the panic must abort the run");
    }
}

/// `sink.finish` runs on the reducer, outside the per-chunk `deliver!`
/// (01-review §2.3, D9-1c corner). It is wrapped by the same `catch_unwind`.
#[test]
fn reducer_finish_error_returns_instead_of_hanging() {
    struct FinishFailSink;
    impl OrderedSink<Vec<Vec<u8>>> for FinishFailSink {
        fn accept(&mut self, _id: ChunkId, _p: &mut Vec<Vec<u8>>) -> Result<(), EngineError> {
            Ok(())
        }
        fn finish(self) -> Result<u64, EngineError> {
            Err(EngineError::job("finish exploded"))
        }
    }
    let text = fixture_text(20_000);
    let chunks = make_chunks(&text, 100);
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let started = std::time::Instant::now();
    let err = run(
        &mut source,
        &CountJob,
        FinishFailSink,
        &budget(4),
        &abort.signal,
    )
    .unwrap_err();
    assert!(elapsed_secs(started) < 5.0, "finish error hung");
    match err {
        EngineError::Job(ref m) if m.to_string().contains("finish exploded") => {}
        other => panic!("expected the finish error, got {other:?}"),
    }
}

/// Smallest D9-1 shape: a sink that fails on its very first chunk, with a
/// fixture far larger than the ticket window.
#[test]
fn reducer_first_chunk_sink_error_returns() {
    let text = fixture_text(20_000);
    let chunks = make_chunks(&text, 300);
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let started = std::time::Instant::now();
    let err = run(
        &mut source,
        &CountJob,
        FirstChunkFailSink,
        &budget(4),
        &abort.signal,
    )
    .unwrap_err();
    assert!(elapsed_secs(started) < 5.0, "HANG: first-chunk sink error");
    assert!(matches!(err, EngineError::Job(_)), "got {err:?}");
}

/// A context with no external cancellation source (`RunContext::idle`) must
/// still fail promptly: the engine substitutes its own channel, so the first
/// error wakes every stage instead of being recorded on a throwaway handle.
#[test]
fn idle_signal_still_wakes_waiters_on_a_sink_error() {
    let text = fixture_text(20_000);
    let chunks = make_chunks(&text, 300);
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let started = std::time::Instant::now();
    let err = run(
        &mut source,
        &CountJob,
        FirstChunkFailSink,
        &budget(4),
        AbortSignal::idle(),
    )
    .unwrap_err();
    assert!(elapsed_secs(started) < 5.0, "HANG: idle-signal sink error");
    assert!(matches!(err, EngineError::Job(_)), "got {err:?}");
}

/// doc_v9 D9-6: the seam job runs on the reducer; its time must be counted
/// on the parallel path too (it was invisible — `job_time` measured only the
/// workers). A sleeping `run_seam` makes the difference unambiguous.
#[test]
fn seam_time_is_counted_on_the_parallel_path() {
    struct SleepSeamJob;
    impl ChunkJob for SleepSeamJob {
        type Partial = Vec<Vec<u8>>;
        type Scratch = ();
        fn run_chunk(
            &self,
            _chunk: &ChunkBytes,
            body: &[u8],
            _s: &mut (),
        ) -> Result<Self::Partial, EngineError> {
            Ok(lines_of(body))
        }
        fn run_seam(
            &self,
            _id: ChunkId,
            line: &[u8],
            _s: &mut (),
        ) -> Result<Self::Partial, EngineError> {
            std::thread::sleep(Duration::from_millis(1));
            Ok(lines_of(line))
        }
    }
    // 60-byte chunks cut nearly every record → many seams.
    let text = fixture_text(200);
    let chunks = make_chunks(&text, 60);
    assert!(chunks.len() > 100, "need many seams, got {}", chunks.len());
    let mut source = VecSource {
        chunks: chunks.into_iter(),
    };
    let abort = abort();
    let report = run(
        &mut source,
        &SleepSeamJob,
        VecSink::default(),
        &budget(4),
        &abort.signal,
    )
    .expect("run");
    // ~130 seams × 1 ms ≈ 130 ms; the buggy parallel path reported < 1 ms.
    assert!(
        report.metrics.job_time > Duration::from_millis(50),
        "parallel job_time must include reducer-side seams, got {:?}",
        report.metrics.job_time
    );
}

/// doc_v9 D9-5: `in_flight_peak_bytes` stores the estimated footprint
/// (compressed × `MEM_FACTOR`), and the sequential path reports a real peak
/// rather than a hard-coded zero.
#[test]
fn in_flight_peak_is_the_estimated_footprint() {
    let text = fixture_text(2_000);
    let chunks = make_chunks(&text, 1_000);
    assert!(chunks.len() > 3);
    for threads in [1_usize, 4] {
        let mut source = VecSource {
            chunks: chunks.clone().into_iter(),
        };
        let abort = abort();
        let report = run(
            &mut source,
            &CountJob,
            VecSink::default(),
            &budget(threads),
            &abort.signal,
        )
        .expect("run");
        let peak = report.metrics.in_flight_peak_bytes;
        assert!(peak > 0, "threads={threads}: peak must be observed");
        assert_eq!(
            peak % reed_engine::budget::MEM_FACTOR,
            0,
            "threads={threads}: peak {peak} must be a footprint multiple"
        );
    }
}
