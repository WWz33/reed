//! `run_filter`: the L4 filter driver (§11.4). Only this layer sees both
//! the engine and the strategies, so the strategy choice lives here. The
//! compiled [`FilterPlan`] executes as `SinglePass` (one chunk pipeline:
//! head → mask → tail → edit → worker-local deflate) or `TwoPassReparse`
//! (pass0 = GT-only per-sample missing reduction; pass1 = SinglePass over
//! the surviving columns). The ordered sink appends worker-compressed
//! BGZF blocks in chunk order and feeds the tabix indexer while writing
//! (§6.6) — no second read for `--write-index`.
//!
//! The per-record stage sequence itself lives in
//! [`record_pipeline`](record_pipeline::RecordPipeline); the strategy files
//! only decide what to do with a record.

// Casts in this file are bounded by construction: Sample counts fit u32 (validated against the header).
#![allow(clippy::cast_possible_truncation)]

use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use reed_core::ChunkId;
use reed_core::sample::SampleMask;
use reed_engine::budget::ThreadBudget;

use crate::context::RunContext;
use reed_engine::error::EngineError;
use reed_engine::pipeline::{OrderedSink, run};
use reed_filter::FilterError;
use reed_filter::funnel::{FilterReport, FunnelPartial};
// Internal use point (v0.7 F-04): the facade drives the deprecated strategy
// hook; callers should use [`FilterOptions::set_strategy_name`] instead.
#[allow(deprecated)]
use reed_filter::plan::{ExecStrategy, HeadRule};
use reed_filter::spec::{FilterSpec, SampleList};
use reed_io::write::index::Indexer;
use reed_io::write::ordered_output::{OrderedOutput, PendingOrderedOutput};

mod emit;
mod mid_stage;
pub(crate) mod pass0;
pub(crate) mod record_pipeline;
mod report;
mod single_pass;

use emit::EmitJob;
use mid_stage::mid_stage;
use pass0::{
    MatrixOutput, SiteMatrix, estimate_records, mind_keep, plan_mode, prune_config,
    run_matrix_pass, survivor_words,
};
use single_pass::{FilterJob, FilterPartial};

// Re-exported so `reed::filter::WriteIndex` keeps working (the type lives in
// reed-io's write layer, shared with `reed index`).
pub use reed_io::write::index::WriteIndex;

/// Run options.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct FilterOptions {
    /// Output path; `None` = stdout (plain VCF).
    pub output: Option<PathBuf>,
    /// Write a `.csi` (default) or `.tbi` index next to the output.
    pub write_index: WriteIndex,
    /// BGZF compression level (1–9; htslib default 6).
    pub compress_level: u8,
    /// Test-only strategy override (§11.4: the chosen strategy lands in
    /// the report either way). Hidden from the docs (doc_v11 N10).
    ///
    /// Deprecated in 0.7 (v0.7 F-04): the type is an internal `reed-filter`
    /// hook, not a designed API. Use [`FilterOptions::set_strategy_name`], or
    /// let the driver choose. The field stays for one major so existing
    /// struct literals keep building; removal is planned for 0.8.
    #[allow(deprecated)]
    #[doc(hidden)]
    #[deprecated(
        since = "0.7.0",
        note = "internal strategy hook; use FilterOptions::set_strategy_name"
    )]
    pub strategy: Option<ExecStrategy>,
    /// The `##reed_command` line (captured argv).
    pub command_line: String,
    /// Write the `--timing` report here (doc_v3 03 O10): per-phase wall time
    /// plus the engine's chunk/worker-busy/in-flight metrics. The same text
    /// is in the returned report (`FilterReport::timing_text`), which the CLI
    /// prints at `--verbosity 2`; the driver itself never prints.
    pub timing: Option<PathBuf>,
    /// Write the JSON report here.
    pub report_json: Option<PathBuf>,
    /// Sample lists naming samples absent from the header only warn
    /// (bcftools `--force-samples`).
    pub force_samples: bool,
    /// Index-accelerated regions (`-r/-R`): the reader seeks to the range the
    /// index maps them to; the spec's `targets` predicate drops records
    /// outside them.
    pub regions: Vec<reed_io::chunk::region::Region>,
    /// Directory for the stdin spill of multi-pass runs (default: the
    /// platform temp directory).
    pub tmp_dir: Option<PathBuf>,
    /// Explicit output compression (`-O v|z`); `None` infers it from the
    /// output path's extension.
    pub output_compressed: Option<bool>,
    /// BCF output (`-Ob` = level 6, `-Ou` = level 0).
    pub output_bcf: Option<u8>,
    /// Suppress the `##reed_*` provenance lines (`--no-version`).
    pub no_version: bool,
    /// Suppress only the `##reed_command` line (`--no-command`): the recorded
    /// argv carries environment information (binary path, `--threads`), so
    /// the body is the deterministic artefact and the header is not
    /// (doc_v4 01 F4-8).
    pub no_command: bool,
}

impl Default for FilterOptions {
    /// `compress_level` defaults to htslib's 6 (doc_v7 D7-22: the derived
    /// default was 0, contradicting the field's own documentation and
    /// silently disabling compression for library callers).
    #[allow(deprecated)]
    fn default() -> Self {
        Self {
            output: None,
            write_index: WriteIndex::default(),
            compress_level: 6,
            strategy: None,
            command_line: String::new(),
            timing: None,
            report_json: None,
            force_samples: false,
            regions: Vec::new(),
            tmp_dir: None,
            output_compressed: None,
            output_bcf: None,
            no_version: false,
            no_command: false,
        }
    }
}

#[allow(deprecated)]
impl FilterOptions {
    /// Selects the test-only execution-strategy override by its stable name:
    /// `single_pass`, `two_pass_reparse` or `sketch_then_emit`.
    ///
    /// This is the facade's name-based seam over `reed-filter`'s internal
    /// strategy hook (v0.7 F-04): the enum itself is hidden and deprecated, so
    /// the CLI and other in-repo callers never name it. Passing an unknown name
    /// does not change the options.
    ///
    /// # Errors
    ///
    /// Returns a usage-classed [`crate::Error`] for a name outside the three variants.
    pub fn set_strategy_name(&mut self, name: &str) -> Result<(), crate::Error> {
        self.strategy = Some(match name {
            "single_pass" => ExecStrategy::SinglePass,
            "two_pass_reparse" => ExecStrategy::TwoPassReparse,
            "sketch_then_emit" => ExecStrategy::SketchThenEmit,
            other => {
                return Err(crate::Error::usage(format!("unknown strategy {other:?}")));
            }
        });
        Ok(())
    }
}

/// Pass1's source: the still-unconsumed first open (single-pass runs), else
/// a fresh stream from the input's replay capability.
fn open_pass1(
    first: &mut Option<crate::input::OpenedInput>,
    capability: &crate::input::InputCapability,
    regions: &[reed_io::chunk::region::Region],
) -> Result<crate::input::OpenedInput, FilterError> {
    match first.take() {
        Some(opened) => Ok(opened),
        None => capability.replay(regions).map_err(io_err),
    }
}

fn io_err(e: reed_io::error::IoError) -> FilterError {
    match e {
        // A missing capability is a command-line problem (doc_v30 R06); the
        // facade's `Error::kind` maps `FilterError::Usage` to exit 2.
        capability @ reed_io::error::IoError::Capability { .. } => {
            FilterError::Usage(capability.to_string())
        }
        // Keep the original OS error (and its `io::ErrorKind`) as the direct
        // payload instead of re-wrapping its text.
        reed_io::error::IoError::Io(inner) => FilterError::Io(inner),
        // Other transport failures keep their typed `IoError` as the source
        // of a boxed `io::Error`, so `Locus` and the inner chain survive.
        other => FilterError::Io(std::io::Error::other(other)),
    }
}

/// Maps a transport error inside a chunk job.
fn job_err(e: reed_io::error::IoError) -> EngineError {
    EngineError::from(e)
}

fn ferr(err: EngineError) -> FilterError {
    FilterError::Io(std::io::Error::other(err))
}

/// The output sink both pass1 strategies use (doc_v25 08 §3 ②).
/// How to open the output stream: a file (atomic, doc_v26 V26-08) or stdout.
enum OutputTarget {
    /// A file: the writer plus the atomic owner that publishes it.
    File(Box<dyn Write + Send>, reed_io::write::atomic::AtomicFile),
    /// stdout, which has no file to publish.
    Stdout(Box<dyn Write + Send>),
}

#[allow(clippy::too_many_arguments)]
fn output_sink(
    target: OutputTarget,
    compressed: bool,
    level: u8,
    indexer: Option<Indexer>,
    index_path: Option<PathBuf>,
    contig_names: Arc<[Vec<u8>]>,
    slot: Arc<Mutex<Option<FunnelPartial>>>,
    pending: Arc<Mutex<Option<PendingOrderedOutput>>>,
) -> OutputSink {
    let (writer, atomic) = match target {
        OutputTarget::File(w, a) => (w, Some(a)),
        OutputTarget::Stdout(w) => (w, None),
    };
    let out = OrderedOutput::new(writer, compressed, level, indexer, index_path, contig_names);
    OutputSink {
        // doc_v26 V26-08: with a file output the sink owns the atomic
        // temporary; `finish` flushes it and the driver publishes it only
        // after the input-completeness check (doc_v28 V28-06).
        out: match atomic {
            Some(atomic) => out.adopting(atomic),
            None => out,
        },
        funnel: FunnelPartial::default(),
        slot,
        pending,
    }
}

fn commit_pending(slot: &Arc<Mutex<Option<PendingOrderedOutput>>>) -> Result<(), FilterError> {
    let pending = slot
        .lock()
        .expect("invariant: pending-output slot not poisoned")
        .take()
        .ok_or_else(|| {
            FilterError::Io(std::io::Error::other(
                "filter sink finished without a pending output",
            ))
        })?;
    pending.commit().map_err(io_err)
}

/// The per-run inputs every pass1 stream shares (the strategy supplies the
/// job and the sink).
struct Pass1Context<'a> {
    budget: &'a ThreadBudget,
    abort: &'a reed_engine::abort::AbortSignal,
    seek_regions: &'a [reed_io::chunk::region::Region],
}

/// Runs one pass1 stream and folds its timing and engine metrics into the
/// report — the tail the sketch and streaming strategies used to spell out
/// twice (header write excluded: the caller owns the sink).
fn drive_pass1<J>(
    opened: crate::input::OpenedInput,
    job: crate::bcf_input::InputJob<J>,
    sink: OutputSink,
    ctx: Pass1Context<'_>,
    timing_phases: &mut Vec<(&'static str, f64)>,
    timing_engine: &mut reed_engine::metrics::StageMetrics,
) -> Result<u64, FilterError>
where
    J: reed_engine::pipeline::ChunkJob<Partial = FilterPartial> + Sync + 'static,
{
    let started = Instant::now();
    let (mut source, _facts, _meta) = opened.into_parts();
    let report = run(source.as_mut(), &job, sink, ctx.budget, ctx.abort).map_err(ferr)?;
    timing_phases.push(("pass1", started.elapsed().as_secs_f64()));
    timing_engine.merge(&report.metrics);
    job.finish(report.n_chunks, ctx.seek_regions.is_empty())
        .map_err(ferr)?;
    Ok(report.n_chunks)
}

/// Runs the filter.
///
/// # Errors
///
/// Spec compilation, transport, job and sink failures.
pub fn run_filter(
    input: Option<&Path>,
    spec: &FilterSpec,
    opts: &FilterOptions,
    ctx: &RunContext<'_>,
) -> Result<FilterReport, crate::error::Error> {
    let t0 = Instant::now();
    // `--timing` phases (03 O10): open, pass0, pass1 + the engine metrics.
    // The engine metrics come from whichever strategy's `run` call fired, so
    // they are assigned (not initialized) before the report below reads them.
    let mut timing_phases: Vec<(&'static str, f64)> = Vec::new();
    // The engine metrics of every `run` this driver makes (pass0 + pass1)
    // are summed; `chunks` stays the final pass's count (doc_v3 O10).
    let timing_engine = reed_engine::metrics::StageMetrics::default();
    // Indexed regions come from the spec (`-r/-R`) or, for library callers,
    // from `FilterOptions.regions`. The spec is the CLI spelling and is
    // resolved here against the header's contig vocabulary, so both the
    // predicate and the seek list come from one parse (doc_v24 V24-04). The
    // pending probe hands its single open to the source below, so a `-r` run
    // opens the input once (doc_v30 R05/R06).
    if !spec.targets.indexed.is_empty() && !opts.regions.is_empty() {
        return Err(crate::error::Error::usage(
            "indexed regions were given both in the spec and in FilterOptions.regions: give one source",
        ));
    }
    if input.is_none() && (!opts.regions.is_empty() || !spec.targets.indexed.is_empty()) {
        return Err(crate::error::Error::usage(
            "regions need a seekable file, not stdin",
        ));
    }
    let mut pending: Option<crate::input::PendingInput> = None;
    let seek_regions: Vec<reed_io::chunk::region::Region> = if spec.targets.indexed.is_empty() {
        opts.regions.clone()
    } else {
        let path = input.expect("invariant: stdin was rejected above");
        // Read the header through the same handle the source will use; the
        // region grammar needs the contig vocabulary (`HLA-A*01:01` is a
        // name, not `contig:pos`).
        let probe = crate::input::PendingInput::open(path).map_err(io_err)?;
        let contigs = probe.facts().contig_names.clone();
        let regions =
            reed_filter::spec::region::parse_regions_strict(&spec.targets.indexed, &contigs)?
                .into_iter()
                .map(|(contig, start1, end1)| reed_io::chunk::region::Region {
                    contig,
                    start1,
                    end1,
                })
                .collect();
        pending = Some(probe);
        regions
    };
    // ---- input: stdin streams straight into the single-pass pipeline;
    // shapes that read the bytes twice ask the input for a replay capability
    // (a file, or stdin spilled once) instead of remembering a path
    // (doc_v30 R05). The first open doubles as pass0's source when nothing
    // consumes it before pass1. ----
    let needs_multi_pass = spec.mind.is_some() || spec.ld_prune.is_some();
    let first: Option<crate::input::OpenedInput>;
    let capability: crate::input::InputCapability;
    if let Some(probe) = pending.take() {
        let mut opened = probe.into_opened(&seek_regions).map_err(io_err)?;
        capability = opened.take_capability();
        first = Some(opened);
    } else {
        match input {
            Some(p) => {
                let mut opened =
                    crate::input::open_regions(Some(p), &seek_regions).map_err(io_err)?;
                capability = opened.take_capability();
                first = Some(opened);
            }
            None if needs_multi_pass => {
                capability = crate::input::InputCapability::Replayable(
                    crate::input::ReplayableInput::from_stdin(opts.tmp_dir.as_deref())
                        .map_err(io_err)?,
                );
                first = Some(capability.replay(&seek_regions).map_err(io_err)?);
            }
            None => {
                let mut opened = crate::input::open(None).map_err(io_err)?;
                capability = opened.take_capability();
                first = Some(opened);
            }
        }
    }
    timing_phases.push(("open", t0.elapsed().as_secs_f64()));
    run_filter_from_first(
        first,
        capability,
        seek_regions,
        spec,
        opts,
        ctx,
        t0,
        timing_phases,
        timing_engine,
    )
}

/// Runs the filter over an already-opened input (the opener owns the input
/// capability and any region seek).
///
/// The input must already be restricted to the intended regions: this entry
/// point cannot apply `spec.targets.indexed` or `FilterOptions.regions`.
///
/// # Errors
///
/// A usage error when the request still carries regions, and the same
/// spec/transport/job/sink failures as [`run_filter`].
pub fn run_filter_opened(
    mut opened: crate::input::OpenedInput,
    spec: &FilterSpec,
    opts: &FilterOptions,
    ctx: &RunContext<'_>,
) -> Result<FilterReport, crate::error::Error> {
    if !opts.regions.is_empty() || !spec.targets.indexed.is_empty() {
        return Err(crate::error::Error::usage(
            "run_filter_opened cannot apply -r/-R: open the input with the regions and pass it",
        ));
    }
    let capability = opened.take_capability();
    run_filter_from_first(
        Some(opened),
        capability,
        Vec::new(),
        spec,
        opts,
        ctx,
        Instant::now(),
        Vec::new(),
        reed_engine::metrics::StageMetrics::default(),
    )
}

/// The common body of [`run_filter`] and [`run_filter_opened`]: the input is
/// already opened and its capability is known.
// Internal use point (v0.7 F-04): reads and writes the deprecated plan /
// option strategy hook; the CLI uses the name-based setter instead.
#[allow(clippy::too_many_arguments, deprecated)]
fn run_filter_from_first(
    mut first: Option<crate::input::OpenedInput>,
    capability: crate::input::InputCapability,
    seek_regions: Vec<reed_io::chunk::region::Region>,
    spec: &FilterSpec,
    opts: &FilterOptions,
    ctx: &RunContext<'_>,
    t0: Instant,
    mut timing_phases: Vec<(&'static str, f64)>,
    mut timing_engine: reed_engine::metrics::StageMetrics,
) -> Result<FilterReport, crate::error::Error> {
    let timing_chunks: u64;
    let facts = first
        .as_ref()
        .expect("invariant: the input was just opened")
        .facts()
        .clone();
    let is_bcf = first
        .as_ref()
        .is_some_and(crate::input::OpenedInput::is_bcf);
    let input_bcf = first.as_ref().and_then(|opened| opened.bcf_dict().cloned());
    let header = facts.header.clone();
    let n_samples_in = header.sample_names().len();
    let tags = reed_io::header::tag_table(&header);
    let mut plan = reed_filter::plan::compile(spec, &tags, &opts.command_line, true)?;
    // doc_v4 O-4: the native BCF path needs the plan's mask to be a set of
    // single-valued FORMAT columns (no `--set-gts .` expressions), so the
    // typed decode and the text scan cannot disagree. A depth column
    // (`fallback = Some("AD")`) is multi-valued in the fallback direction;
    // the native decoder supports that (doc_v22 D22-1).
    let native_bcf = is_bcf
        && plan.mask.iter().all(|m| m.expr.is_none())
        && plan.fmt_expr_fields.is_empty()
        && plan.int_fields.iter().all(|field| {
            field.fallback.is_some()
                || tags
                    .format(&String::from_utf8_lossy(&field.name))
                    .is_some_and(|def| def.number == reed_core::tag_table::TagNumber::Count(1))
        })
        && plan.float_fields.iter().all(|field| {
            tags.format(&String::from_utf8_lossy(field))
                .is_some_and(|def| def.number == reed_core::tag_table::TagNumber::Count(1))
        });
    // The run's one budget (doc_v30 R09): the strategy choice, pass0, the
    // prune pool and the pipeline all read `ctx.budget`; nothing re-derives
    // a memory ceiling from the host.
    let budget = ctx.budget;
    let chosen = match opts.strategy {
        Some(forced) => forced,
        None => {
            let chosen = match &spec.mind {
                Some(_) => {
                    // `needs_multi_pass` spilled stdin or the input is a
                    // file, so the estimate always has a replay capability.
                    let replay = capability
                        .replayable()
                        .expect("invariant: --mind has a replay capability");
                    // §11.4: the matrix path when the upper-bounded matrix fits
                    // the memory budget (records extrapolated from the first
                    // chunk's records/byte density).
                    let estimated = estimate_records(replay)?;
                    let chosen = reed_filter::plan::strategy::choose_for_mind(
                        estimated,
                        n_samples_in,
                        plan.mask.len(),
                        budget.mem.bytes,
                    );
                    // The mid stage has no record bytes, so a tail rule that
                    // reads them cannot run there (doc_v12 D12-1). Two-pass
                    // re-parses the survivors, so it evaluates them correctly.
                    if chosen == ExecStrategy::SketchThenEmit && plan.tail_reads_record() {
                        ExecStrategy::TwoPassReparse
                    } else {
                        chosen
                    }
                }
                None => plan.strategy,
            };
            // The sketch path's record-count estimate is line-based; a BCF
            // input needs a second pass to count framed records
            // (doc_v3 02-bcf.md B1).
            if is_bcf && chosen == ExecStrategy::SketchThenEmit {
                ExecStrategy::TwoPassReparse
            } else {
                chosen
            }
        }
    };
    // The matrix shape (pass0 matrices → mid stage → emit pass1) also
    // covers `--mind` + `--indep-pairwise`: the pruner needs the planes and
    // the survivors need the post-`--mind` keep, so no two-pass variant of
    // that combination exists. It cannot serve a tail rule that reads the
    // record, though — the mid stage has no record bytes and there is no
    // other shape for that combination, so it is refused rather than
    // evaluated blind (doc_v12 D12-1).
    let mind_ld_prune = spec.mind.is_some() && spec.ld_prune.is_some();
    // Every shape except a single streaming pass reads the input again
    // (pass0 + pass1, or the sketch's two streams). A one-shot input cannot
    // serve that: say so instead of silently running one pass (doc_v30 R05).
    if (chosen != ExecStrategy::SinglePass || mind_ld_prune) && !capability.can_replay() {
        return Err(crate::error::Error::usage(
            "this filter shape reads the input more than once, but stdin is \
             read once; write the stream to a file and pass that path",
        ));
    }
    let strategy = chosen;
    if mind_ld_prune && plan.tail_reads_record() {
        return Err(crate::error::Error::usage(
            "--mind with --indep-pairwise cannot be combined with a tail -i/-e \
             expression that reads the record: the LD pass runs on the sketch, \
             which has no record bytes. Drop the expression or the \
             --indep-pairwise rule.",
        ));
    }
    // An explicitly forced sketch (the test-only `--strategy` hook) has the
    // same problem: error instead of computing wrong (doc_v12 D12-1).
    if strategy == ExecStrategy::SketchThenEmit && plan.tail_reads_record() {
        return Err(crate::error::Error::usage(
            "--strategy sketch_then_emit cannot evaluate a tail -i/-e expression \
             that reads the record: the sketch has no record bytes.",
        ));
    }
    let sketch_shape = strategy == ExecStrategy::SketchThenEmit || mind_ld_prune;
    let strategy = if sketch_shape {
        ExecStrategy::SketchThenEmit
    } else {
        strategy
    };
    plan.strategy = strategy;

    // ---- static subset (`-s/-S/--keep/--remove`): resolved first, the
    // prune pass0's inline tail rules take its size as their denominator ----
    let mut keep_vec: Vec<bool> = match &spec.sample_select {
        None => vec![true; n_samples_in],
        Some(select) => {
            let mut keep = match &select.keep {
                None => vec![true; n_samples_in],
                Some(SampleList::Names(names)) => {
                    keep_list_from_names(names, &header, opts.force_samples)?
                }
                Some(SampleList::File(path)) => {
                    keep_list_from_file(Path::new(path), &header, opts.force_samples)?
                }
            };
            if let Some(remove) = &select.remove {
                let drop = match remove {
                    SampleList::Names(names) => {
                        keep_list_from_names(names, &header, opts.force_samples)?
                    }
                    SampleList::File(path) => {
                        keep_list_from_file(Path::new(path), &header, opts.force_samples)?
                    }
                };
                for (keep, drop) in keep.iter_mut().zip(&drop) {
                    *keep &= !*drop;
                }
            }
            keep
        }
    };
    let n_static_out = keep_vec.iter().filter(|&&k| k).count();

    // ---- pass0: the unified matrix job. `--mind` counts from the miss
    // planes, the prune pass0 fills the per-contig matrices, and the sketch
    // shape records the rule bitmaps the mid stage reads back. ----
    let pass0_start = Instant::now();
    let mind_requested = spec.mind.is_some();
    let indep_requested = spec.ld_prune.is_some();
    let static_keep: Arc<[bool]> = Arc::from(keep_vec.clone());
    let mut matrix: Option<MatrixOutput> = if mind_requested || indep_requested || sketch_shape {
        let opened = first
            .take()
            .expect("invariant: pass0 consumes the first open");
        let mode = plan_mode(mind_requested, sketch_shape, indep_requested);
        let config = spec.ld_prune.as_ref().map(prune_config);
        let pass = run_matrix_pass(
            opened,
            &plan,
            mode,
            mind_requested,
            (!mind_requested).then_some(n_static_out as u64),
            static_keep,
            config,
            ctx,
            opts,
            native_bcf,
        )?;
        timing_engine.merge(&pass.metrics);
        Some(pass)
    } else {
        None
    };
    if matrix.is_some() {
        timing_phases.push(("pass0", pass0_start.elapsed().as_secs_f64()));
    }

    // ---- sample-level missing-rate rule (`--mind`, doc_v4 02 回退版 §3.2:
    // counted after masking, over the records the head rules keep; the
    // numerator is missing alleles, the denominator 2·records) ----
    let mut sample_rule = None;
    if let Some(rate) = spec.mind {
        let matrix = matrix
            .as_ref()
            .expect("invariant: --mind always runs the matrix pass0");
        let n_dropped = mind_keep(&rate, &matrix.called, matrix.n_head, &mut keep_vec);
        let mut sample_rule_report = reed_filter::funnel::SampleRuleReport::default();
        sample_rule_report.rule = reed_filter::funnel::SAMPLE_MIND.to_string();
        sample_rule_report.threshold = rate.render();
        sample_rule_report.n_dropped = n_dropped;
        sample_rule = Some(sample_rule_report);
    }
    let (keep, keep_mask) = build_keep(keep_vec, &header)?;
    let n_samples_out = keep.iter().filter(|&&k| k).count();
    // doc_v21 M7: a subset that keeps no sample is legal (bcftools writes
    // 8-column records), but it is almost always a mistake — say so once.
    if n_samples_out == 0 && n_samples_in > 0 {
        tracing::warn!("subsetting has removed all samples");
    }
    let subset = n_samples_out < n_samples_in;
    // bcftools `view` updates INFO/AC,INFO/AN when samples are dropped; only
    // masking leaves them stale, like `bcftools filter -S .`
    // (02-cli.md §3.5). `-I/--no-update` suppresses the update.
    // The tail stage's INFO preference holds only while AC/AN describe the
    // cohort being decided on (doc_v12 D12-6): once the sample set changed,
    // bcftools recomputes from the subset GT (`vcfview.c:341-350`) and the
    // `-q/-Q` decision must follow. The spec-level causes (sample subset,
    // `--mind`, mask rules, `--set-gts .`) already clear `info_trusted` in
    // `compile` (doc_v15 D15-2); only a runtime sample-count change is left.
    if subset {
        plan.info_trusted = false;
    }
    if subset && !plan.no_update {
        plan.recompute.enable("AC");
        plan.recompute.enable("AN");
        for tag in ["AC", "AN"] {
            // An explicit `-x` listing the tag is the user's request: the
            // removal stays unconditional (doc_v12 D12-2). Under the default
            // list the same entries are automatic — the update only lists
            // them to replace the old value, and a GT-less record has no
            // replacement, so it keeps them.
            let explicit = spec.recompute.drop_stale_explicit
                && plan.stale_tags.iter().any(|t| t == tag.as_bytes());
            if !plan.stale_tags.iter().any(|t| t == tag.as_bytes()) {
                plan.stale_tags.push(tag.as_bytes().to_vec());
            }
            if !explicit {
                plan.auto_stale_tags.push(tag.as_bytes().to_vec());
            }
        }
    }
    // The recomputed AC/MAF/HWE values come from the collapsed per-record
    // counts, which are biallelic-valid only (doc_v3 R7 defers the per-ALT
    // counting). Fail here rather than write a single value where the header
    // declares Number=A (§11.6, review item A7).
    if (plan.recompute.wants("AC") || plan.recompute.wants("MAF") || plan.recompute.wants("HWE"))
        && spec.multiallelics_allowed()
    {
        return Err(crate::error::Error::usage(
            "multiallelic input with an INFO/AC, INFO/MAF or INFO/HWE update is not \
             implemented yet (doc_v3 R7): drop multiallelic records \
             (`-M 2`/`max_alt_alleles = 1`) or suppress the update (`-I`/`--no-update`)",
        ));
    }

    let mut ld_prune_report: Option<(u64, u64)> = None;

    // ---- mid stage (§11.4): keep ∧ planes → per-chunk emit decisions.
    // The tail rules run here (the keep set was dynamic until `--mind`
    // resolved); the funnel folds the mid counters into the pass0's. ----
    let mid_start = Instant::now();
    let mut sketch_out: Option<(
        FunnelPartial,
        std::collections::HashMap<u64, Arc<mid_stage::ChunkDecision>>,
    )> = None;
    let mut staged: Option<(Vec<SiteMatrix>, Vec<usize>)> = None;
    let mut survivor_chunks: Option<Vec<pass0::matrix::ChunkSites>> = None;
    if let Some(m) = matrix.as_mut().filter(|m| !m.chunks.is_empty()) {
        let chunks = std::mem::take(&mut m.chunks);
        let matrices = std::mem::take(&mut m.matrices);
        let bases = std::mem::take(&mut m.contig_base);
        let mut funnel = std::mem::take(&mut m.funnel);
        let map = mid_stage(
            &chunks,
            &matrices,
            &bases,
            &keep,
            &plan,
            n_samples_out,
            &mut funnel,
            budget,
        );
        timing_phases.push(("mid", mid_start.elapsed().as_secs_f64()));
        sketch_out = Some((funnel, map));
        staged = Some((matrices, bases));
        survivor_chunks = Some(chunks);
    }

    // ---- LD pruning (docs/rounds/v5/05-algorithms.md §3.4.1): the site
    // rule that runs after every other site rule. Without `--mind` the
    // pass0 evaluated the tail inline and pruned per contig during the
    // stream; with it the pruner sees the mid stage's survivors. ----
    let site_keep = if indep_requested {
        let m = matrix
            .as_ref()
            .expect("invariant: --indep-pairwise always runs the matrix pass0");
        let result = if let Some((matrices, bases)) = staged.take() {
            let decisions = &sketch_out
                .as_ref()
                .map(|(_, d)| d)
                .expect("invariant: staged matrices imply the mid stage ran");
            let chunks = survivor_chunks
                .as_deref()
                .expect("invariant: staged matrices imply chunk bookkeeping");
            let words = survivor_words(chunks, m.total_sites, decisions);
            pass0::prune::prune_matrices(
                matrices,
                Some(&words),
                &bases,
                &prune_config(
                    spec.ld_prune
                        .as_ref()
                        .expect("invariant: guarded by indep_requested"),
                ),
                n_samples_in,
                &pass0::keep_words_of(&keep),
                budget,
            )
        } else {
            m.prune.clone().expect("invariant: the streaming prune ran")
        };
        timing_phases.push(("pass0_prune", result.prune_secs));
        ld_prune_report = Some((result.n_seen, result.n_pruned));
        // The mid stage counted every tail survivor as output; the pruner
        // removed `n_pruned` of exactly those sites.
        if let Some((funnel, _)) = &mut sketch_out {
            funnel.n_output = funnel.n_output.saturating_sub(result.n_pruned);
            funnel.n_ld_pruned = result.n_pruned;
        }
        Some(Arc::new(result.keep))
    } else {
        None
    };

    // ---- output header: prune samples, add recompute defs, provenance ----
    let out_header = if subset {
        facts.header.with_samples_pruned(&keep)
    } else {
        header.clone()
    };
    let mut out_header = out_header
        .with_info_definitions(&recompute_definitions(&plan.recompute))
        .with_pass_filter();
    for (key, value) in plan
        .provenance
        .header_lines()
        .into_iter()
        .filter(|(k, value)| {
            if opts.no_version && k.starts_with("reed_") {
                return false;
            }
            // A VCF meta-information value may not be empty (noodles rejects
            // it), so an empty rendering is omitted rather than written as
            // `##key=`. `reed_filterCommand` is empty when the spec renders to
            // no flags at all (a default spec, doc_v12 D12-12).
            !value.is_empty() && (!opts.no_command || k != "reed_command")
        })
    {
        out_header = out_header
            .with_meta_line(&key, &value)
            .map_err(|e| FilterError::Spec(e.to_string()))?;
    }
    // `-Ob/-Ou` selects BCF; extension inference stays for the text path.
    let bcf_level = match opts.output_bcf {
        Some(level) => Some(level),
        None => match &opts.output {
            Some(p)
                if p.extension().and_then(|e| e.to_str()) == Some("bcf")
                    && opts.output_compressed.is_none() =>
            {
                Some(6)
            }
            _ => None,
        },
    };
    // The sketch path (`--mind`, and `--mind --indep-pairwise`) edits VCF text
    // lines and has no BCF encoder; the header below is already written as a
    // BCF magic, so the file would be a BCF magic followed by text (doc_v7 D7-1).
    if bcf_level.is_some() && sketch_out.is_some() {
        return Err(crate::error::Error::usage(
            "BCF output requires the streaming path: drop --mind/--indep-pairwise, \
             or write text with -Oz/-Ov",
        ));
    }
    let header_bytes = match bcf_level {
        Some(_) => {
            // The BCF file header lives in reed-io (magic + l_text +
            // NUL-terminated text, 02-bcf.md §3.2); the records then ride
            // BGZF blocks like any other payload.
            out_header.to_bcf_file_header().map_err(io_err)?
        }
        None => out_header.to_text(),
    };

    // ---- output target ----
    if bcf_level.is_some() && opts.write_index == WriteIndex::Tbi {
        // Tabix has no BCF flavour; htslib refuses the combination too.
        return Err(crate::error::Error::usage(
            "BCF output supports only a CSI index (-W, not -W=tbi)",
        ));
    }
    let gz_out = match bcf_level {
        Some(_) => true,
        None => match opts.output_compressed {
            Some(compressed) => compressed,
            None => match &opts.output {
                None => false,
                Some(p) => matches!(
                    p.extension().and_then(|e| e.to_str()),
                    Some("gz") | Some("bgz")
                ),
            },
        },
    };
    // doc_v26 V26-08: a file output goes through the atomic owner below (a
    // sibling temporary renamed on finish). `None` is stdout, which has no
    // file to publish.
    let mut target = Some(match &opts.output {
        None => OutputTarget::Stdout(Box::new(std::io::BufWriter::with_capacity(
            1 << 20,
            std::io::stdout(),
        ))),
        Some(p) => {
            let (atomic, file) =
                reed_io::write::atomic::AtomicFile::create(p).map_err(FilterError::from)?;
            OutputTarget::File(
                Box::new(std::io::BufWriter::with_capacity(1 << 20, file)),
                atomic,
            )
        }
    });
    let compressed = gz_out;

    // ---- pass1 ----
    let head_ids: Vec<String> = plan.head.iter().map(HeadRule::id).collect();
    let tail_ids: Vec<String> = plan.tail.iter().map(|t| t.id().to_string()).collect();
    let mask_ids: Vec<String> = plan
        .mask
        .iter()
        .map(|m| {
            let field = String::from_utf8_lossy(&m.field);
            format!("genotype.mask.{field}")
        })
        .collect();
    // The id space every record key and the index entry live in. It is the
    // *written* header's contig space: for text output that is header line
    // order (the text carries no `IDX`), but a BCF record's tid is the
    // dictionary index, which the native encoder assigns honouring an
    // explicit `IDX=`. Building the table in line order while the records
    // carry dictionary tids made every index chunk point at the wrong
    // reference sequence — bcftools returned no records for either contig
    // (doc_v28 V28-28).
    let contig_names: Arc<[Vec<u8>]> = if bcf_level.is_some() {
        Arc::from(
            out_header
                .contig_names_in_dict_order()
                .into_iter()
                .map(String::into_bytes)
                .collect::<Vec<_>>()
                .into_boxed_slice(),
        )
    } else {
        Arc::from(
            out_header
                .contig_names()
                .iter()
                .map(|name| name.as_bytes().to_vec())
                .collect::<Vec<_>>()
                .into_boxed_slice(),
        )
    };
    let indexer = if gz_out && opts.write_index.is_some() {
        Some(Indexer::new(opts.write_index, &contig_names).map_err(io_err)?)
    } else {
        None
    };
    let index_path = opts
        .output
        .as_ref()
        .filter(|_| gz_out && opts.write_index.is_some())
        .map(|p| opts.write_index.path_for(p));

    // The data file/index are prepared by the sink but published only after
    // `job.finish` proves the input is complete (doc_v28 V28-06).
    let pending_output: Arc<Mutex<Option<PendingOrderedOutput>>> = Arc::new(Mutex::new(None));

    // The report funnel: the FilterJob paths collect it in the sink slot;
    // the sketch path assembled it during the mid stage.
    let funnel = if let Some((sketch_funnel, decisions)) = sketch_out {
        let job = EmitJob {
            plan: Arc::new(plan),
            decisions: Arc::new(decisions),
            keep_mask,
            n_samples_in,
            compressed,
            contig_names: Arc::clone(&contig_names),
            level: opts.compress_level,
            site_keep: site_keep.clone(),
        };
        let slot: Arc<Mutex<Option<FunnelPartial>>> = Arc::new(Mutex::new(None));
        let mut sink = output_sink(
            target.take().expect("invariant: one sink is built"),
            compressed,
            opts.compress_level,
            indexer,
            index_path,
            Arc::clone(&contig_names),
            Arc::clone(&slot),
            Arc::clone(&pending_output),
        );
        // Header first (as BGZF block(s) on the compressed path).
        sink.out.write_header(&header_bytes).map_err(io_err)?;
        let opened = open_pass1(&mut first, &capability, &seek_regions)?;
        let abort = ctx.abort;
        let job = crate::bcf_input::InputJob::new(job, &opened, abort, budget);
        timing_chunks = drive_pass1(
            opened,
            job,
            sink,
            Pass1Context {
                budget,
                abort,
                seek_regions: &seek_regions,
            },
            &mut timing_phases,
            &mut timing_engine,
        )?;
        commit_pending(&pending_output)?;
        sketch_funnel
    } else {
        let bcf = bcf_level.map(|_| Arc::new(out_header.clone()));
        // The native path's FORMAT columns (copied before the plan is
        // shared): each integer column carries its explicit fallback.
        let int_specs: Vec<_> = plan
            .int_fields
            .iter()
            .map(reed_io::vcf::format_layout::IntSpec::from)
            .collect();
        let float_keys = plan.float_fields.clone();
        // One GT decode table per run, shared by every worker (A6-10).
        let gt_table = native_bcf.then(|| Arc::new(reed_io::bcf::GtTable::new(plan.policies)));
        let job = FilterJob {
            site_keep: site_keep.clone(),
            plan: Arc::new(plan),
            keep,
            keep_mask,
            n_samples_in,
            n_samples_out,
            compressed,
            contig_names: Arc::clone(&contig_names),
            level: bcf_level.unwrap_or(opts.compress_level),
            bcf,
            bcf_input: if native_bcf { input_bcf.clone() } else { None },
            gt_table,
            int_specs: Arc::from(int_specs.into_boxed_slice()),
            float_keys: Arc::from(float_keys.into_boxed_slice()),
        };
        let slot: Arc<Mutex<Option<FunnelPartial>>> = Arc::new(Mutex::new(None));
        let mut sink = output_sink(
            target.take().expect("invariant: one sink is built"),
            compressed,
            bcf_level.unwrap_or(opts.compress_level),
            indexer,
            index_path,
            Arc::clone(&contig_names),
            Arc::clone(&slot),
            Arc::clone(&pending_output),
        );
        sink.out.write_header(&header_bytes).map_err(io_err)?;
        let opened = open_pass1(&mut first, &capability, &seek_regions)?;
        let abort = ctx.abort;
        // doc_v4 O-4: BCF input with a native-eligible plan decodes the
        // records directly; everything else renders text as before.
        let job = if native_bcf {
            crate::bcf_input::InputJob::with_bcf_records(
                job,
                &opened,
                abort,
                budget,
                FilterJob::run_bcf_records,
            )
        } else {
            crate::bcf_input::InputJob::new(job, &opened, abort, budget)
        };
        timing_chunks = drive_pass1(
            opened,
            job,
            sink,
            Pass1Context {
                budget,
                abort,
                seek_regions: &seek_regions,
            },
            &mut timing_phases,
            &mut timing_engine,
        )?;
        commit_pending(&pending_output)?;
        slot.lock()
            .expect("invariant: funnel slot not poisoned")
            .take()
            .expect("invariant: sink finish stored the funnel")
    };

    // ---- report (§11.5) ----
    let funnel_stages = report::funnel_stages(&head_ids, &tail_ids, &funnel);
    let masked_by_rule = report::masked_by_rule(&mask_ids, &funnel);
    let mut timing = reed_filter::funnel::TimingReport::default();
    timing.threads = budget.threads.max(1);
    timing.phases = timing_phases
        .iter()
        .map(|(name, secs)| ((*name).to_string(), *secs))
        .collect();
    timing.total_secs = t0.elapsed().as_secs_f64();
    timing.chunks = timing_chunks;
    timing.chunks_read = timing_engine.n_chunks_read;
    timing.worker_busy_secs = timing_engine.worker_busy.as_secs_f64();
    timing.reader_secs = timing_engine.reader_time.as_secs_f64();
    timing.reduce_secs = timing_engine.reduce_time.as_secs_f64();
    timing.reader_wait_secs = timing_engine.reader_wait.as_secs_f64();
    timing.reducer_wait_secs = timing_engine.reducer_wait.as_secs_f64();
    timing.inflate_secs = timing_engine.inflate_time.as_secs_f64();
    timing.job_secs = timing_engine.job_time.as_secs_f64();
    timing.deflate_secs = timing_engine.deflate_time.as_secs_f64();
    timing.chain_wait_secs = timing_engine.chain_wait.as_secs_f64();
    timing.in_flight_peak_bytes = Some(timing_engine.in_flight_peak_bytes);
    let mut report = FilterReport::default();
    report.n_input_records = funnel.n_input;
    report.n_output_records = funnel.n_output;
    report.n_samples_in = n_samples_in as u32;
    report.n_samples_out = n_samples_out as u32;
    report.sample_rule = sample_rule;
    report.ld_prune = ld_prune_report;
    report.funnel = funnel_stages;
    report.n_masked_gt = funnel.masked_gt;
    report.masked_by_rule = masked_by_rule;
    report.policy_counters = funnel.policy;
    report.strategy = strategy.id().to_string();
    report.elapsed_secs = t0.elapsed().as_secs_f64();
    report.timing = timing;
    if let Some(path) = &opts.timing {
        reed_io::write::atomic::write_atomic(path, report.timing_text())
            .map_err(FilterError::from)?;
    }
    if let Some(path) = &opts.report_json {
        let json = serde_json::to_string_pretty(&report).map_err(|e| FilterError::Json {
            context: "report serialization",
            source: e,
        })?;
        reed_io::write::atomic::write_atomic(path, json).map_err(FilterError::from)?;
    }
    Ok(report)
}

/// Builds the keep mask plus the editor's `SampleMask`, and completes the
/// ascertainment cohort dimension (§11.7).
fn build_keep(
    keep: Vec<bool>,
    header: &reed_io::header::VcfHeader,
) -> Result<(Arc<[bool]>, Option<SampleMask>), FilterError> {
    let n = header.n_samples();
    // The keep mask's one length check (doc_v25 V25-07b): the filter used
    // to accept a short mask here and only the mid-stage width assert saw
    // it.
    let keep = reed_core::sample::KeepMask::try_new(n, keep).map_err(FilterError::Core)?;
    let ids: Vec<u32> = keep
        .iter()
        .enumerate()
        .filter(|(_, k)| **k)
        .map(|(i, _)| u32::try_from(i).expect("invariant: sample count < u32::MAX"))
        .collect();
    let mask = if ids.len() == n {
        None
    } else {
        Some(
            SampleMask::from_ids(n, ids.iter().copied().map(reed_core::SampleId))
                .map_err(FilterError::Core)?,
        )
    };
    Ok((Arc::from(keep.as_slice()), mask))
}

/// Reads a keep/remove list (one sample per line, `#` comments). Unknown
/// samples are an error unless `force` (bcftools `--force-samples`).
fn keep_list_from_file(
    path: &Path,
    header: &reed_io::header::VcfHeader,
    force: bool,
) -> Result<Vec<bool>, FilterError> {
    let text = std::fs::read_to_string(path).map_err(FilterError::from)?;
    let names: Vec<String> = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(str::to_string)
        .collect();
    keep_list_from_names(&names, header, force)
}

/// Builds the keep mask from an inline sample list.
fn keep_list_from_names(
    names: &[String],
    header: &reed_io::header::VcfHeader,
    force: bool,
) -> Result<Vec<bool>, FilterError> {
    // One snapshot of the names avoids re-materialising the list twice.
    let sample_names = header.sample_names();
    let index: HashMap<&str, usize> = sample_names
        .iter()
        .enumerate()
        .map(|(i, name)| (name.as_str(), i))
        .collect();
    let mut keep = vec![false; sample_names.len()];
    for name in names {
        match index.get(name.as_str()) {
            Some(&i) => keep[i] = true,
            None if force => tracing::warn!("sample {name:?} is not in the header"),
            None => {
                return Err(FilterError::Spec(format!(
                    "sample {name:?} is not in the header"
                )));
            }
        }
    }
    Ok(keep)
}

/// The INFO definitions a recompute needs, as format-layer data (doc_v26
/// V26-10: the header mutation itself lives in `reed-io`). The type,
/// Number and description come from the tag registry (doc_v30 R13).
fn recompute_definitions(
    recompute: &reed_filter::plan::RecomputeFlags,
) -> Vec<reed_io::header::InfoDefinition> {
    use reed_core::count::{InfoTagNumber, InfoTagType};
    use reed_io::header::{InfoDefinition, InfoNumber, InfoType};
    recompute
        .tags
        .iter()
        .map(|tag| InfoDefinition {
            id: tag.name,
            number: match tag.number {
                InfoTagNumber::A => InfoNumber::A,
                InfoTagNumber::One => InfoNumber::Fixed(1),
            },
            ty: match tag.ty {
                InfoTagType::Integer => InfoType::Integer,
                InfoTagType::Float => InfoType::Float,
            },
            description: tag.description,
        })
        .collect()
}

/// The ordered output sink: [`OrderedOutput`] plus the funnel counters the
/// filter reports (§6.6, §11.5).
struct OutputSink {
    out: OrderedOutput,
    funnel: FunnelPartial,
    slot: Arc<Mutex<Option<FunnelPartial>>>,
    pending: Arc<Mutex<Option<PendingOrderedOutput>>>,
}

impl OrderedSink<FilterPartial> for OutputSink {
    fn accept(&mut self, _id: ChunkId, partial: &mut FilterPartial) -> Result<(), EngineError> {
        self.funnel.merge(&partial.funnel);
        self.out.accept_chunk(&partial.output).map_err(job_err)
    }

    fn deflate_time(&self) -> std::time::Duration {
        self.out.deflate_time()
    }

    fn finish(self) -> Result<u64, EngineError> {
        let OutputSink {
            out,
            mut funnel,
            slot,
            pending,
        } = self;
        let prepared = out.finish_pending().map_err(job_err)?;
        *pending
            .lock()
            .expect("invariant: pending-output slot not poisoned") = Some(prepared);
        let n_output = funnel.n_output;
        *slot.lock().expect("invariant: funnel slot not poisoned") =
            Some(std::mem::take(&mut funnel));
        Ok(n_output)
    }
}
