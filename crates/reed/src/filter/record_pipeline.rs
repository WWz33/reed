//! The per-record pipeline (`docs/rounds/v2/03-architecture.md` §8): **the single
//! implementation of "head → decode → mask → count → tail"**.
//!
//! Both pass strategies call [`RecordPipeline::process`]; they differ only in
//! what their `body` does with a record (the single pass edits and writes it,
//! the sketch pass fills per-sample planes and rule bitmaps) and in the
//! [`PipelineOptions`] they declare. Nothing in this file knows about
//! strategies, blocks or output.

use reed_core::Bitset;
use reed_core::count::SiteCounts;
use reed_core::genotype::{GenotypePolicies, GtCode, PolicyCounters};
use reed_core::math::hwe::HweCache;
use reed_engine::error::EngineError;
use reed_filter::eval::head::{HeadScratch, eval_head_with_built_index};
use reed_filter::eval::tail::eval_tail;
use reed_filter::expr;
use reed_filter::funnel::FunnelPartial;
use reed_filter::plan::FilterPlan;
use reed_io::vcf::format_layout::IntSpec;
use reed_io::vcf::genotype_scan::{GenotypeScanner, INT_MISSING, ScanOutput};
use reed_io::vcf::info::InfoIndex;
use reed_io::vcf::line::{LineRef, RecordClass, classify_line_with_index};
use reed_io::vcf::site::{ContigTable, SiteView};

use super::job_err;

/// What each strategy asks of the shared stages. Every field is a strategy
/// difference; the stages themselves have no branches on the strategy.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PipelineOptions {
    /// Evaluate the mask for samples outside the keep list (the matrix
    /// pass0 records all samples, the single pass masks kept samples only).
    pub(crate) mask_all_samples: bool,
    /// Resolve CHROM to a header contig id; the index-writing path requires
    /// it (a record on an undeclared contig has no addressable tid).
    pub(crate) require_contig: bool,
    /// Evaluate the tail rules inline with this kept-sample count as the
    /// denominator; `None` defers them to the mid stage (sketch path).
    pub(crate) tail_n_samples: Option<u64>,
    /// Compute [`SiteCounts`] (and the mask attribution/masked-GT counters
    /// that come with it): the single pass needs them for the edit and the
    /// tail; the sketch pass counts from the sketches instead.
    pub(crate) counts: bool,
}

/// One processed record handed to the strategy body.
pub(crate) struct RecordView<'r, 'l> {
    /// The record's line.
    pub(crate) line: &'r LineRef<'l>,
    /// The record's site-level columns.
    pub(crate) site: &'r SiteView<'l>,
    /// The decoded genotypes and FORMAT columns.
    pub(crate) scan: &'r ScanOutput<'r>,
    /// Per-sample counts, present when `PipelineOptions::counts` is set.
    pub(crate) counts: Option<&'r SiteCounts>,
    /// Samples whose mask fired.
    pub(crate) masked: &'r Bitset,
    /// Firing mask rule per sample (`u16::MAX` = no rule fired).
    pub(crate) mask_rule: &'r [u16],
    /// 1-based record position.
    pub(crate) pos1: u64,
    /// Funnel counters: the body adds its own attribution here.
    pub(crate) funnel: &'r mut FunnelPartial,
}

/// Where one record ended up. The default is the head-failed outcome.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Processed {
    /// Whether the head rules passed.
    pub(crate) head_passed: bool,
    /// Whether the record reached the body (head passed and, when the tail
    /// runs inline, the tail passed).
    pub(crate) emitted: bool,
}

/// The filter's line policy (doc_v25 V25-03): blank and malformed lines
/// are both errors, and `classify_line` owns the judgement. Before the
/// split, a blank LF line inside a chunk body was skipped while the same
/// line at a seam (or with CRLF) failed as "fewer than 8 columns".
///
/// `index` receives the INFO ranges the classifier validated the column
/// with, so the head and tail do not walk the same text again (doc_v28
/// V28-13). It is only passed when the plan reads INFO at all, so a plan
/// without INFO rules keeps the allocation-free classifier.
fn record_line<'a>(
    line: &'a [u8],
    n_samples: usize,
    index: Option<&mut InfoIndex>,
) -> Result<LineRef<'a>, EngineError> {
    match classify_line_with_index(line, n_samples, index) {
        RecordClass::Record(lr) => Ok(lr),
        RecordClass::Blank => Err(EngineError::job("blank record line")),
        RecordClass::Malformed(why) => Err(EngineError::job(format!(
            "record line is malformed ({})",
            why.label()
        ))),
    }
}

/// Per-worker record pipeline: decoder, contig table, head scratch and the
/// reusable mask/count state.
pub(crate) struct RecordPipeline {
    scanner: GenotypeScanner,
    /// The header's sample count, for the line classifier (V25-03).
    n_samples: usize,
    contigs: ContigTable,
    counters: PolicyCounters,
    head: HeadScratch,
    masked: Bitset,
    /// The field rules (expressions evaluated separately), with their
    /// position in the plan's rule list for attribution.
    field_rules: Vec<reed_filter::plan::MaskRule>,
    field_rule_map: Vec<usize>,
    mask_rule: Vec<u16>,
    /// Reused per-sample `FORMAT` value table for `--set-gts .` expressions.
    fmt_storage: Vec<(Vec<u8>, Option<f64>)>,
    /// Memo for the exact HWE test behind the tail rules (A6-16).
    hwe: HweCache,
    counts: SiteCounts,
}

impl RecordPipeline {
    /// Creates the pipeline for `n_samples` sample columns and the plan's
    /// FORMAT columns.
    #[must_use]
    pub(crate) fn new(
        n_samples: usize,
        int_specs: &[IntSpec],
        float_keys: &[&[u8]],
        policies: GenotypePolicies,
        contig_names: &[Vec<u8>],
    ) -> Self {
        Self {
            scanner: GenotypeScanner::new_with_specs(n_samples, int_specs, float_keys, policies),
            n_samples,
            contigs: ContigTable::new(contig_names.iter().cloned()),
            counters: PolicyCounters::default(),
            head: HeadScratch::new(),
            masked: Bitset::new(n_samples),
            field_rules: Vec::new(),
            field_rule_map: Vec::new(),
            mask_rule: vec![u16::MAX; n_samples],
            fmt_storage: Vec::new(),
            hwe: HweCache::new(),
            counts: SiteCounts::default(),
        }
    }

    /// Adapts the pipeline to a plan (mask rule count, `--set-gts .`
    /// expression columns).
    pub(crate) fn resize_for(&mut self, plan: &FilterPlan) {
        self.field_rules = plan
            .mask
            .iter()
            .filter(|r| r.expr.is_none())
            .cloned()
            .collect();
        self.field_rule_map = plan
            .mask
            .iter()
            .enumerate()
            .filter(|(_, r)| r.expr.is_none())
            .map(|(i, _)| i)
            .collect();
        self.fmt_storage = plan
            .fmt_expr_fields
            .iter()
            .map(|f| (f.tag.clone(), None))
            .collect();
    }

    /// Runs head → decode → mask → count → tail for one record and calls
    /// `body` when the strategy gets the record.
    ///
    /// `keep` must be the FULL-LENGTH sample mask — one entry per sample
    /// column; a short mask is a programming error (doc_v20 S68).
    ///
    /// # Errors
    ///
    /// [`EngineError::Job`] for malformed records, policy rejections and
    /// output failures reported by `body`.
    pub(crate) fn process<F>(
        &mut self,
        line: &[u8],
        plan: &FilterPlan,
        keep: &[bool],
        opts: PipelineOptions,
        funnel: &mut FunnelPartial,
        body: F,
    ) -> Result<Processed, EngineError>
    where
        F: FnMut(&mut RecordView<'_, '_>) -> Result<(), EngineError>,
    {
        funnel.n_input += 1;
        // The classifier validates the INFO column; when any stage reads
        // INFO, it hands the ranges back so the head rules, the AC/AN reader
        // and the tail reuse that one walk (doc_v28 V28-13).
        let reads_info = plan.reads_info();
        let lr = if reads_info {
            record_line(line, self.n_samples, Some(&mut self.head.index))?
        } else {
            record_line(line, self.n_samples, None)?
        };
        // The classifier built the index for exactly this line (or none was
        // needed); a stale table from the previous record must never be
        // handed to the tail stage.
        self.head.index_current = reads_info;
        let site = if opts.require_contig {
            SiteView::parse_declared(&lr, &mut self.contigs)
        } else {
            SiteView::parse(&lr)
        }
        .map_err(job_err)?;
        let pos1 = site.pos1;

        // ---- head stage (§11.2: order is semantics) ----
        // `ΣAC > AN` aborts the run like bcftools' `[E::bcf_calc_ac]`
        // (doc_v25 V25-04): a job error, so it exits 1, not 2.
        let head_passed = eval_head_with_built_index(
            &lr,
            pos1,
            &plan.head,
            &mut funnel.head_hits,
            &mut self.head,
            &plan.tags,
        )
        .map_err(|e| EngineError::job(e.to_string()))?;
        if !head_passed {
            return Ok(Processed::default());
        }

        // ---- scan stage (the one decoder; policies counted once) ----
        // The scanner *adds* its triggers, so the per-record slot resets first.
        self.counters = PolicyCounters::default();
        let scan = self
            .scanner
            .scan(&lr, &site, &mut self.counters)
            .map_err(job_err)?;
        funnel.policy.merge(&self.counters);

        run_stages(
            &lr,
            &site,
            pos1,
            &scan,
            plan,
            keep,
            opts,
            funnel,
            head_passed,
            &self.field_rules,
            &self.field_rule_map,
            &mut self.masked,
            &mut self.mask_rule,
            &mut self.counts,
            &mut self.fmt_storage,
            &mut self.hwe,
            self.head.index_current.then_some(&self.head.index),
            plan.info_trusted,
            body,
        )
    }
}

/// The decoded inputs of a native (BCF) record (doc_v4 O-4): the pipeline
/// skips its own text scanner and consumes these instead.
pub(crate) struct NativeScan<'a> {
    /// One code per sample, in sample order.
    pub(crate) codes: &'a [GtCode],
    /// Integer FORMAT columns, aligned with the plan's integer fields.
    pub(crate) int_columns: &'a [Vec<u32>],
    /// Float FORMAT columns, aligned with the plan's float fields.
    pub(crate) float_columns: &'a [Vec<f32>],
    /// Policy triggers the native decode produced (report parity with the
    /// text path).
    pub(crate) counters: &'a PolicyCounters,
    /// The record's FORMAT carried a GT key (see [`ScanOutput::has_gt`]).
    pub(crate) has_gt: bool,
}

impl RecordPipeline {
    /// Like [`Self::process`], but the record's genotype and FORMAT values
    /// arrive decoded ([`NativeScan`]) instead of being scanned from text.
    /// The head rules and expressions still run on `line` — the BCF decoder
    /// renders only the site columns for them. `keep` obeys the same
    /// full-length contract as [`Self::process`] (doc_v20 S68).
    ///
    /// # Errors
    ///
    /// As [`Self::process`].
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn process_scanned<F>(
        &mut self,
        line: &[u8],
        plan: &FilterPlan,
        keep: &[bool],
        opts: PipelineOptions,
        funnel: &mut FunnelPartial,
        native: NativeScan<'_>,
        body: F,
    ) -> Result<Processed, EngineError>
    where
        F: FnMut(&mut RecordView<'_, '_>) -> Result<(), EngineError>,
    {
        funnel.n_input += 1;
        let reads_info = plan.reads_info();
        let lr = if reads_info {
            record_line(line, self.n_samples, Some(&mut self.head.index))?
        } else {
            record_line(line, self.n_samples, None)?
        };
        // The classifier built the index for exactly this line (or none was
        // needed); a stale table from the previous record must never be
        // handed to the tail stage.
        self.head.index_current = reads_info;
        let site = if opts.require_contig {
            SiteView::parse_declared(&lr, &mut self.contigs)
        } else {
            SiteView::parse(&lr)
        }
        .map_err(job_err)?;
        let pos1 = site.pos1;
        let head_passed = eval_head_with_built_index(
            &lr,
            pos1,
            &plan.head,
            &mut funnel.head_hits,
            &mut self.head,
            &plan.tags,
        )
        .map_err(|e| EngineError::job(e.to_string()))?;
        if !head_passed {
            return Ok(Processed::default());
        }
        funnel.policy.merge(native.counters);
        let scan = ScanOutput {
            codes: native.codes,
            int_columns: native.int_columns,
            float_columns: native.float_columns,
            alleles: None,
            has_gt: native.has_gt,
        };
        run_stages(
            &lr,
            &site,
            pos1,
            &scan,
            plan,
            keep,
            opts,
            funnel,
            head_passed,
            &self.field_rules,
            &self.field_rule_map,
            &mut self.masked,
            &mut self.mask_rule,
            &mut self.counts,
            &mut self.fmt_storage,
            &mut self.hwe,
            self.head.index_current.then_some(&self.head.index),
            plan.info_trusted,
            body,
        )
    }
}

/// The native BCF path's reusable decode buffers (doc_v4 O-4), shared by the
/// single-pass job and the pass0 jobs.
pub(crate) struct NativeScratch {
    /// The GT lookup table, built from the plan's policies so the decoded
    /// codes equal the text scanner's.
    pub(crate) table: std::sync::Arc<reed_io::bcf::GtTable>,
    /// The site-only text line the head rules and expressions read.
    pub(crate) site_line: Vec<u8>,
    /// The full rendered record (survivors only).
    pub(crate) full: Vec<u8>,
    /// GT codes, one per sample.
    pub(crate) codes: Vec<GtCode>,
    /// The plan's Integer FORMAT columns.
    pub(crate) int_columns: Vec<Vec<u32>>,
    /// The plan's Float FORMAT columns.
    pub(crate) float_columns: Vec<Vec<f32>>,
    /// Policy triggers from the GT decode.
    pub(crate) counters: PolicyCounters,
    /// The record's FORMAT descriptors, walked once by the GT decoder and
    /// reused by the column decoder (doc_v28 V28-16).
    pub(crate) formats: reed_io::bcf::FormatTable,
    /// Whether the last decoded record's FORMAT carried a GT key.
    pub(crate) has_gt: bool,
}

impl NativeScratch {
    /// Allocates the buffers for a plan's FORMAT keys. The GT table is
    /// shared across workers (A6-10: one 65,536-entry table per run, not
    /// one per worker).
    #[must_use]
    pub(crate) fn new(
        table: std::sync::Arc<reed_io::bcf::GtTable>,
        n_samples: usize,
        int_specs: &[IntSpec],
        float_keys: &[Vec<u8>],
    ) -> Self {
        Self {
            table,
            site_line: Vec::with_capacity(1 << 10),
            full: Vec::with_capacity(1 << 14),
            codes: Vec::with_capacity(n_samples),
            int_columns: vec![Vec::with_capacity(n_samples); int_specs.len()],
            float_columns: vec![Vec::with_capacity(n_samples); float_keys.len()],
            counters: PolicyCounters::default(),
            formats: reed_io::bcf::FormatTable::new(),
            has_gt: false,
        }
    }

    /// Decodes one framed record into the buffers: the site line, the GT
    /// codes and the plan's FORMAT columns. Returns the record's position
    /// (needed by the callers' index keys).
    ///
    /// # Errors
    ///
    /// [`EngineError::Job`] for malformed records and dictionary misses.
    pub(crate) fn decode(
        &mut self,
        dict: &reed_io::bcf::BcfDict,
        bytes: &[u8],
        int_specs: &[IntSpec],
        float_keys: &[Vec<u8>],
        n_samples: usize,
    ) -> Result<(), EngineError> {
        let rec = reed_io::bcf::record_ref(bytes).map_err(EngineError::from)?;
        let header = reed_io::bcf::site_header(&rec).map_err(EngineError::from)?;
        self.site_line.clear();
        reed_io::bcf::render_site_line(&rec, dict, &mut self.site_line)
            .map_err(EngineError::from)?;
        let contig = dict
            .contig(header.chrom)
            .ok_or_else(|| EngineError::job("BCF contig index is not in the dictionary"))?;
        // doc_v30 R03: the telomere sentinel is decoded in one place.
        let pos1 = header.pos1().map_err(EngineError::from)?.value();
        self.counters = PolicyCounters::default();
        // One descriptor walk serves the GT lookup and the typed columns
        // (doc_v28 V28-16).
        self.has_gt = reed_io::bcf::decode_record_gt_with_format(
            &rec,
            &header,
            &reed_io::bcf::GtQuery {
                gt_key: reed_io::bcf::format_key(dict, b"GT"),
                n_samples,
                contig_name: contig,
                pos1,
                vcf44: dict.vcf44(),
            },
            &self.table,
            &mut self.codes,
            &mut self.counters,
            Some(&mut self.formats),
        )
        .map_err(EngineError::from)?;
        let float_keys: Vec<&[u8]> = float_keys.iter().map(Vec::as_slice).collect();
        reed_io::bcf::decode_format_columns_with_table(
            &rec,
            &header,
            dict,
            &self.formats,
            int_specs,
            &float_keys,
            &mut self.int_columns,
            &mut self.float_columns,
        )
        .map_err(EngineError::from)?;
        Ok(())
    }
}

/// The stages after the decoder — mask, count, tail, body — shared by the
/// text path ([`RecordPipeline::process`]) and the native path
/// ([`RecordPipeline::process_scanned`], doc_v4 O-4). The parameters are the
/// pipeline's fields, borrowed disjointly so the scan can hold the decoder.
///
/// `keep` must be the FULL-LENGTH sample mask — one entry per sample
/// column, `keep.len() == scan.codes.len()` (doc_v20 S68). A short mask is
/// a programming error: caught by the debug assertion below, and by the
/// direct indexing on the first out-of-range sample in release builds.
#[allow(clippy::too_many_arguments)]
fn run_stages<'a, F>(
    lr: &LineRef<'a>,
    site: &SiteView<'a>,
    pos1: u64,
    scan: &ScanOutput<'_>,
    plan: &FilterPlan,
    keep: &[bool],
    opts: PipelineOptions,
    funnel: &mut FunnelPartial,
    head_passed: bool,
    field_rules: &[reed_filter::plan::MaskRule],
    field_rule_map: &[usize],
    masked: &mut Bitset,
    mask_rule: &mut [u16],
    counts: &mut SiteCounts,
    fmt_storage: &mut [(Vec<u8>, Option<f64>)],
    hwe: &mut HweCache,
    info_index: Option<&InfoIndex>,
    info_trusted: bool,
    mut body: F,
) -> Result<Processed, EngineError>
where
    F: FnMut(&mut RecordView<'_, '_>) -> Result<(), EngineError>,
{
    // doc_v20 S68: the sketch path's mid stage packs the same mask into
    // bitmap words sized by the header's sample count; tolerating a short
    // mask here (the old short-mask `unwrap_or` default) kept the tail
    // samples while the mid stage dropped them, so the two strategies
    // counted different sample sets. Full length is the contract.
    debug_assert_eq!(
        keep.len(),
        scan.codes.len(),
        "keep mask must be full length (doc_v20 S68): {} entries for {} samples",
        keep.len(),
        scan.codes.len(),
    );
    // ---- mask + count stage (A6-17: field rules run columnar — one
    // contiguous pass per rule over the scanned columns; the `--set-gts .`
    // expression path reuses the pipeline's FORMAT table in place, with no
    // per-sample allocation) ----
    masked.clear();
    mask_rule.fill(u16::MAX);
    *counts = SiteCounts::default();
    counts.has_gt = scan.has_gt;
    let evaluated = |i: usize| opts.mask_all_samples || keep[i];
    // Site context for the `--set-gts .` expressions (no genotype-derived
    // fields: the plan rejects those, so the counts are not needed).
    let mut expr_site = expr::SiteValues::from_line(lr, pos1, None, info_trusted);
    expr_site.info_index = info_index;
    expr_site.tags = Some(plan.tags.as_ref());

    // Expression rules first (declaration order among themselves), one
    // sample at a time: the FORMAT slots update in place and the
    // evaluation borrows the table.
    if !fmt_storage.is_empty() {
        // doc_v20 S68: iterate the decoded samples (`enumerate`), not a
        // range — `keep[i]` below must meet every sample, never a
        // truncated view of either slice.
        for (i, _) in scan.codes.iter().enumerate() {
            if !evaluated(i) {
                continue;
            }
            for (slot, field) in fmt_storage.iter_mut().zip(&plan.fmt_expr_fields) {
                slot.1 = fmt_value_at(scan, field, i);
            }
            let mut sample_site = expr_site;
            sample_site.fmt = Some(fmt_storage);
            for (rule_index, rule) in plan.mask.iter().enumerate() {
                let Some(expr) = &rule.expr else {
                    continue;
                };
                let truth = expr::eval(expr, &sample_site);
                let fires = if rule.include { !truth } else { truth };
                if fires {
                    attribute_hit(
                        i,
                        rule_index,
                        keep[i],
                        opts.counts,
                        masked,
                        mask_rule,
                        funnel,
                    );
                    break;
                }
            }
        }
    }

    // Field rules columnar: each rule compares its whole scanned column and
    // the masked check preserves the first-hit attribution (the value
    // observation per rule is unchanged — several rules may share one
    // field, DP<5 and DP>100 both read DP).
    for (local, rule) in field_rules.iter().enumerate() {
        let rule_index = field_rule_map[local];
        // The shared missing-value table (doc_v25 V25-04): a missing value
        // fires only when the rule opted in with `on_missing = mask`.
        let mask_ctx = reed_filter::semantics::MissingCtx::ColumnarMask(rule.on_missing);
        let missing_fires = reed_filter::semantics::compare_missing(
            rule.cmp.op.into(),
            reed_filter::semantics::MissingSides::Lhs,
            mask_ctx,
        );
        if let Some(j) = rule.float_column {
            let Some(column) = scan.float_columns.get(j) else {
                continue;
            };
            for (i, &x) in column.iter().enumerate() {
                if masked.get(i) || !evaluated(i) {
                    continue;
                }
                let fires = if x.is_nan() {
                    missing_fires
                } else {
                    rule.cmp.apply_f64(f64::from(x))
                };
                if !fires {
                    continue;
                }
                attribute_hit(
                    i,
                    rule_index,
                    keep[i],
                    opts.counts,
                    masked,
                    mask_rule,
                    funnel,
                );
            }
        } else {
            let Some(column) = scan.int_columns.get(rule.int_column) else {
                continue;
            };
            // Integer thresholds compare in the integer domain (A6-17: no
            // per-element u32→f64 round-trip; the semantics are the same —
            // u32 widens exactly and the op is the same enum).
            match rule.cmp.value {
                reed_filter::spec::Typed::Int(threshold) => {
                    let op = rule.cmp.op;
                    for (i, &x) in column.iter().enumerate() {
                        if masked.get(i) || !evaluated(i) {
                            continue;
                        }
                        let fires = if x == INT_MISSING {
                            missing_fires
                        } else {
                            op.apply_i64(i64::from(x), threshold)
                        };
                        if !fires {
                            continue;
                        }
                        attribute_hit(
                            i,
                            rule_index,
                            keep[i],
                            opts.counts,
                            masked,
                            mask_rule,
                            funnel,
                        );
                    }
                }
                reed_filter::spec::Typed::Float(_) => {
                    for (i, &x) in column.iter().enumerate() {
                        if masked.get(i) || !evaluated(i) {
                            continue;
                        }
                        let fires = if x == INT_MISSING {
                            missing_fires
                        } else {
                            rule.cmp.apply_f64(f64::from(x))
                        };
                        if !fires {
                            continue;
                        }
                        attribute_hit(
                            i,
                            rule_index,
                            keep[i],
                            opts.counts,
                            masked,
                            mask_rule,
                            funnel,
                        );
                    }
                }
            }
        }
    }

    // The shared counting semantic (doc_v25 V25-07a): masked calls count as
    // missing. The called→missing transition counter stays here — it is the
    // filter's attribution, not part of the count definition.
    if opts.counts {
        *counts = reed_core::count::SiteCounts::from_codes_kept(scan.codes, keep, Some(masked));
        counts.has_gt = scan.has_gt;
        for (i, &code) in scan.codes.iter().enumerate() {
            if keep[i] && masked.get(i) && code.is_called_any() {
                funnel.masked_gt += 1;
            }
        }
    }

    // ---- tail stage (single pass; the sketch path defers it) ----
    if let Some(n_out) = opts.tail_n_samples.filter(|_| head_passed) {
        let mut values = reed_filter::expr::SiteValues::from_line(
            lr,
            pos1,
            Some(reed_filter::expr::GtCounts {
                ac: counts.ac,
                an: counts.an,
                n_missing: counts.n_missing,
                n_samples: n_out,
            }),
            info_trusted,
        );
        values.info_index = info_index;
        values.tags = Some(plan.tags.as_ref());
        if !eval_tail(
            &values,
            counts,
            usize::try_from(n_out).unwrap_or(usize::MAX),
            &plan.tail,
            &mut funnel.tail_hits,
            hwe,
        ) {
            return Ok(Processed {
                head_passed: true,
                emitted: false,
            });
        }
    }

    let counts = opts.counts.then_some(&*counts);
    let mut view = RecordView {
        line: lr,
        site,
        scan,
        counts,
        masked,
        mask_rule,
        pos1,
        funnel,
    };
    body(&mut view)?;
    Ok(Processed {
        head_passed,
        emitted: true,
    })
}

/// One sample's scanned `FORMAT` value for a `--set-gts .` expression field
/// (`None` = missing).
fn fmt_value_at(
    scan: &ScanOutput<'_>,
    field: &reed_filter::plan::FmtExprField,
    i: usize,
) -> Option<f64> {
    match field.float_column {
        Some(j) => scan
            .float_columns
            .get(j)
            .and_then(|column| column.get(i))
            .copied()
            .filter(|x| !x.is_nan())
            .map(f64::from),
        None => scan
            .int_columns
            .get(field.int_column)
            .and_then(|column| column.get(i))
            .copied()
            .filter(|&x| x != INT_MISSING)
            .map(f64::from),
    }
}

/// Attributes a mask hit to sample `i`: the bit, the owning rule and the
/// funnel counter (the first firing rule owns the sample; already-missing
/// samples are attributed too, matching the reported called→missing
/// transitions).
fn attribute_hit(
    i: usize,
    rule_index: usize,
    kept: bool,
    counts_enabled: bool,
    masked: &mut Bitset,
    mask_rule: &mut [u16],
    funnel: &mut FunnelPartial,
) {
    masked.set(i, true);
    if let Ok(slot) = u16::try_from(rule_index) {
        mask_rule[i] = slot;
    }
    if counts_enabled
        && kept
        && let Some(slot) = funnel.mask_hits.get_mut(rule_index)
    {
        *slot += 1;
    }
}

#[cfg(test)]
mod tests {
    // Every test in this module is debug-only (the short-keep assertion is
    // compiled out in release), so the module's only imports are too.
    #[cfg(debug_assertions)]
    use super::*;
    #[cfg(debug_assertions)]
    use reed_core::tag_table::{TagNumber, TagTable, TagType};

    /// The empty plan (no head/mask/tail rules, GT declared) — the
    /// construction pattern from `filtered.rs`'s tests. Only the
    /// debug-only test uses it, so release would see it as dead code.
    #[cfg(debug_assertions)]
    fn empty_plan() -> reed_filter::plan::FilterPlan {
        let mut tags = TagTable::new();
        tags.add_format("GT", TagType::Character, TagNumber::Count(1));
        let spec = reed_filter::spec::FilterSpec::default();
        reed_filter::plan::compile(&spec, &tags, "", false)
            .expect("invariant: the empty spec compiles")
    }

    /// doc_v20 S68: `keep` must be FULL LENGTH — one entry per sample
    /// column. A short mask used to be silently tolerated as "keep the
    /// tail samples" here (the old short-mask `unwrap_or` default) while
    /// the sketch path's mid stage DROPPED them, so the two strategies
    /// counted different sample sets; the pinned contract is that a short
    /// keep is a programming error, caught in debug builds by the length
    /// assertion (release builds panic on the first out-of-range index).
    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "keep mask must be full length")]
    fn s68_short_keep_mask_is_a_programming_error() {
        let plan = empty_plan();
        let mut pipeline = RecordPipeline::new(2, &[], &[], GenotypePolicies::default(), &[]);
        pipeline.resize_for(&plan);
        let mut funnel = FunnelPartial::default();
        let _ = pipeline.process(
            b"1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t1/1",
            &plan,
            // One entry for a two-sample record: short by one.
            &[true],
            PipelineOptions {
                mask_all_samples: false,
                require_contig: false,
                tail_n_samples: None,
                counts: true,
            },
            &mut funnel,
            |_view| Ok(()),
        );
    }
}
