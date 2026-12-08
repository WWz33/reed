//! `reed stats` flag translation (doc_v14 02 §2.2): the per-site/per-sample
//! QC reports and the bcftools-stats summary. The windowed
//! population-genetics statistics live in `reed popg`; the flags that moved
//! are refused here with the exact rewrite (doc_v14 02 §2.4).

use std::path::PathBuf;

use reed::frontend::{HistKind, HistMetric};

use crate::cli::StatsCli;

use super::common::prelude;

/// Parses `--hist LIST` and resolves every generic tag against the header's
/// `TagTable` (cli.md §0.7: flags are checked before the first record). A tag
/// must exist and be `Integer` or `Float`; `Flag`/`String`/`Character` is a
/// usage error.
///
/// # Errors
///
/// Usage messages for an unknown metric, an unknown tag, or a non-numeric
/// tag type.
fn parse_hist(list: Option<&str>, tags: &reed::TagTable) -> Result<Vec<HistMetric>, reed::Error> {
    use reed::TagType;
    let Some(list) = list else {
        return Ok(Vec::new());
    };
    let mut metrics: Vec<HistMetric> = Vec::new();
    for element in list.split(',').map(str::trim).filter(|e| !e.is_empty()) {
        let mut metric = HistMetric::parse(element).map_err(reed::Error::usage)?;
        if let HistMetric::Tag { format, tag, .. } = &metric {
            let def = if *format {
                tags.format(tag)
            } else {
                tags.info(tag)
            };
            let Some(def) = def else {
                let scope = if *format { "FORMAT" } else { "INFO" };
                return Err(reed::Error::usage(format!(
                    "--hist {element:?}: the header declares no {scope}/{tag}"
                )));
            };
            let kind = match def.ty {
                TagType::Integer => HistKind::Int,
                TagType::Float => HistKind::Float,
                other => {
                    return Err(reed::Error::usage(format!(
                        "--hist {element:?}: {tag} is {other:?}; only Integer and Float tags \
                         have histograms"
                    )));
                }
            };
            metric = HistMetric::Tag {
                format: *format,
                tag: tag.clone(),
                kind,
            };
        } else {
            // The built-ins ride fields the header must declare too; without
            // this the run wrote an all-zero histogram and exited 0
            // (doc_v14 02 §3.3 promises a usage error).
            //
            // `--hist dp` is the depth column (V22-R2-4): FORMAT/DP when
            // declared, else the AD-sum fallback, matching `--summary`,
            // `--depth` and the filter's `--min-dp` (doc_v22 D22-1). The
            // type checks live in `reed::validate_report_tags`, so
            // the CLI and library callers share them.
            let required: Option<(&str, &str)> = match metric {
                HistMetric::Gq => Some(("FORMAT", "GQ")),
                HistMetric::Dp => {
                    if tags.format("DP").is_none() && tags.format("AD").is_none() {
                        return Err(reed::Error::usage(format!(
                            "--hist {element:?}: the header declares no FORMAT/DP or FORMAT/AD \
                             (the depth histogram falls back to the AD sum)"
                        )));
                    }
                    None
                }
                HistMetric::DpSite => Some(("INFO", "DP")),
                _ => None,
            };
            if let Some((scope, name)) = required {
                let declared = if scope == "FORMAT" {
                    tags.format(name)
                } else {
                    tags.info(name)
                };
                if declared.is_none() {
                    return Err(reed::Error::usage(format!(
                        "--hist {element:?}: the header declares no {scope}/{name}"
                    )));
                }
            }
        }
        if !metrics.contains(&metric) {
            metrics.push(metric);
        }
    }
    Ok(metrics)
}

/// The flags that moved to `reed popg`, in the order the error names them
/// (doc_v14 02 §2.4): the redirect is a usage error with the exact rewrite,
/// never a silent alias (the `--max-missing` family's pattern, cli.md §4.4).
const MOVED: &[&str] = &[
    "--pi",
    "--dxy",
    "--theta",
    "--tajima-d",
    "--fst",
    "--fst-global",
    "--pbs",
    "--pbs-normed",
    "--f2",
    "--f3",
    "--f4",
    "--dstat",
    "--f4-ratio",
    "--block-size",
    "--ld-decay",
    "--ld-pairs",
    "--sfs",
    "--proj",
    "--sfs-int",
    "--variant-only",
    "--bypass-invariant-check",
    "--contig-lengths",
    "--window",
    "--bed-file",
    "--step",
    "--levels",
    "--skip-empty",
];

/// The first moved flag present on the command line, if any.
fn moved_flag(args: &StatsCli) -> Option<&'static str> {
    let present: &[(&str, bool)] = &[
        ("--pi", args.pi),
        ("--dxy", args.dxy),
        ("--theta", args.theta),
        ("--tajima-d", args.tajima_d),
        ("--fst", args.fst.is_some()),
        ("--fst-global", args.fst_global),
        ("--pbs", !args.pbs.is_empty()),
        ("--pbs-normed", args.pbs_normed),
        ("--f2", !args.f2.is_empty()),
        ("--f3", !args.f3.is_empty()),
        ("--f4", !args.f4.is_empty()),
        ("--dstat", !args.dstat.is_empty()),
        ("--f4-ratio", !args.f4_ratio.is_empty()),
        ("--block-size", args.block_size.is_some()),
        ("--ld-decay", args.ld_decay.is_some()),
        ("--ld-pairs", args.ld_pairs),
        ("--sfs", args.sfs.is_some()),
        ("--proj", args.proj.is_some()),
        ("--sfs-int", args.sfs_int),
        ("--variant-only", args.variant_only),
        ("--bypass-invariant-check", args.bypass_invariant_check),
        ("--contig-lengths", args.contig_lengths.is_some()),
        ("--window", args.size.is_some()),
        ("--bed-file", args.bed_file.is_some()),
        ("--step", args.step.is_some()),
        ("--levels", args.levels.is_some()),
        ("--skip-empty", args.skip_empty),
    ];
    present.iter().find(|(_, on)| *on).map(|(name, _)| *name)
}

/// Runs the QC-report driver for the parsed flags.
///
/// # Errors
///
/// Translation (moved flags, missing `-o`, conflicting sources) and driver
/// failures.
pub(crate) fn run_stats_cli(args: StatsCli) -> Result<(), reed::Error> {
    args.verbosity.init_tracing();
    if let Some(flag) = moved_flag(&args) {
        debug_assert!(MOVED.contains(&flag));
        return Err(reed::Error::usage(format!(
            "{flag} moved to `reed popg`: the windowed population-genetics statistics live \
             there now; run `reed popg <input> --pop FILE {flag} ...`"
        )));
    }
    // `--tmp-dir` stays accepted (cli.md §2) but single-pass reports never
    // spill, so the option is inert here (doc_v15 D15-23).
    let _ = &args.tmp_dir;
    // `--pop` stratifies --freq/--missing/--singletons (doc_v14 02 §2.2);
    // a popfile without any of those is a silent no-op, so it is refused
    // (the D7-6 house pattern).
    if args.pop.is_some() && !(args.freq || args.missing || args.singletons) {
        return Err(reed::Error::usage(
            "--pop stratifies --freq/--missing/--singletons; pass at least one of them or drop \
             --pop",
        ));
    }
    // Both checks come before the input is opened: a usage error the
    // operator can fix must not be masked by a missing-file runtime error
    // (cli.md §0.7 validates before the first record).
    if !(args.freq
        || args.hardy
        || args.het
        || args.missing
        || args.depth
        || args.summary
        || args.singletons)
        && args.hist.is_none()
    {
        return Err(reed::Error::usage(
            "no report requested: pass --freq/--hardy/--het/--missing/--depth/--summary/--hist/\
             --singletons",
        ));
    }
    let Some(prefix) = args.out.clone() else {
        return Err(reed::Error::usage(
            "report mode writes files: pass -o PREFIX",
        ));
    };
    // doc_v21 S19 / doc_v23 V23-21: `-o -` or an empty prefix writes
    // prefixed files and exits 0, so both are refused before any work.
    super::common::require_output_prefix(&prefix, "reed stats")?;
    // R11 (doc_v25 V25-08): every command-line check before the input opens.
    // The `-s/-S` and site/threshold rejections used to run after `prelude`,
    // so a missing input file turned the same bad command into exit 1.
    let sample_flags = !args.sample_args.samples.is_empty()
        || args.sample_args.samples_file.is_some()
        || args.sample_args.keep.is_some()
        || args.sample_args.remove.is_some();
    let site_spec = super::filter::site_spec(&args.site_args).map_err(reed::Error::usage)?;
    if sample_flags || !super::common::site_spec_is_empty(&site_spec) {
        return Err(reed::Error::usage(
            "report mode (--freq/--hardy/--het/--missing/--depth/--summary) does not \
             apply -s/-S/--keep/--remove or site/threshold filters yet; run \
             `reed filter` first and feed its output to reed stats",
        ));
    }
    // The empty `--hist` list is decidable from the text alone; tag checks
    // (which need the header) stay after the open.
    if args
        .hist
        .as_deref()
        .is_some_and(|hist| hist.split(',').map(str::trim).all(str::is_empty))
    {
        return Err(reed::Error::usage(
            "--hist: the list is empty (want qual/dp/dp-site/gq/idl/af or INFO/<TAG>/FMT/<TAG>)",
        ));
    }
    let p = prelude(
        "reed stats",
        &args.input,
        &args.regions_args,
        &args.sample_args,
        &args.site_args,
        args.sites_file.as_deref(),
        None,
        args.threads,
        args.memory,
    )?;
    let facts_header = p
        .opened
        .as_ref()
        .expect("invariant: the report mode consumes the first open")
        .facts()
        .header
        .clone();
    let hist = parse_hist(
        args.hist.as_deref(),
        &reed::frontend::tag_table(&facts_header),
    )?;
    let request = {
        let mut __f06_35: reed::StatsReportRequest = reed::StatsReportRequest::default();
        __f06_35.hist = hist;
        __f06_35.freq = args.freq;
        __f06_35.hardy = args.hardy;
        __f06_35.het = args.het;
        __f06_35.missing = args.missing;
        __f06_35.depth = args.depth;
        __f06_35.summary = args.summary;
        __f06_35.singletons = args.singletons;
        __f06_35.populations = args
            .pop
            .as_deref()
            .map(|p| reed::Populations::File(std::path::PathBuf::from(p)));
        __f06_35.force_samples = args.force_samples;
        __f06_35.select = p.select.clone();
        __f06_35.prefix = PathBuf::from(&prefix);
        __f06_35
    };
    let source = p
        .opened
        .expect("invariant: the report mode consumes the first open");
    let reports_start = std::time::Instant::now();
    let abort = reed::abort_for(&p.budget);
    let ctx = reed::RunContext::new(&p.budget, &abort.signal);
    let outcome = reed::run_stats_opened(source, &request, &ctx)?;
    let reports_secs = reports_start.elapsed().as_secs_f64();
    let mut files = outcome.files.clone();
    if let Some(qc) = &outcome.qc {
        let mut path = std::ffi::OsString::from(&prefix);
        path.push(".stats");
        let path = std::path::PathBuf::from(path);
        let text = reed::frontend::render_bcftools_stats(qc, &p.sample_names);
        reed::frontend::write_bcftools_stats(&path, &text)?;
        files.push(path);
    }
    if args.verbosity.shows_summary() {
        eprintln!(
            "{} records in {:.1}s -> {}",
            outcome.n_records,
            reports_secs,
            files
                .iter()
                .map(|f| f.display().to_string())
                .collect::<Vec<_>>()
                .join(", ")
        );
    }
    if args.verbosity.shows_timing() {
        eprintln!("# reed stats timing (reports)");
        eprintln!("phase.open_ms\t{:.3}", p.open_secs * 1e3);
        eprintln!("phase.reports_ms\t{:.3}", reports_secs * 1e3);
        eprintln!("n_records\t{}", outcome.n_records);
        super::common::print_engine_metrics(&outcome.metrics);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// doc_v14 02 §2.4: every moved flag is refused with the rewrite naming
    /// `reed popg`, and the QC flags stay accepted (guard 3/11).
    #[test]
    fn moved_flags_redirect_to_popg() {
        use clap::Parser;
        let cli = crate::cli::Cli::try_parse_from(["reed", "stats", "in.vcf", "--pi", "-o", "p"])
            .expect("the 0.3.x spelling parses so the redirect can fire");
        let crate::cli::Command::Stats(stats) = cli.command else {
            panic!("stats subcommand");
        };
        assert_eq!(moved_flag(&stats), Some("--pi"));
        let err = run_stats_cli(stats).expect_err("moved flags must be refused");
        assert_eq!(err.kind(), reed::ErrorKind::Usage);
        assert!(err.to_string().contains("reed popg"), "{err}");
        assert!(err.to_string().contains("--pi"), "{err}");

        let cli = crate::cli::Cli::try_parse_from(["reed", "stats", "in.vcf", "--freq", "-o", "p"])
            .expect("parse");
        let crate::cli::Command::Stats(stats) = cli.command else {
            panic!("stats subcommand");
        };
        assert_eq!(moved_flag(&stats), None, "QC flags do not redirect");
    }

    /// A bare `reed stats` (no report flag) is a usage error naming the
    /// report flags (C14-2).
    #[test]
    fn bare_stats_is_a_usage_error() {
        use clap::Parser;
        let cli =
            crate::cli::Cli::try_parse_from(["reed", "stats", "in.vcf", "-o", "p"]).expect("parse");
        let crate::cli::Command::Stats(stats) = cli.command else {
            panic!("stats subcommand");
        };
        let err = run_stats_cli(stats).expect_err("bare stats must be refused");
        assert_eq!(err.kind(), reed::ErrorKind::Usage);
        assert!(err.to_string().contains("--freq"), "{err}");
    }

    /// `--pop` without any flag it stratifies is a usage error (D7-6: no
    /// silent no-ops); with one of them the request carries the file.
    #[test]
    fn pop_requires_a_stratified_report() {
        use clap::Parser;
        let dir = std::env::temp_dir().join(format!("reed-stats-pop-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("invariant: temp dir");
        let pops = dir.join("pops.tsv");
        std::fs::write(&pops, "s0\tA\n").expect("invariant: pops");
        let parse = |argv: &[&str]| {
            let cli = crate::cli::Cli::try_parse_from(argv).expect("parse");
            let crate::cli::Command::Stats(stats) = cli.command else {
                panic!("stats subcommand");
            };
            stats
        };
        let stats = parse(&[
            "reed",
            "stats",
            "in.vcf",
            "--pop",
            pops.to_str().unwrap(),
            "-o",
            "p",
        ]);
        let err = run_stats_cli(stats).expect_err("--pop alone is a silent no-op");
        assert_eq!(err.kind(), reed::ErrorKind::Usage);
        assert!(err.to_string().contains("--freq"), "{err}");

        let stats = parse(&[
            "reed",
            "stats",
            "in.vcf",
            "--pop",
            pops.to_str().unwrap(),
            "--freq",
            "-o",
            "p",
        ]);
        // The input does not exist, so the run fails at open time — after
        // the --pop checks, proving the stratified route accepted it.
        let err = run_stats_cli(stats).expect_err("no such input");
        assert_ne!(err.kind(), reed::ErrorKind::Usage, "{err}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
