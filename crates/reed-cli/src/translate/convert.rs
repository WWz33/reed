//! `reed convert` flag translation (docs/rounds/v13/02 §1): the gate rules,
//! the request construction, the run and the output log.

use std::path::{Path, PathBuf};

use reed::ThreadBudget;
use reed::{
    ConvertRequest, ConvertTarget, PhyloFormats, PhyloOptions, Populations, run_convert,
    run_convert_opened,
};

use crate::cli::ConvertCli;

/// The default output prefix: the input file name with its known extensions
/// stripped (`in.vcf.gz` → `in`, v13 §3.6). `None` for stdin.
fn default_prefix(path: &Path) -> Option<PathBuf> {
    let name = path.file_name()?.to_str()?;
    let mut stem = name;
    loop {
        let mut changed = false;
        for ext in [".gz", ".bgz", ".vcf", ".bcf"] {
            if let Some(rest) = stem.strip_suffix(ext) {
                stem = rest;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    (!stem.is_empty()).then(|| PathBuf::from(stem))
}

/// Parses one `-O` spelling for `--vcf`: `v` (plain text) or `z[LEVEL]`
/// (BGZF, default level 6). The `b`/`u` (BCF) spellings are rejected.
///
/// # Errors
///
/// An unsupported type letter or an out-of-range level.
fn parse_vcf_output_type(spec: &str) -> Result<(bool, u8), reed::Error> {
    crate::params::parse_text_output_type(
        spec,
        "v or z with an optional 1-9 level, e.g. z6",
        "hapmap→VCF supports -O v or -O z only (no BCF output)",
    )
}

/// Runs the hapmap→VCF reverse conversion (`reed convert --vcf`, doc_v13
/// §3.12). The input is a hapmap (`.hmp.txt`), so every VCF-input target and
/// its knobs are rejected up front.
fn run_vcf_cli(args: ConvertCli) -> Result<(), reed::Error> {
    // --vcf reads a hapmap: exclusive with every VCF-input target (rule 6).
    if args.phylip
        || args.fasta
        || args.nexus
        || args.nexus_binary
        || args.sfs.is_some()
        || args.count_012
        || args.hapmap
        || args.msa
    {
        return Err(reed::Error::usage(
            "cannot mix --vcf (a hapmap input) with VCF-input targets",
        ));
    }
    // Sample subsetting is not supported: the hapmap header is the sample set.
    if !args.sample_args.samples.is_empty()
        || args.sample_args.samples_file.is_some()
        || args.sample_args.keep.is_some()
        || args.sample_args.remove.is_some()
    {
        return Err(reed::Error::usage(
            "--vcf converts every sample in the hapmap header; \
             -s/-S/--keep/--remove are not supported",
        ));
    }
    // Every other target's knob is inert here; reject rather than ignore.
    if args.proj.is_some()
        || args.sfs_int
        || args.pop.is_some()
        || args.force_samples
        || args.outgroup.is_some()
        || args.min_samples_locus.is_some()
        || args.resolve_iupac
        || args.write_used_sites
        || args.reference.is_some()
        || !args.region.is_empty()
        || args.flank > 0
        || args.collapse_suffix.is_some()
    {
        return Err(reed::Error::usage(
            "--vcf (a hapmap input) takes no VCF-input options; only -o, -O, \
             --no-version and --no-command apply",
        ));
    }

    // -O wins; otherwise infer from the -o extension (.gz/.bgz → BGZF z6).
    let (compressed, level) = match args.output_type.as_deref() {
        Some(spec) => parse_vcf_output_type(spec)?,
        None => {
            let gz = args.out.as_deref().is_some_and(|p| {
                let lower = p.to_ascii_lowercase();
                lower.ends_with(".gz") || lower.ends_with(".bgz")
            });
            (gz, 6)
        }
    };

    let command_line = if args.no_command {
        String::new()
    } else {
        crate::params::command_line()
    };
    let request = {
        let mut __f06_8: ConvertRequest = ConvertRequest::default();
        __f06_8.targets = vec![ConvertTarget::Vcf {
            compressed,
            level,
            output: args.out.as_deref().and_then(crate::units::output_path),
            command_line,
            no_version: args.no_version,
        }];
        __f06_8
    };

    let budget = ThreadBudget::from_cli(args.threads, args.memory);
    let abort = reed::abort_for(&budget);
    let ctx = reed::RunContext::new(&budget, &abort.signal);

    let input_file = crate::units::input_path(&args.input);
    let run_start = std::time::Instant::now();
    let report = run_convert(input_file.as_deref().map(Path::new), &request, &ctx)?;
    let run_secs = run_start.elapsed().as_secs_f64();

    if args.verbosity.shows_summary() {
        let dest = args.out.as_deref().unwrap_or("stdout");
        eprintln!(
            "{} records in {:.1}s -> {}",
            report.n_records,
            report.elapsed.as_secs_f64(),
            dest
        );
    }
    if args.verbosity.shows_timing() {
        eprintln!("# reed convert timing");
        eprintln!("phase.run_ms\t{:.3}", run_secs * 1e3);
        eprintln!("n_records_in\t{}", report.n_records);
        super::common::print_engine_metrics(&report.metrics);
    }
    if let Some(counters) = &report.counters
        && counters.malformed > 0
    {
        eprintln!(
            "warning: skipped {} malformed hapmap row(s)",
            counters.malformed
        );
    }
    Ok(())
}

/// Runs the conversion for the parsed flags.
///
/// # Errors
///
/// Translation (gate rules) and driver failures.
pub(crate) fn run_convert_cli(args: ConvertCli) -> Result<(), reed::Error> {
    args.verbosity.init_tracing();
    let started = std::time::Instant::now();

    // (doc_v20 R5) refuse `-o` == input before any writer opens: the
    // `--vcf` route writes `-o` verbatim (truncating the input mid-read),
    // and a prefix naming the input is the same operator error. Guarding
    // here covers both routes with one check.
    let input_file = crate::units::input_path(&args.input);
    super::common::refuse_output_eq_input(
        input_file.as_deref(),
        args.out.as_deref().map(Path::new),
    )?;

    // ---- The hapmap→VCF reverse target (doc_v13 §3.12) -------------------
    if args.to_vcf {
        return run_vcf_cli(args);
    }
    if args.output_type.is_some() {
        return Err(reed::Error::usage("-O/--output-type is only used by --vcf"));
    }
    if args.no_version || args.no_command {
        return Err(reed::Error::usage(
            "--no-version/--no-command are only used by --vcf",
        ));
    }

    // ---- Gate rules (v13 §1.1) -------------------------------------------
    let phylo_target = args.phylip || args.fasta || args.nexus;
    let phylo_adjusted = phylo_target || args.nexus_binary;
    if !(phylo_target
        || args.nexus_binary
        || args.sfs.is_some()
        || args.count_012
        || args.hapmap
        || args.msa)
    {
        return Err(reed::Error::usage(
            "nothing to convert: give --sfs, a phylo format (--phylip/--fasta/--nexus), \
             --012, --hapmap, --msa or --vcf",
        ));
    }
    if args.proj.is_some() && args.sfs.is_none() {
        return Err(reed::Error::usage("--proj needs --sfs"));
    }
    if (args.pop.is_some() || args.force_samples) && args.sfs.is_none() {
        return Err(reed::Error::usage(
            "--pop/--force-samples are only used by --sfs",
        ));
    }
    if args.outgroup.is_some() && !phylo_adjusted {
        return Err(reed::Error::usage(
            "--outgroup needs a phylo output (--phylip/--fasta/--nexus/--nexus-binary)",
        ));
    }
    if args.resolve_iupac && !phylo_target {
        return Err(reed::Error::usage(
            "--resolve-iupac needs a nucleotide output (--phylip/--fasta/--nexus)",
        ));
    }
    if args.write_used_sites && !phylo_target {
        return Err(reed::Error::usage(
            "--write-used-sites needs a nucleotide output (--phylip/--fasta/--nexus)",
        ));
    }
    if args.min_samples_locus.is_some() && !(phylo_adjusted || args.count_012 || args.hapmap) {
        return Err(reed::Error::usage(
            "--min-samples-locus needs a locus-stream output \
             (--phylip/--fasta/--nexus/--nexus-binary/--012/--hapmap)",
        ));
    }
    if args.msa && args.reference.is_none() {
        return Err(reed::Error::usage("--msa needs --reference FILE (a FASTA)"));
    }
    if args.reference.is_some() && !args.msa {
        return Err(reed::Error::usage("--reference is only used by --msa"));
    }
    if !args.msa && (!args.region.is_empty() || args.flank > 0 || args.collapse_suffix.is_some()) {
        return Err(reed::Error::usage(
            "--region/--flank/--collapse-suffix are only used by --msa",
        ));
    }

    // ---- Open once (stdin streams) ---------------------------------------
    // doc_v21 S19 / doc_v23 V23-21: `-o -` or an empty prefix writes
    // prefixed files and exits 0, so both are refused before any work.
    if let Some(prefix) = args.out.as_deref() {
        super::common::require_output_prefix(prefix, "reed convert")?;
    }
    let prefix = match &args.out {
        Some(p) => PathBuf::from(p),
        None => input_file
            .as_deref()
            .and_then(default_prefix)
            .ok_or_else(|| {
                reed::Error::usage(
                    "conversion writes files: pass -o PREFIX (stdin inputs have no name)",
                )
            })?,
    };
    // The run log is the CLI's own output; the driver plans the target
    // outputs. Both must stay off the input/reference/population files
    // (v29 D29-04 A).
    let log_path = {
        let mut path = prefix.clone().into_os_string();
        path.push(".log");
        PathBuf::from(path)
    };
    let mut guarded: Vec<(&Path, &str)> = Vec::new();
    if let Some(input) = input_file.as_deref() {
        guarded.push((input, "input"));
    }
    if let Some(reference) = args.reference.as_deref() {
        guarded.push((Path::new(reference), "reference FASTA"));
    }
    if let Some(populations) = args.pop.as_deref() {
        guarded.push((Path::new(populations), "populations file"));
    }
    super::common::refuse_sidecar_alias(&log_path, &guarded)?;
    let mut opened = Some(reed::open_regions(input_file.as_deref(), &[])?);
    let facts = opened.as_ref().expect("invariant: just opened").facts();
    let sample_names: Vec<String> = facts.sample_names.clone();
    let keep_samples = super::common::parse_sample_keep(&args.sample_args, &sample_names)
        .map_err(reed::Error::usage)?;

    // ---- Targets ---------------------------------------------------------
    let populations = match &args.pop {
        Some(groups) => Populations::File(PathBuf::from(groups)),
        None => Populations::All,
    };
    // doc_v21 M10: resolve group names with the run's own parser (header
    // aware), so `--force-samples` cannot renumber them.
    let group_names = populations.group_names(&sample_names, args.force_samples)?;
    let mut targets = Vec::new();
    if let Some(sfs_request) =
        super::build_sfs_request(args.sfs.as_deref(), args.proj.as_deref(), &group_names)?
    {
        targets.push(ConvertTarget::Sfs {
            request: sfs_request,
            int_dtype: args.sfs_int,
        });
    }
    // The outgroup is an alignment-wide option: `--outgroup` with only
    // `--nexus-binary` still carries a formats-empty Phylo target so the bin
    // matrix honors it and the name is validated (doc_v15 D15-6).
    if phylo_target || args.outgroup.is_some() {
        targets.push(ConvertTarget::Phylo {
            formats: PhyloFormats {
                phylip: args.phylip,
                fasta: args.fasta,
                nexus: args.nexus,
            },
            options: {
                let mut __f06_9: PhyloOptions = PhyloOptions::default();
                __f06_9.outgroup = args.outgroup.clone();
                __f06_9.resolve_iupac = args.resolve_iupac;
                __f06_9.write_used_sites = args.write_used_sites;
                __f06_9
            },
        });
    }
    if args.nexus_binary {
        targets.push(ConvertTarget::NexusBin);
    }
    if args.count_012 {
        targets.push(ConvertTarget::CountMatrix);
    }
    if args.hapmap {
        targets.push(ConvertTarget::Hapmap);
    }
    if args.msa {
        targets.push(ConvertTarget::Msa {
            reference: PathBuf::from(args.reference.as_deref().expect("invariant: checked above")),
            // Parsed against the reference FASTA contigs by the driver
            // (doc_v30 R04); the CLI has no header at this point.
            regions: args.region.clone(),
            flank: args.flank,
            collapse_suffix: args.collapse_suffix.clone(),
        });
    }
    let request = {
        let mut __f06_10: ConvertRequest = ConvertRequest::default();
        __f06_10.targets = targets;
        __f06_10.prefix = prefix.clone();
        __f06_10.populations = populations;
        __f06_10.force_samples = args.force_samples;
        __f06_10.keep_samples = keep_samples;
        __f06_10.min_samples_locus = args.min_samples_locus;
        __f06_10.seed = 0;
        __f06_10
    };

    let budget = ThreadBudget::from_cli(args.threads, args.memory);
    let abort = reed::abort_for(&budget);
    let ctx = reed::RunContext::new(&budget, &abort.signal);

    let source = opened.take().expect("invariant: convert reads once");
    let run_start = std::time::Instant::now();
    let report = run_convert_opened(source, &request, &ctx)?;
    let run_secs = run_start.elapsed().as_secs_f64();

    // ---- The run log (v13 §5.2) ------------------------------------------
    let mut files = report.files.clone();
    {
        use std::fmt::Write as _;
        let mut log = String::new();
        let _ = writeln!(log, "reed {}", env!("CARGO_PKG_VERSION"));
        let _ = writeln!(log, "command: {}", crate::params::command_line());
        let _ = writeln!(
            log,
            "targets: {}",
            request.to_args().unwrap_or_default().join(" ")
        );
        if let Some(counters) = &report.counters {
            let _ = writeln!(
                log,
                "counters: total_records={} excess_missing={} mnps={} accepted={} \
                 biallelic_for_bin={} malformed={} polyploid={}",
                counters.total_records,
                counters.excess_missing,
                counters.mnps,
                counters.accepted,
                counters.biallelic_for_bin,
                counters.malformed,
                counters.polyploid
            );
        }
        let _ = writeln!(
            log,
            "outgroup: {}",
            args.outgroup.as_deref().unwrap_or("none")
        );
        let _ = writeln!(log, "records: {}", report.n_records);
        log.push_str(
            "methods:\n  phylo  PHYLIP/FASTA/NEXUS per Ortiz 2019 (vcf2phylip semantics)\n  \
             012    vcftools 0/1/2 matrix\n  hapmap TASSEL .hmp.txt\n  \
             msa    reference-driven alignment (vcf2msa semantics, no external aligner)\n  \
             sfs    Marth 2004; Gutenkunst 2009\n",
        );
        reed::frontend::write_atomic(&log_path, log)?;
        files.push(log_path);
    }
    if args.verbosity.shows_summary() {
        eprintln!(
            "{} records in {:.1}s -> {}",
            report.n_records,
            report.elapsed.as_secs_f64(),
            files
                .iter()
                .map(|p| p.display().to_string())
                .collect::<Vec<_>>()
                .join(", ")
        );
    }
    if args.verbosity.shows_timing() {
        eprintln!("# reed convert timing");
        // `run_convert` opens the input itself, so there is no separate open
        // phase; the old `phase.open_ms 0.0` line was a placeholder.
        eprintln!("phase.run_ms\t{:.3}", run_secs * 1e3);
        eprintln!("n_records_in\t{}", report.n_records);
        super::common::print_engine_metrics(&report.metrics);
    }
    let _ = started;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// doc_v20 R4: `-O ''` (clap accepts the empty value) is a usage error
    /// naming the accepted spellings — the parser used to `split_at(1)` the
    /// empty string and abort with exit 101.
    #[test]
    fn r4_empty_output_type_is_a_usage_error() {
        let err = parse_vcf_output_type("").expect_err("the empty -O must be refused");
        assert_eq!(err.kind(), reed::ErrorKind::Usage, "{err}");
        assert!(err.to_string().contains("invalid -O ''"), "{err}");
    }
}
