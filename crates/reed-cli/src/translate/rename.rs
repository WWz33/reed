//! `reed rename` flag translation (doc_v14 02 §4): the identifier edits —
//! sample names, contig names, variant IDs and header lines. The flag
//! validation lives in the driver (`run_rename`), which checks every plane
//! before the first record (02 §4.3).

use std::path::PathBuf;

use reed::ThreadBudget;
use reed::{ChrStyle, RenameOutput, RenameSpec};

use crate::cli::RenameCli;
use crate::units::input_path;

/// Runs `reed rename` for the parsed flags.
///
/// # Errors
///
/// Usage failures from the flag validation and driver failures.
pub(crate) fn run_rename_cli(args: RenameCli) -> Result<(), reed::Error> {
    args.verbosity.init_tracing();
    let started = std::time::Instant::now();
    let spec = {
        let mut __f06_33: RenameSpec = RenameSpec::default();
        __f06_33.header = args.header.as_ref().map(PathBuf::from);
        __f06_33.fai = args.fai.as_ref().map(PathBuf::from);
        __f06_33.add_meta.clone_from(&args.add_meta);
        __f06_33.remove_meta.clone_from(&args.remove_meta);
        __f06_33.rename_chrs = args.rename_chrs.as_ref().map(PathBuf::from);
        __f06_33.chr_style = args
            .chr_style
            .as_deref()
            .map(ChrStyle::parse)
            .transpose()
            .map_err(reed::Error::usage)?;
        __f06_33.set_id.clone_from(&args.set_id);
        __f06_33
            .set_missing_var_ids
            .clone_from(&args.set_missing_var_ids);
        __f06_33.update_name = args.update_name.as_ref().map(PathBuf::from);
        __f06_33.idspace_to.clone_from(&args.idspace_to);
        __f06_33.rm_dup_ids = args.rm_dup_ids;
        __f06_33.clear_ids = args.clear_ids;
        __f06_33.samples.clone_from(&args.samples);
        __f06_33.samples_file = args.samples_file.as_ref().map(PathBuf::from);
        __f06_33
            .replace_sample_name
            .clone_from(&args.replace_sample_name);
        __f06_33
    };
    // `-O`/`-o`: the same rules as filter's `-O v|z[level]` (convert's
    // hapmap→VCF target shares the spelling).
    let (compressed, level) = match args.output_type.as_deref() {
        None => {
            // The extension decides when `-O` is absent.
            let compressed = args
                .out
                .as_deref()
                .is_some_and(|o| o.ends_with(".gz") || o.ends_with(".bgz"));
            (compressed, 6_u8)
        }
        Some(text) => crate::params::parse_text_output_type(
            text,
            "v or z with an optional 1-9 level, e.g. z6",
            "reed rename writes VCF text: -O accepts v or z (BCF input/output is \
             not supported yet)",
        )?,
    };
    let budget = ThreadBudget::from_cli(args.threads, args.memory);
    let abort = reed::abort_for(&budget);
    let ctx = reed::RunContext::new(&budget, &abort.signal);
    let command_line = crate::params::command_line();
    let write_index = reed::WriteIndex::parse(args.write_index.as_deref())?;
    // doc_v21 S16: `-W` with no possible index target used to be a silent
    // no-op. Checked here, not in the library, so library callers are
    // unaffected.
    if write_index != reed::WriteIndex::None {
        if args.out.is_none() {
            return Err(reed::Error::usage(
                "-W needs -o FILE: an index is written next to the output file, not stdout",
            ));
        }
        if !compressed {
            return Err(reed::Error::usage(
                "-W needs a BGZF output (-Oz): a plain VCF cannot be indexed",
            ));
        }
    }
    let output = {
        let mut __f06_34: RenameOutput = RenameOutput::default();
        __f06_34.path = args.out.as_deref().and_then(crate::units::output_path);
        __f06_34.compressed = compressed;
        __f06_34.level = level;
        __f06_34.command_line = command_line;
        __f06_34.no_version = args.no_version;
        __f06_34.no_command = args.no_command;
        __f06_34.write_index = (write_index != reed::WriteIndex::None).then_some(write_index);
        __f06_34
    };
    let input_file = input_path(&args.input);
    // (doc_v20 R5) refuse `-o` == input before the writer opens.
    super::common::refuse_output_eq_input(input_file.as_deref(), output.path.as_deref())?;
    let report = reed::run_rename(input_file.as_deref(), &spec, &output, &ctx)?;
    if let Some(stale) = &report.stale_index {
        eprintln!(
            "reed rename: warning: {} is stale after renaming (the CHROM/contig names \
             changed); run `reed index -f {}`",
            stale.display(),
            report
                .files
                .first()
                .map_or_else(|| "-".to_string(), |p| p.display().to_string())
        );
    }
    if args.verbosity.shows_summary() {
        let secs = started.elapsed().as_secs_f64();
        eprintln!(
            "{} records, {} contig(s), {} sample(s), {} ID(s){} in {:.1}s -> {}",
            report.n_records,
            report.n_contigs,
            report.n_samples,
            report.n_ids,
            if report.n_dup_ids > 0 {
                format!(" ({} deduplicated)", report.n_dup_ids)
            } else {
                String::new()
            },
            secs,
            if report.files.is_empty() {
                "stdout".to_string()
            } else {
                report
                    .files
                    .iter()
                    .map(|p| p.display().to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            }
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;

    /// Parses a flag vector through the real clap definitions (the filter
    /// module's `cli_from` shape).
    fn cli_from(args: &[String]) -> RenameCli {
        let mut argv = vec![
            "reed".to_string(),
            "rename".to_string(),
            "in.vcf".to_string(),
        ];
        argv.extend_from_slice(args);
        match crate::cli::Cli::try_parse_from(argv)
            .expect("invariant: flags parse")
            .command
        {
            crate::cli::Command::Rename(cli) => cli,
            _ => unreachable!("invariant: the rename subcommand was given"),
        }
    }

    /// doc_v20 R4: `-O ''` (clap accepts the empty value) is a usage error
    /// naming the accepted spellings — the parser used to `split_at(1)` the
    /// empty string and abort with exit 101.
    #[test]
    fn r4_empty_output_type_is_a_usage_error() {
        let err = run_rename_cli(cli_from(&["-O".to_string(), String::new()]))
            .expect_err("the empty -O must be refused");
        assert!(err.is_usage(), "{err}");
        assert!(err.to_string().contains("invalid -O ''"), "{err}");
    }
}
