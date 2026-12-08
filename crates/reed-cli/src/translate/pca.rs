//! `reed pca` flag translation (doc_v16 §P2): every flag maps onto
//! [`reed::PcaRequest`]; the driver owns the semantics.

use reed::PcaRequest;
use reed::ThreadBudget;

use crate::cli::PcaCli;

use super::common::parse_sample_keep;

/// Runs `reed pca`.
///
/// # Errors
///
/// Usage errors from the flag parsers, and whatever the driver reports.
pub(crate) fn run_pca_cli(args: PcaCli) -> Result<(), reed::Error> {
    // doc_v21 S34: pca had no --verbosity, so scripts could not silence it.
    args.verbosity.init_tracing();
    let Some(prefix) = args.output.as_deref() else {
        return Err(reed::Error::usage(
            "-o PREFIX is required: PCA writes PREFIX.eigenvec, PREFIX.eigenval and PREFIX.pve",
        ));
    };
    // doc_v21 S19 / doc_v23 V23-21: `-o -` created `-.eigenvec` and exited 0;
    // an empty prefix created `.eigenvec`. Both are refused up front.
    super::common::require_output_prefix(prefix, "reed pca")?;
    if args.pcs == 0 {
        return Err(reed::Error::usage("--pcs must be at least 1"));
    }

    // Open once so stdin streams, and to resolve the sample names for the
    // subset flags before the run starts (cli.md §0.7).
    let path = crate::units::input_path(&args.input);
    let opened = reed::open_regions(path.as_deref(), &[])?;
    let sample_names = opened.facts().sample_names.clone();
    let keep = parse_sample_keep(&args.samples, &sample_names).map_err(reed::Error::usage)?;

    let stand = reed::Stand::parse(&args.stand).map_err(reed::Error::usage)?;
    let missing = reed::MissingPolicy::parse(&args.missing).map_err(reed::Error::usage)?;
    let solver = reed::PcaSolver::parse(&args.solver).map_err(reed::Error::usage)?;
    let budget = ThreadBudget::from_cli(args.threads, args.memory);
    let abort = reed::abort_for(&budget);
    let ctx = reed::RunContext::new(&budget, &abort.signal);

    // `--dapc` turns the run into a discriminant analysis on the components.
    if args.dapc {
        let Some(pop) = args.pop else {
            return Err(reed::Error::usage("--dapc needs --pop FILE"));
        };
        let xval = if args.xval {
            let n_pca = match &args.xval_pca {
                Some(list) => Some(
                    list.split(',')
                        .map(|v| {
                            v.trim().parse::<usize>().map_err(|_| {
                                reed::Error::usage(format!(
                                    "--xval-pca {v:?} is not a component count"
                                ))
                            })
                        })
                        .collect::<Result<Vec<_>, _>>()?,
                ),
                None => None,
            };
            // doc_v21 S18: `--xval-rep 0` used to emit an all-zero table and a
            // fabricated best n_pca. The library rejects it too; this is the
            // usage-class message.
            if args.xval_rep == 0 {
                return Err(reed::Error::usage("--xval-rep must be at least 1"));
            }
            Some({
                let mut __f06_16: reed::XvalRequest = reed::XvalRequest::default();
                __f06_16.n_rep = args.xval_rep;
                __f06_16.training_set = args.xval_training;
                __f06_16.result =
                    reed::XvalResultMode::parse(&args.xval_result).map_err(reed::Error::usage)?;
                __f06_16.seed = args.xval_seed;
                __f06_16.n_pca = n_pca;
                __f06_16
            })
        } else {
            None
        };
        let request = {
            let mut __f06_17: reed::DapcRequest = reed::DapcRequest::default();
            __f06_17.n_pca = Some(args.pcs);
            __f06_17.n_da = args.n_da;
            __f06_17.populations = pop;
            __f06_17.stand = stand;
            __f06_17.missing = missing;
            __f06_17.solver = solver;
            __f06_17.prefix = prefix.to_string();
            __f06_17.keep_samples = keep;
            __f06_17.force_samples = args.force_samples;
            __f06_17.xval = xval;
            __f06_17
        };
        let report = reed::run_dapc_opened(opened, &request, &ctx)?;
        if args.verbosity.shows_summary() {
            eprintln!(
                "reed pca --dapc: {} samples, {} sites, {} groups, \
             n_pca={}, n_da={}, var={:.4} ({:.2}s)",
                report.n_samples,
                report.n_sites,
                report.n_groups,
                report.n_pca,
                report.n_da,
                report.var,
                report.elapsed.as_secs_f64()
            );
        }
        if let Some(xv) = &report.xval
            && args.verbosity.shows_summary()
        {
            eprintln!(
                "reed pca --dapc --xval: best n_pca={} (mean success {:.4}), \
                 highest mean success at n_pca={}, random chance {:.4}",
                xv.best_n_pca,
                xv.candidates
                    .iter()
                    .find(|(n, _)| *n == xv.best_n_pca)
                    .map_or(f64::NAN, |&(_, s)| s),
                xv.best_mean_success_n_pca,
                xv.random_chance
            );
            // `--xval` selects n_pca itself; say so when it overrode a
            // different `--pcs`, or the flag looks broken.
            if xv.best_n_pca != args.pcs {
                eprintln!(
                    "  note: --pcs {} was overridden by the cross-validated choice ({})",
                    args.pcs, xv.best_n_pca
                );
            }
        }
        return Ok(());
    }

    let request = {
        let mut __f06_18: PcaRequest = PcaRequest::default();
        __f06_18.pcs = args.pcs;
        __f06_18.stand = stand;
        __f06_18.missing = missing;
        __f06_18.solver = solver;
        __f06_18.prefix = prefix.to_string();
        __f06_18.keep_samples = keep;
        __f06_18
    };

    let report = reed::run_pca_opened(opened, &request, &ctx)?;
    if args.verbosity.shows_summary() {
        eprintln!(
            "reed pca: {} samples, {} sites, {} PCs, solver={} ({:.2}s)",
            report.n_samples,
            report.n_sites,
            report.n_pcs,
            report.solver,
            report.elapsed.as_secs_f64()
        );
    }
    Ok(())
}
