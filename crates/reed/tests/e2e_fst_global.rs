//! Global (r-population) WC84 Fst acceptance on the shared fixture
//! (docs/rounds/v5/05 §3.2). The expected values are vcftools' per-site
//! WEIR_AND_COCKERHAM_FST column over three populations (6 samples,
//! 2 per population), which the parity script cross-checks on real data;
//! here they are pinned as literals.

use reed::{
    InvariantMode, Levels, PopgenRequest, Populations, StatKind, WindowLayoutOptions, run_popgen,
};
use reed::{MemBudget, ThreadBudget};

const VCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3\ts4\ts5
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/0\t0/1\t0/1\t1/1\t1/1
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/1\t0/0\t0/1\t1/1\t0/1
chr1\t3\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\t0/1\t0/1\t0/0\t0/1
chr1\t4\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\t0/1\t0/0\t0/0\t0/1\t0/0
chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/1\t0/0\t0/1\t0/1
";

/// vcftools `--weir-fst-pop` ×3 on the fixture, per site (pos → Fst).
const VCFTOOLS_PER_SITE: [(u64, f64); 5] = [
    (1, 0.75),
    (2, 0.076_923_1),
    (3, -0.090_909_1),
    (4, 0.384_615),
    (5, -0.090_909_1),
];

fn pops_file() -> std::path::PathBuf {
    static PATH: std::sync::OnceLock<std::path::PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let dir = std::env::temp_dir().join(format!("reed-fstg-pops-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("invariant: temp dir");
        let path = dir.join("pops.tsv");
        std::fs::write(&path, "s0\tA\ns1\tA\ns2\tB\ns3\tB\ns4\tC\ns5\tC\n")
            .expect("invariant: pops");
        path
    })
    .clone()
}

/// Two populations over s0..s3; s4 and s5 belong to no group.
fn pops_two_file() -> std::path::PathBuf {
    static PATH: std::sync::OnceLock<std::path::PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let dir = std::env::temp_dir().join(format!("reed-fstg-2pop-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("invariant: temp dir");
        let path = dir.join("pops.tsv");
        std::fs::write(&path, "s0\tA\ns1\tA\ns2\tB\ns3\tB\n").expect("invariant: pops");
        path
    })
    .clone()
}

fn request(window: u64, levels: Levels) -> PopgenRequest {
    {
        let mut __f06_187: PopgenRequest = PopgenRequest::default();
        __f06_187.kinds = vec![StatKind::FstGlobal];
        __f06_187.populations = Populations::File(pops_file());
        __f06_187.grid = reed::WindowGrid::Bp {
            size: window,
            step: window,
        };
        __f06_187.levels = levels;
        __f06_187.window_output = None;
        __f06_187.compact_window_accumulators = false;
        __f06_187.skip_empty = true;
        __f06_187.contig_lengths = std::collections::HashMap::new();
        __f06_187.layout = Some({
            let mut __f06_188: WindowLayoutOptions = WindowLayoutOptions::default();
            __f06_188.invariant = InvariantMode::VariantOnly;
            __f06_188
        });
        __f06_187.regions = Vec::new();
        __f06_187.select = reed::spec::region::SiteSelector::default();
        __f06_187.keep_samples = None;
        __f06_187.site = None;
        __f06_187.force_samples = false;
        __f06_187.sfs = None;
        __f06_187.fstats = None;
        __f06_187.ld = None;
        __f06_187
    }
}

#[test]
fn global_fst_matches_vcftools_per_site_and_genome_wide() {
    let dir = std::env::temp_dir().join(format!("reed-fstg-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let vcf = dir.join("fstats.vcf");
    std::fs::write(&vcf, VCF).expect("invariant: fixture write");
    let budget = ThreadBudget {
        threads: 2,
        mem: MemBudget::from_bytes(u64::MAX),
    };

    // Per-site windows (size 1): one value per site.
    let report = run_popgen(
        Some(&vcf),
        &request(1, {
            let mut __f06_189: Levels = Levels::default();
            __f06_189.window = true;
            __f06_189.contig = false;
            __f06_189.genome = false;
            __f06_189
        }),
        &reed::RunContext::idle(&budget),
    )
    .expect("invariant: run");
    assert_eq!(report.windows.len(), 5);
    for (row, (pos, want)) in report.windows.iter().zip(&VCFTOOLS_PER_SITE) {
        assert_eq!(row.start1, *pos);
        let value = row.accs[0]
            .value(&StatKind::FstGlobal, 1)
            .expect("invariant: window has sites");
        assert!(
            (value - want).abs() <= 1e-6 * want.abs().max(1.0),
            "pos {pos}: reed {value} vs vcftools {want}"
        );
    }

    // Genome-wide: the Σa/Σ(a+b+c) over all sites (vcftools' weighted Fst).
    let report = run_popgen(
        Some(&vcf),
        &request(100_000, {
            let mut __f06_190: Levels = Levels::default();
            __f06_190.window = false;
            __f06_190.contig = false;
            __f06_190.genome = true;
            __f06_190
        }),
        &reed::RunContext::idle(&budget),
    )
    .expect("invariant: run");
    let value = report
        .windows
        .first()
        .and_then(|row| row.accs[0].value(&StatKind::FstGlobal, 100_000))
        .expect("invariant: genome row");
    assert!(
        (value - 0.25).abs() <= 1e-12,
        "genome Fst {value} vs vcftools 0.25"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn hudson_has_no_global_form() {
    // The CLI rejects `--fst hudson --fst-global`; the accumulator itself is
    // WC84-only, so a two-group request still builds (r = 2 WC84 is the
    // pairwise estimator).
    let dir = std::env::temp_dir().join(format!("reed-fstg-hud-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let vcf = dir.join("fstats.vcf");
    std::fs::write(&vcf, VCF).expect("invariant: fixture write");
    let budget = ThreadBudget {
        threads: 2,
        mem: MemBudget::from_bytes(u64::MAX),
    };

    let mut two = request(1, {
        let mut __f06_191: Levels = Levels::default();
        __f06_191.window = true;
        __f06_191.contig = false;
        __f06_191.genome = false;
        __f06_191
    });
    two.populations = Populations::File(pops_two_file());
    let report =
        run_popgen(Some(&vcf), &two, &reed::RunContext::idle(&budget)).expect("invariant: run");
    // Two populations: the global value equals the pairwise WC84 value.
    let global = report.windows[0].accs[0]
        .value(&StatKind::FstGlobal, 1)
        .expect("invariant: window has sites");
    let pairwise = run_popgen(
        Some(&vcf),
        &{
            let mut __f06_192: PopgenRequest = (request(1, {
                let mut __f06_1: Levels = Levels::default();
                __f06_1.window = true;
                __f06_1.contig = false;
                __f06_1.genome = false;
                __f06_1
            }))
            .clone();
            __f06_192.kinds = vec![StatKind::Fst {
                a: 0,
                b: 1,
                kind: reed::FstKind::WeirCockerham84,
            }];
            __f06_192.populations = Populations::File({
                let dir =
                    std::env::temp_dir().join(format!("reed-fstg-2pop-{}", std::process::id()));
                std::fs::create_dir_all(&dir).expect("invariant: temp dir");
                let path = dir.join("pops.tsv");
                std::fs::write(&path, "s0\tA\ns1\tA\ns2\tB\ns3\tB\n").expect("invariant: pops");
                path
            });
            __f06_192.grid = reed::WindowGrid::Bp { size: 1, step: 1 };
            __f06_192.levels = {
                let mut __f06_193: Levels = Levels::default();
                __f06_193.window = true;
                __f06_193.contig = false;
                __f06_193.genome = false;
                __f06_193
            };
            __f06_192
        },
        &reed::RunContext::idle(&budget),
    )
    .expect("invariant: run");
    let pairwise_value = pairwise.windows[0].accs[0]
        .value(
            &StatKind::Fst {
                a: 0,
                b: 1,
                kind: reed::FstKind::WeirCockerham84,
            },
            1,
        )
        .expect("invariant: window has sites");
    assert!(
        (global - pairwise_value).abs() <= 1e-12,
        "two-population global {global} != pairwise {pairwise_value}"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn global_fst_is_identical_across_thread_counts() {
    let dir = std::env::temp_dir().join(format!("reed-fstg-det-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let vcf = dir.join("fstats.vcf");
    std::fs::write(&vcf, VCF).expect("invariant: fixture write");

    let mut values = Vec::new();
    for threads in [1_usize, 3, 7] {
        let budget = ThreadBudget {
            threads,
            mem: MemBudget::from_bytes(u64::MAX),
        };
        let report = run_popgen(
            Some(&vcf),
            &request(1, {
                let mut __f06_194: Levels = Levels::default();
                __f06_194.window = true;
                __f06_194.contig = false;
                __f06_194.genome = false;
                __f06_194
            }),
            &reed::RunContext::idle(&budget),
        )
        .expect("invariant: run");
        values.push(
            report
                .windows
                .iter()
                .map(|row| row.accs[0].value(&StatKind::FstGlobal, 1).expect("sites"))
                .collect::<Vec<_>>(),
        );
    }
    assert!(values.windows(2).all(|w| w[0] == w[1]), "{values:?}");

    let _ = std::fs::remove_dir_all(&dir);
}
