//! Patterson f-statistics acceptance (docs/rounds/v5/05-algorithms.md §3.3).
//! The expected values are scikit-allel `admixture.py`'s on the shared
//! 3-population fixture; the parity script cross-checks them on real data
//! (`gold/popgen/run_allel_fstats.sh`).

use reed::{
    FStatTest, FStatsRequest, InvariantMode, Levels, PopgenRequest, Populations,
    WindowLayoutOptions, run_popgen,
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

/// scikit-allel `patterson_f2/f3/patterson_d` on the fixture (sums).
const ALLEL_F2_AB: f64 = 0.375;
const ALLEL_F3_C_AB: f64 = 0.291_666_666_666_666_7;
const ALLEL_F4_AB_CC: f64 = 0.0;
const ALLEL_D_AB_AC: f64 = 0.509_803_921_568_627_4;

/// Two samples per population: s0,s1 -> A; s2,s3 -> B; s4,s5 -> C.
fn pops_file() -> std::path::PathBuf {
    static PATH: std::sync::OnceLock<std::path::PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let dir = std::env::temp_dir().join(format!("reed-fstats-pops-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("invariant: temp dir");
        let path = dir.join("pops.tsv");
        std::fs::write(&path, "s0\tA\ns1\tA\ns2\tB\ns3\tB\ns4\tC\ns5\tC\n")
            .expect("invariant: pops");
        path
    })
    .clone()
}

fn request(tests: Vec<FStatTest>, block_bp: u64) -> PopgenRequest {
    {
        let mut __f06_183: PopgenRequest = PopgenRequest::default();
        __f06_183.kinds = Vec::new();
        __f06_183.populations = Populations::File(pops_file());
        __f06_183.grid = reed::WindowGrid::Bp {
            size: 1000,
            step: 1000,
        };
        __f06_183.levels = {
            let mut __f06_184: Levels = Levels::default();
            __f06_184.window = false;
            __f06_184.contig = false;
            __f06_184.genome = true;
            __f06_184
        };
        __f06_183.window_output = None;
        __f06_183.compact_window_accumulators = false;
        __f06_183.skip_empty = true;
        __f06_183.contig_lengths = std::collections::HashMap::new();
        __f06_183.layout = Some({
            let mut __f06_185: WindowLayoutOptions = WindowLayoutOptions::default();
            __f06_185.invariant = InvariantMode::VariantOnly;
            __f06_185
        });
        __f06_183.regions = Vec::new();
        __f06_183.select = reed::spec::region::SiteSelector::default();
        __f06_183.keep_samples = None;
        __f06_183.site = None;
        __f06_183.force_samples = false;
        __f06_183.sfs = None;
        __f06_183.fstats = Some({
            let mut __f06_186: FStatsRequest = FStatsRequest::default();
            __f06_186.tests = tests;
            __f06_186.block_bp = block_bp;
            __f06_186
        });
        __f06_183.ld = None;
        __f06_183
    }
}

#[test]
fn fstats_match_scikit_allel() {
    let dir = std::env::temp_dir().join(format!("reed-fstats-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let vcf = dir.join("fstats.vcf");
    std::fs::write(&vcf, VCF).expect("invariant: fixture write");
    let budget = ThreadBudget {
        threads: 2,
        mem: MemBudget::from_bytes(u64::MAX),
    };

    let tests = vec![
        FStatTest::F2 { a: 0, b: 1 },
        FStatTest::F3 { c: 2, a: 0, b: 1 },
        FStatTest::F4 {
            a: 0,
            b: 1,
            c: 2,
            d: 2,
        },
        FStatTest::Dstat {
            a: 0,
            b: 1,
            c: 0,
            d: 2,
        },
    ];
    let report = run_popgen(
        Some(&vcf),
        &request(tests, 1),
        &reed::RunContext::idle(&budget),
    )
    .expect("invariant: run");
    let fstats = report.fstats.expect("invariant: f-stats requested");
    assert_eq!(fstats.rows.len(), 4);

    let want = [ALLEL_F2_AB, ALLEL_F3_C_AB, ALLEL_F4_AB_CC, ALLEL_D_AB_AC];
    for (row, w) in fstats.rows.iter().zip(&want) {
        assert!(
            (row.estimate - w).abs() <= 1e-12 * w.abs().max(1.0),
            "{:?}: reed {} vs allel {w}",
            row.test,
            row.estimate
        );
        assert_eq!(row.n_sites, 5);
        // 1 bp blocks: one block per site (5 sites at distinct positions).
        assert_eq!(row.n_blocks, 5);
        assert!(row.se.is_finite() && row.se >= 0.0, "se {}", row.se);
        // doc_v7 D7-9: the additive statistics' estimate and se share the
        // sum scale, so estimate / se == z (the old code mixed a sum
        // estimate with a per-site-mean se).
        if !matches!(row.test, FStatTest::Dstat { .. }) && row.se > 0.0 {
            assert!(
                (row.estimate / row.se - row.z).abs() <= 1e-9 * row.z.abs().max(1.0),
                "{:?}: estimate/se {} vs z {}",
                row.test,
                row.estimate / row.se,
                row.z
            );
        }
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn fstats_are_identical_across_thread_counts() {
    let dir = std::env::temp_dir().join(format!("reed-fstats-det-{}", std::process::id()));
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
            &request(
                vec![
                    FStatTest::F2 { a: 0, b: 1 },
                    FStatTest::Dstat {
                        a: 0,
                        b: 1,
                        c: 0,
                        d: 2,
                    },
                ],
                1,
            ),
            &reed::RunContext::idle(&budget),
        )
        .expect("invariant: run");
        let rows = report.fstats.expect("invariant: f-stats").rows;
        values.push(
            rows.iter()
                .map(|r| (r.estimate, r.se, r.n_blocks))
                .collect::<Vec<_>>(),
        );
    }
    assert!(values.windows(2).all(|w| w[0] == w[1]), "{values:?}");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn f4_ratio_divides_the_two_f4_estimates() {
    let dir = std::env::temp_dir().join(format!("reed-f4ratio-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let vcf = dir.join("fstats.vcf");
    std::fs::write(&vcf, VCF).expect("invariant: fixture write");
    let budget = ThreadBudget {
        threads: 2,
        mem: MemBudget::from_bytes(u64::MAX),
    };

    // f4-ratio = Σf4(A, O; X, C) / Σf4(A, O; B, C) with A = popA, O = popB,
    // X = popC, B = popA, C = popC. The two f4 sums come from independent
    // F4 tests over the same data, so the ratio is checkable by construction.
    let ratio = run_popgen(
        Some(&vcf),
        &request(
            vec![FStatTest::F4Ratio {
                o: 1,
                a: 0,
                x: 2,
                b: 0,
                c: 2,
            }],
            1,
        ),
        &reed::RunContext::idle(&budget),
    )
    .expect("invariant: run");
    let rows = ratio.fstats.expect("invariant: f-stats").rows;
    assert_eq!(rows.len(), 1);

    let parts = run_popgen(
        Some(&vcf),
        &request(
            vec![
                FStatTest::F4 {
                    a: 0,
                    b: 1,
                    c: 2,
                    d: 2,
                },
                FStatTest::F4 {
                    a: 0,
                    b: 1,
                    c: 0,
                    d: 2,
                },
            ],
            1,
        ),
        &reed::RunContext::idle(&budget),
    )
    .expect("invariant: run");
    let sums = parts.fstats.expect("invariant: f-stats").rows;
    let want = sums[0].estimate / sums[1].estimate;
    assert!(
        (rows[0].estimate - want).abs() <= 1e-12 * want.abs().max(1.0),
        "ratio {} vs {want}",
        rows[0].estimate
    );

    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v27 V27-07/V27-05: f-statistics are genome-wide too. They need no
/// contig length, and an empty input selection still returns one NA row per
/// requested test instead of dropping the whole report.
#[test]
fn genome_wide_fstats_need_no_lengths_and_keep_empty_rows() {
    let dir = std::env::temp_dir().join(format!("reed-fstats-empty-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let vcf = dir.join("fstats.vcf");
    std::fs::write(
        &vcf,
        VCF.replace("##contig=<ID=chr1,length=100000>", "##contig=<ID=chr1>"),
    )
    .expect("invariant: fixture write");
    let budget = ThreadBudget {
        threads: 2,
        mem: MemBudget::from_bytes(u64::MAX),
    };
    let tests = vec![FStatTest::F2 { a: 0, b: 1 }];
    let report = run_popgen(
        Some(&vcf),
        &request(tests.clone(), 1),
        &reed::RunContext::idle(&budget),
    )
    .expect("invariant: no-length run");
    assert_eq!(report.fstats.expect("invariant: fstats").rows.len(), 1);

    let mut empty = request(tests, 1);
    empty.select.sites = vec![("chr2".to_string(), Some(1), Some(1))];
    let report = run_popgen(Some(&vcf), &empty, &reed::RunContext::idle(&budget))
        .expect("invariant: empty run");
    let fstats = report.fstats.expect("invariant: empty report is present");
    assert_eq!(fstats.rows.len(), 1);
    assert_eq!(fstats.rows[0].estimate, 0.0, "an empty f2 is a zero sum");
    assert!(
        !fstats.rows[0].se.is_finite(),
        "no jackknife blocks means no SE"
    );
    assert_eq!(fstats.rows[0].n_sites, 0);
    let text = reed::frontend::write_fstats(
        &dir.join("out"),
        &["A".into(), "B".into(), "C".into()],
        &fstats,
    )
    .expect("invariant: write");
    assert_eq!(text.len(), 1);
    let body = std::fs::read_to_string(dir.join("out.fstats")).expect("invariant: read");
    assert!(body.contains("f2\tA,B\t0\tNA\tNA"), "{body}");
    let _ = std::fs::remove_dir_all(&dir);
}
