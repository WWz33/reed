//! The facade's public-surface contract (doc_v11): what a crate that depends
//! on `reed` **alone** can reach, and how the API behaves at its defaults.
//!
//! This file is the compile-time gate for the v11 round. It imports only
//! `reed` (plus the test-only `reed_engine`/`reed_stats`/`reed_io` for
//! fixtures), so a name that disappears from the facade fails the build here
//! instead of only failing downstream users.

use std::fmt::Write as _;
use std::io::Write;

use reed::{
    FilterReport, PopgenReport, PopgenRequest, Populations, StatsOutcome, StatsReportRequest,
    assign_groups_in_memory, default_kinds, run_popgen, run_stats,
};

// ---- A11-6: the four drivers and their reports live at the root ----
fn _drivers_and_reports_are_at_the_root(
    _: fn(
        Option<&std::path::Path>,
        &reed::spec::FilterSpec,
        &reed::FilterOptions,
    ) -> Result<FilterReport, reed::Error>,
    _: fn(
        Option<&std::path::Path>,
        &PopgenRequest,
        &reed::ThreadBudget,
    ) -> Result<PopgenReport, reed::Error>,
    _: fn(
        Option<&std::path::Path>,
        &StatsReportRequest,
        &reed::ThreadBudget,
    ) -> Result<StatsOutcome, reed::Error>,
    _: fn(
        &std::path::Path,
        reed::WriteIndex,
        Option<&std::path::Path>,
        usize,
    ) -> Result<reed::IndexOutcome, reed::Error>,
) {
}

// ---- A11-5: `Error` is sealed; classification goes through `kind()` ----
fn _error_is_classified_not_matched(e: &reed::Error) -> reed::ErrorKind {
    // No `match e { reed::Error::Io(..) => .. }` is possible: the variants
    // are private. `Display` + `kind()` + `source()` are the surface.
    let _ = e.to_string();
    let _ = std::error::Error::source(e);
    e.kind()
}

/// A BGZF fixture writer using only the facade's re-exported helpers.
fn bgzf(text: &str) -> Vec<u8> {
    let mut deflater = reed::frontend::Deflater::new(6).expect("invariant: level 6");
    let mut out = Vec::new();
    for block in text.as_bytes().chunks(64) {
        deflater
            .deflate_block(block, &mut out)
            .expect("invariant: block fits");
    }
    out.extend_from_slice(&reed::frontend::EOF_BLOCK);
    out
}

const TEXT: &str = "\
##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
chr1\t50\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t1/1
chr1\t250\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1
";

fn fixture(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("reed-api-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join(name);
    let mut file = std::fs::File::create(&path).expect("invariant: fixture file");
    file.write_all(&bgzf(TEXT)).expect("invariant: write");
    path
}

fn budget() -> reed::ThreadBudget {
    reed::ThreadBudget {
        threads: 2,
        mem: reed::MemBudget::from_bytes(u64::MAX),
    }
}

/// A11-1: a request built from `PopgenRequest::default()` still emits its
/// window rows — the default `Levels` is the window level, not all-false.
#[test]
fn default_request_emits_window_rows() {
    let vcf = fixture("default.vcf.gz");
    let request = {
        let mut __f06_37: PopgenRequest = PopgenRequest::default();
        __f06_37.kinds = vec![reed::StatKind::Pi {
            group: 0,
            per_bp: false,
        }];
        __f06_37.populations = Populations::All;
        __f06_37.grid = reed::WindowGrid::Bp {
            size: 100,
            step: 100,
        };
        __f06_37
    };
    assert_eq!(
        request.levels,
        {
            let mut __f06_38: reed::Levels = reed::Levels::default();
            __f06_38.window = true;
            __f06_38.contig = false;
            __f06_38.genome = false;
            __f06_38
        },
        "the derived Default must be the window level"
    );
    let report = run_popgen(Some(&vcf), &request, &reed::RunContext::idle(&budget()))
        .expect("invariant: run");
    assert!(
        !report.windows.is_empty(),
        "a default request must emit window rows, got {}",
        report.windows.len()
    );
}

/// A11-2: the README "Library use" example, verbatim in spirit — the request
/// is borrowed by `run_popgen` and still usable afterwards.
#[test]
fn readme_library_example_compiles_and_runs() {
    let vcf = fixture("readme.vcf.gz");
    let request = {
        let mut __f06_39: PopgenRequest = PopgenRequest::default();
        __f06_39.kinds = vec![reed::StatKind::Pi {
            group: 0,
            per_bp: false,
        }];
        __f06_39.populations = Populations::All;
        __f06_39.grid = reed::WindowGrid::Bp {
            size: 100,
            step: 100,
        };
        __f06_39
    };
    let report = run_popgen(
        Some(vcf.as_path()),
        &request,
        &reed::RunContext::idle(&budget()),
    )
    .expect("invariant: run");
    // The borrow survives the call: this line is the A11-2 regression.
    let tsv = reed::render_tsv(&report.windows, &request.kinds, false);
    assert!(tsv.starts_with("contig\tstart\tend"));
    assert!(tsv.lines().count() > 1, "expected data rows:\n{tsv}");
}

/// A11-3: `to_args` reports "no flag spelling" as a usage error instead of
/// panicking, so it composes with the crate's own kind builders.
#[test]
fn to_args_errors_instead_of_panicking_on_unrenderable_kinds() {
    let names = vec!["A".to_string(), "B".to_string()];
    let request = {
        let mut __f06_40: PopgenRequest = PopgenRequest::default();
        __f06_40.kinds = default_kinds(2);
        __f06_40.populations = Populations::All;
        __f06_40.grid = reed::WindowGrid::Bp {
            size: 100,
            step: 100,
        };
        __f06_40
    };
    let err = request
        .to_args(&names)
        .expect_err("default_kinds carries per-bp and SFS kinds: no flag spelling");
    assert_eq!(err.kind(), reed::ErrorKind::Usage, "{err}");

    // The windowed form still renders.
    let windowed = {
        let mut __f06_41: PopgenRequest = PopgenRequest::default();
        __f06_41.kinds = reed::window_kinds(2, true, false, false, false, None, None);
        __f06_41.populations = Populations::All;
        __f06_41.grid = reed::WindowGrid::Bp {
            size: 100,
            step: 100,
        };
        __f06_41
    };
    let args = windowed.to_args(&names).expect("invariant: windowed form");
    assert!(args.contains(&"--pi".to_string()), "{args:?}");
}

/// A11-4: every facade constructor's error folds into `reed::Error`.
#[test]
fn facade_errors_converge_on_reed_error() {
    let levels = reed::Levels::parse("nope").expect_err("invariant: unknown level");
    assert_eq!(levels.kind(), reed::ErrorKind::Usage);
    let af = reed::spec::AfKind::parse("nope").expect_err("invariant: unknown af type");
    let as_reed: reed::Error = af.into();
    assert_eq!(as_reed.kind(), reed::ErrorKind::Usage);
    let gt = reed::spec::GtClassRule::parse("nope").expect_err("invariant: unknown class");
    let as_reed: reed::Error = gt.into();
    assert_eq!(as_reed.kind(), reed::ErrorKind::Usage);
}

/// A11-7: a summary-only request is not "empty".
#[test]
fn summary_only_report_request_is_not_empty() {
    let request = {
        let mut __f06_42: StatsReportRequest = StatsReportRequest::default();
        __f06_42.summary = true;
        __f06_42
    };
    assert!(!request.is_empty());
    assert!(StatsReportRequest::default().is_empty());
}

/// A11-11: the in-memory assignment agrees with the file form byte for byte.
#[test]
fn in_memory_assignment_matches_the_file_form() {
    let vcf = fixture("assign.vcf.gz");
    let pairs = vec![
        ("s0".to_string(), "pop1".to_string()),
        ("s1".to_string(), "pop2".to_string()),
    ];
    let (masks, names) = assign_groups_in_memory(&pairs, &["s0".into(), "s1".into()], false)
        .expect("invariant: assignment");
    assert_eq!(names, ["pop1", "pop2"]);
    assert_eq!(masks, [Some(0), Some(1)]);

    let from_memory = {
        let mut __f06_43: PopgenRequest = PopgenRequest::default();
        __f06_43.kinds = vec![reed::StatKind::Pi {
            group: 0,
            per_bp: false,
        }];
        __f06_43.populations = Populations::Assignment(pairs);
        __f06_43.grid = reed::WindowGrid::Bp {
            size: 100,
            step: 100,
        };
        __f06_43
    };
    let dir = vcf.parent().expect("invariant: dir");
    let pops = dir.join("pops.tsv");
    std::fs::write(&pops, "s0\tpop1\ns1\tpop2\n").expect("invariant: pops");
    let from_file = {
        let mut __f06_44: PopgenRequest = (from_memory.clone()).clone();
        __f06_44.populations = Populations::File(pops);
        __f06_44
    };
    let a = run_popgen(Some(&vcf), &from_memory, &reed::RunContext::idle(&budget()))
        .expect("invariant: memory run");
    let b = run_popgen(Some(&vcf), &from_file, &reed::RunContext::idle(&budget()))
        .expect("invariant: file run");
    let kinds = from_memory.kinds.clone();
    assert_eq!(
        reed::render_tsv(&a.windows, &kinds, false),
        reed::render_tsv(&b.windows, &kinds, false),
        "in-memory and file assignments must produce the same table"
    );
}

/// A11-6: `run_stats` is reachable from the root and returns its report.
#[test]
fn run_reports_is_reachable_from_the_root() {
    let vcf = fixture("reports.vcf.gz");
    let prefix = vcf.parent().expect("invariant: dir").join("out");
    let request = {
        let mut __f06_45: StatsReportRequest = StatsReportRequest::default();
        __f06_45.freq = true;
        __f06_45.prefix = prefix;
        __f06_45
    };
    let outcome = run_stats(Some(&vcf), &request, &reed::RunContext::idle(&budget()))
        .expect("invariant: reports");
    assert_eq!(outcome.n_records, 2);
    assert_eq!(outcome.files.len(), 1);
}

/// P2-1: `run_filter_opened` accepts an already-opened input, so a caller
/// that owns the open (and any replayed capability) can drive the filter the
/// same way as the other `_opened` drivers. A region request cannot be
/// applied after the fact and is refused.
#[test]
fn run_filter_opened_drives_an_opened_input() {
    let vcf = fixture("filter_opened.vcf.gz");
    let out = vcf.parent().expect("invariant: dir").join("filtered.vcf");
    let opened = reed::open_regions(Some(&vcf), &[]).expect("invariant: open");
    let opts = {
        let mut __f06_46: reed::FilterOptions = reed::FilterOptions::default();
        __f06_46.output = Some(out.clone());
        __f06_46
    };
    let budget = budget();
    let ctx = reed::RunContext::idle(&budget);
    let report = reed::run_filter_opened(opened, &reed::spec::FilterSpec::default(), &opts, &ctx)
        .expect("invariant: opened filter");
    assert_eq!(report.n_input_records, 2);
    assert!(out.exists(), "the filtered output must be written");

    // The same input with a region spec is a usage error: the opener already
    // fixed the seek list.
    let opened = reed::open_regions(Some(&vcf), &[]).expect("invariant: open");
    let mut spec = reed::spec::FilterSpec::default();
    spec.targets.indexed.push("chr1:1-100".to_string());
    let err = reed::run_filter_opened(opened, &spec, &opts, &ctx)
        .expect_err("a region spec cannot be applied by the opened entry");
    assert_eq!(err.kind(), reed::ErrorKind::Usage, "{err}");
}

/// P1-5: the bootstrap path lives in the facade, not only in the CLI. Drive
/// `run_distance` directly and check the report carries the support vector,
/// that the same seed reproduces it, and that the `.nwk` file was written.
#[test]
fn run_distance_bootstrap_is_usable_from_the_library() {
    let mut text = String::from(
        "##fileformat=VCFv4.3
##contig=<ID=chr1,length=100000>
\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..5 {
        write!(text, "\ts{i}").expect("invariant: writing to a String");
    }
    text.push('\n');
    // 12 variable sites; a cyclic 0/0,0/1,1/1 pattern keeps every pair
    // informative and every resample non-degenerate.
    for site in 0..12_u32 {
        write!(text, "chr1\t{}\t.\tA\tG\t50\tPASS\t.\tGT", site + 1)
            .expect("invariant: writing to a String");
        for sample in 0..5_u32 {
            let gt = match (site + sample) % 3 {
                0 => "0/0",
                1 => "0/1",
                _ => "1/1",
            };
            text.push('\t');
            text.push_str(gt);
        }
        text.push('\n');
    }
    let dir = std::env::temp_dir().join(format!("reed-api-boot-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let vcf = dir.join("boot.vcf.gz");
    std::fs::write(&vcf, bgzf(&text)).expect("invariant: fixture");

    let run = |prefix: &str| {
        let request = {
            let mut __f06_47: reed::DistanceRequest = reed::DistanceRequest::default();
            __f06_47.kind = reed::DistanceKind::OneMinusIbs;
            __f06_47.tree = Some(reed::TreeMethod::Upgma);
            __f06_47.bootstrap = Some(8);
            __f06_47.bootstrap_seed = 7;
            __f06_47.prefix = prefix.to_string();
            __f06_47
        };
        let budget = budget();
        let ctx = reed::RunContext::idle(&budget);
        reed::run_distance(Some(&vcf), &request, &ctx).expect("invariant: bootstrapped tree")
    };
    let first = run(&dir.join("a").to_string_lossy());
    assert_eq!(first.n_samples, 5);
    assert_eq!(first.n_sites, 12);
    let support = first
        .bootstrap_support
        .as_ref()
        .expect("bootstrap must populate the report");
    assert!(!support.is_empty(), "the tree has internal nodes");
    assert!(
        support
            .iter()
            .all(|v| v.is_nan() || (0.0..=100.0).contains(v)),
        "support must be a percentage: {support:?}"
    );
    let nwk = first
        .files
        .iter()
        .find(|p| p.extension().and_then(|e| e.to_str()) == Some("nwk"))
        .expect("the tree run writes PREFIX.nwk");
    let newick = std::fs::read_to_string(nwk).expect("invariant: newick");
    assert!(
        newick.contains('(') && newick.trim_end().ends_with(';'),
        "{newick}"
    );

    // The same seed must reproduce the support vector exactly (the bootstrap
    // sub-streams are seeded from `bootstrap_seed`).
    let second = run(&dir.join("b").to_string_lossy());
    assert_eq!(
        first.bootstrap_support, second.bootstrap_support,
        "the bootstrap must be reproducible for a fixed seed"
    );
}

// ---- doc_v26 V26-10: no third-party header type in the facade surface ----
//
// `HeaderFacts` used to expose `noodles::vcf::Header` as a public field. This
// gate is the proof that the boundary holds: the header is an opaque value
// whose operations are reed's, so a noodles upgrade cannot break a downstream
// user of `reed`. The function below compiles only if `HeaderFacts.header`
// names a `reed` type and no noodles type is reachable through it.
#[allow(dead_code, clippy::unimplemented)]
fn _header_is_opaque() {
    // `HeaderFacts` is reachable and its field has reed's type.
    let facts: reed::HeaderFacts = unreachable_header_fixture();
    let header: &reed::VcfHeader = &facts.header;
    let _ = header.n_samples();
    let _ = header.sample_names();
    let _ = header.contig_names();
    let _ = header.contig_lengths();
    let _ = header.info_keys();
    let _ = header.format_keys();
    // The operations a command performs are on the opaque value.
    let pruned = header.with_samples_pruned(&[true]);
    let added = pruned.with_info_definitions(&[reed::InfoDefinition {
        id: "AC",
        number: reed::InfoNumber::A,
        ty: reed::InfoType::Integer,
        description: "d",
    }]);
    let _ = added.with_pass_filter();
    let _ = added.to_text();
    let _: Result<Vec<u8>, reed::Error> = added.to_bcf_file_header().map_err(reed::Error::from);
    // A `noodles::vcf::Header` would not satisfy these calls, and no noodles
    // path is exported: the facade's `header` module is the whole surface.
    let _: fn(&reed::VcfHeader) -> reed::TagTable = reed::frontend::tag_table;
}

/// A `HeaderFacts` value for the compile gate above (never called: the gate
/// only has to type-check).
#[allow(dead_code)]
fn unreachable_header_fixture() -> reed::HeaderFacts {
    let text = b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n";
    reed::HeaderFacts::parse(text).expect("invariant: valid header")
}
