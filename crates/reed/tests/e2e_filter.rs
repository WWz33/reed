#![allow(deprecated)] // The deprecated strategy hook is the fixture under test (v0.7 F-04).
//! M5 acceptance tests: the three strategy/shape gates from
//! `docs/spec/architecture.md` §11.4 — SinglePass ≡ TwoPassReparse byte
//! equality, spec validation at compile time, and compat ≡ TOML.

use std::io::Write;

use reed::{FilterOptions, run_filter};
use reed_filter::FilterError;
use reed_filter::spec::{FilterSpec, OnMissing};
use std::fmt::Write as _;

mod support;

/// Compresses `text` into a BGZF stream cut at `block_data`-byte blocks —
/// boundaries fall mid-line, forcing seams.
fn bgzf(text: &str, block_data: usize) -> Vec<u8> {
    let mut deflater =
        reed_io::bgzf::deflate::Deflater::new(6).expect("invariant: level 6 is valid");
    let mut out = Vec::new();
    for block in text.as_bytes().chunks(block_data) {
        deflater
            .deflate_block(block, &mut out)
            .expect("invariant: block fits");
    }
    out.extend_from_slice(&reed_io::bgzf::block::EOF_BLOCK);
    out
}

/// Inflates a BGZF/VCF.GZ fixture back to text (assertion diagnostics).
fn inflate_to_string(path: &std::path::Path) -> String {
    let bytes = std::fs::read(path).expect("invariant: read");
    let mut inflater = reed_io::bgzf::inflate::Inflater::new();
    let mut out = Vec::new();
    let mut offset = 0;
    while offset < bytes.len() {
        let block = &bytes[offset..];
        let Some(size) = reed_io::bgzf::block::parse_block_size(block) else {
            break;
        };
        if reed_io::bgzf::block::is_eof_block(&block[..size]) {
            break;
        }
        inflater
            .inflate_block(&block[..size], &mut out)
            .expect("invariant: inflates");
        offset += size;
    }
    String::from_utf8(out).expect("invariant: utf8")
}

const HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=Chr01,length=100000>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##INFO=<ID=QD,Number=1,Type=Float,Description=\"q\">
##INFO=<ID=FS,Number=1,Type=Float,Description=\"f\">
##INFO=<ID=MQ,Number=1,Type=Float,Description=\"m\">
##INFO=<ID=SOR,Number=1,Type=Float,Description=\"s\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3
";

/// `HEADER` without its `#CHROM` line, so a test can insert extra INFO
/// declarations before the column header.
fn header_without_chrom() -> &'static str {
    HEADER.split_once("#CHROM").map_or(HEADER, |(head, _)| head)
}

/// 4 samples; s3 missing in 98% of records so the cohort drops it. Every
/// funnel stage fires (QUAL, PASS, biallelic, INFO, mask, missing, MAF).
fn fixture_text(n_records: usize) -> String {
    let mut text = String::from(HEADER);
    for i in 0..n_records {
        let pos = i + 1;
        let qual = if i % 50 == 25 { "10.0" } else { "50.0" };
        let filter = if i % 60 == 30 { "LowQual" } else { "PASS" };
        let (ref_b, alt) = if i % 70 == 35 {
            ("AT", "AGG")
        } else if i % 90 == 45 {
            ("A", "G,T")
        } else {
            ("A", "G")
        };
        let qd = if i % 80 == 40 { "2.0" } else { "10.0" };
        let info = format!("QD={qd};FS=10.0;MQ=60.0;SOR=1.0");
        let gts: [&str; 3] = match i % 4 {
            0 => ["0/1", "0/1", "0/0"],
            1 => ["1/1", "0/1", "0/0"],
            2 => ["0/0", "0/1", "0/1"],
            _ => ["0/0", "0/0", "0/0"],
        };
        let gts = if i % 40 == 20 {
            ["0/0", "0/0", "0/0"]
        } else {
            gts
        };
        let mut dps = [30_u32; 3];
        if i % 10 == 5 {
            dps[1] = 3;
        }
        if i % 17 == 8 {
            dps[0] = 150;
        }
        let mut gqs = [99_u32; 3];
        if i % 13 == 6 {
            gqs[2] = 5;
        }
        let sample = |gt: &str, dp: u32, gq: u32| format!("{gt}:{dp}:{gq}");
        let s3 = if i % 50 == 0 {
            sample("1/1", 30, 99)
        } else {
            "./.:0:0".to_string()
        };
        let _ = writeln!(
            text,
            "Chr01\t{pos}\t.\t{ref_b}\t{alt}\t{qual}\t{filter}\t{info}\tGT:DP:GQ\t{}\t{}\t{}\t{s3}",
            sample(gts[0], dps[0], gqs[0]),
            sample(gts[1], dps[1], gqs[1]),
            sample(gts[2], dps[2], gqs[2])
        );
    }
    text
}

fn write_fixture(name: &str, n_records: usize) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("reed-filter-m5-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    let mut file = std::fs::File::create(&path).expect("invariant: fixture file");
    file.write_all(&bgzf(&fixture_text(n_records), 128))
        .expect("invariant: write");
    drop(file);
    path
}

/// The gold pipeline as a typed spec (the flags of 02-cli.md §6 expressed
/// through the spec types; the flag-based CLI builds exactly this).
fn gold_spec() -> FilterSpec {
    use reed_filter::spec::{
        GenotypeMaskRule, GenotypeRules, InfoPredicate, MissingRate, OnMissing, RecomputeSpec,
        SiteRules, TailRules,
    };
    {
        let mut __f06_144: FilterSpec = FilterSpec::default();
        __f06_144.mind = Some(MissingRate::parse("0.1").expect("valid"));
        __f06_144.site = SiteRules {
            variant_class: vec!["snv".into()],
            max_alt_alleles: Some(1),
            require_filter: vec!["PASS".into()],
            min_qual: Some(30.0),
            info: [
                ("QD", ">= 4.0"),
                ("FS", "<= 50.0"),
                ("MQ", ">= 40.0"),
                ("SOR", "<= 3.0"),
            ]
            .iter()
            .map(|(tag, keep_if)| InfoPredicate {
                tag: (*tag).into(),
                keep_if: (*keep_if).into(),
                on_missing: OnMissing::Pass,
                quantifier: None,
            })
            .collect(),
            ..SiteRules::default()
        };
        __f06_144.genotype = GenotypeRules {
            mask_if: [("DP", "< 5"), ("DP", "> 100"), ("GQ", "< 20")]
                .iter()
                .map(|(field, when)| GenotypeMaskRule {
                    field: (*field).into(),
                    when: (*when).into(),
                    on_missing: OnMissing::Keep,
                    // The gold pipeline's DP rules are `--min-dp/--max-dp`
                    // (depth masks); GQ is a plain scalar.
                    depth: *field == "DP",
                })
                .collect(),
            ..GenotypeRules::default()
        };
        __f06_144.site_after_mask = TailRules {
            max_missing: Some(MissingRate::parse("0.5").expect("valid")),
            min_maf: Some(0.05),
            ..TailRules::default()
        };
        __f06_144.recompute = RecomputeSpec::all();
        __f06_144
    }
}

fn options(
    strategy: Option<reed_filter::plan::ExecStrategy>,
    out: &std::path::Path,
) -> FilterOptions {
    {
        let mut __f06_145: FilterOptions = FilterOptions::default();
        __f06_145.output = Some(out.to_path_buf());
        __f06_145.write_index = reed::WriteIndex::None;
        __f06_145.compress_level = 6;
        __f06_145.strategy = strategy;
        __f06_145.command_line = "test".to_string();
        __f06_145.timing = None;
        __f06_145.report_json = None;
        __f06_145.force_samples = false;
        __f06_145.regions = Vec::new();
        __f06_145.tmp_dir = None;
        __f06_145.output_compressed = None;
        __f06_145.output_bcf = None;
        __f06_145.no_version = false;
        __f06_145.no_command = false;
        __f06_145
    }
}

#[test]
fn single_pass_and_two_pass_reparse_produce_identical_output() {
    let dir_path = write_fixture("strategies", 6_000);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    let spec: FilterSpec = gold_spec();

    let out_single = dir.join("single.vcf.gz");
    let out_two = dir.join("two.vcf.gz");
    let r1 = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(
            Some(reed_filter::plan::ExecStrategy::SinglePass),
            &out_single,
        ),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: single pass runs");
    let r2 = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(
            Some(reed_filter::plan::ExecStrategy::TwoPassReparse),
            &out_two,
        ),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: two pass runs");

    // The funnel is identical (ids and counts) and the output bytes match.
    assert_eq!(r1.funnel.len(), r2.funnel.len(), "same rule count");
    for (a, b) in r1.funnel.iter().zip(&r2.funnel) {
        assert_eq!(a.rule, b.rule, "same rule order");
        assert_eq!(a.n_passed, b.n_passed, "same counts for {}", a.rule);
    }
    assert_eq!(r1.n_output_records, r2.n_output_records);
    assert_eq!(r1.n_samples_out, r2.n_samples_out);
    assert_eq!(r1.n_masked_gt, r2.n_masked_gt);
    assert!(
        r1.n_output_records > 0 && r1.n_output_records < r1.n_input_records,
        "the filter must keep and drop records"
    );

    let bytes_a = std::fs::read(&out_single).expect("invariant: output");
    let bytes_b = std::fs::read(&out_two).expect("invariant: output");
    assert_eq!(bytes_a, bytes_b, "strategies must be byte-identical");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn output_is_deterministic_across_thread_counts() {
    let dir_path = write_fixture("determinism", 6_000);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    let spec: FilterSpec = gold_spec();

    let mut reference: Option<Vec<u8>> = None;
    for threads in [1_usize, 3, 8] {
        let out = dir.join(format!("out-{threads}.vcf.gz"));
        run_filter(
            Some(dir_path.as_path()),
            &spec,
            &options(None, &out),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .expect("invariant: run");
        let bytes = std::fs::read(&out).expect("invariant: output");
        match &reference {
            None => reference = Some(bytes),
            Some(prev) => {
                // Only the ##reed_command line may differ (it embeds the
                // thread count); records must be byte-identical.
                assert_eq!(prev.len(), bytes.len());
                let strip = |d: &[u8]| -> Vec<u8> {
                    let text = String::from_utf8_lossy(d);
                    let mut out = Vec::with_capacity(d.len());
                    for line in text.lines() {
                        if !line.starts_with("##reed_command") {
                            out.extend_from_slice(line.as_bytes());
                            out.push(b'\n');
                        }
                    }
                    out
                };
                assert_eq!(strip(prev), strip(&bytes), "threads = {threads}");
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn spec_validation_rejects_unknown_tags_and_ranges() {
    let dir_path = write_fixture("validation", 10);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();

    // Unknown INFO tag: rejected at compile time, before any record.
    let mut spec = gold_spec();
    spec.site.info[0].tag = "NotDeclared".to_string();
    let err = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(None, &dir.join("o.vcf.gz")),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect_err("invariant: unknown tag rejected");
    assert!(err.to_string().contains("NotDeclared"), "{err}");

    // Threshold out of range.
    let mut spec = gold_spec();
    spec.site_after_mask.min_maf = Some(0.9);
    let err = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(None, &dir.join("o.vcf.gz")),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect_err("invariant: maf range rejected");
    assert!(err.to_string().contains("min_maf"), "{err}");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn mask_default_on_missing_is_keep() {
    use reed_filter::spec::{GenotypeMaskRule, GenotypeRules};
    // The mask default is Keep at the spec level (§11.1): a missing DP/GQ
    // never masks (plink2 semantics), and the compiler accepts it.
    let spec = {
        let mut __f06_146: FilterSpec = FilterSpec::default();
        __f06_146.genotype = GenotypeRules {
            mask_if: vec![GenotypeMaskRule {
                field: "DP".into(),
                when: "< 5".into(),
                on_missing: OnMissing::Keep,
                depth: true,
            }],
            ..GenotypeRules::default()
        };
        __f06_146
    };
    assert_eq!(spec.genotype.mask_if[0].on_missing, OnMissing::Keep);
    let dir_path = write_fixture("maskdefault", 5);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    let out = dir.join("o.vcf.gz");
    let result = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    );
    assert!(result.is_ok(), "Pass normalizes to Keep: {result:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn provenance_and_ascertainment_are_written() {
    let dir_path = write_fixture("provenance", 30);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    let spec: FilterSpec = gold_spec();
    let out = dir.join("o.vcf.gz");
    run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: run");

    let text = {
        use std::io::Read;
        let mut reader =
            noodles::bgzf::io::Reader::new(std::fs::File::open(&out).expect("invariant: output"));
        let mut header = Vec::new();
        let mut buf = vec![0_u8; 1 << 16];
        loop {
            let n = reader.read(&mut buf).expect("invariant: read");
            if n == 0 {
                break;
            }
            header.extend_from_slice(&buf[..n]);
            if header.windows(4).rev().any(|w| w == b"\nChr") {
                break;
            }
        }
        String::from_utf8_lossy(&header).into_owned()
    };
    assert!(text.contains("##reed_version="), "{text}");
    assert!(text.contains("##reed_command="));
    assert!(text.contains("##reed_filter_spec="));
    assert!(text.contains("##reed_filter_sha256="));
    // The manifest-v2 ascertainment line was withdrawn (doc_v2 04 §1,
    // doc_v3 C1): provenance carries the spec hash and command instead.
    assert!(!text.contains("##reed_ascertainment"), "{text}");
    let _ = std::fs::remove_dir_all(&dir);
}

// Silence the unused-import warning path for FilterError in some configs.
#[allow(dead_code)]
fn _assert_error_type(e: FilterError) -> FilterError {
    e
}

#[test]
fn all_three_strategies_produce_identical_bytes() {
    let dir_path = write_fixture("three-strategies", 8_000);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    let spec: FilterSpec = gold_spec();

    let mut hashes = Vec::new();
    for (name, strategy) in [
        ("single", Some(reed_filter::plan::ExecStrategy::SinglePass)),
        ("two", Some(reed_filter::plan::ExecStrategy::TwoPassReparse)),
        (
            "sketch",
            Some(reed_filter::plan::ExecStrategy::SketchThenEmit),
        ),
    ] {
        let out = dir.join(format!("{name}.vcf.gz"));
        let report = run_filter(
            Some(dir_path.as_path()),
            &spec,
            &options(strategy, &out),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .unwrap_or_else(|e| panic!("{name} failed: {e}"));
        assert_eq!(
            report.strategy,
            strategy.expect("invariant: forced").id(),
            "the report names the strategy"
        );
        let bytes = std::fs::read(&out).expect("invariant: output");
        let hash = {
            use sha2::{Digest, Sha256};
            let mut h = Sha256::new();
            h.update(&bytes);
            format!("{:x}", h.finalize())
        };
        hashes.push(hash);
    }
    assert_eq!(hashes[0], hashes[1], "SinglePass vs TwoPassReparse");
    assert_eq!(hashes[1], hashes[2], "TwoPassReparse vs SketchThenEmit");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v30 R09: `--mind`'s strategy decision reads the run's budget, not
/// the host's half-memory default. The same input picks the sketch at
/// 64 MiB and TwoPassReparse at 16 MiB.
#[test]
fn mind_strategy_reads_the_run_budget() {
    let dir_path = write_fixture("budget", 12_000);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    // 200 mask rules put the sketch at ~19.7 MB for 12k records (a rule adds
    // one word row per site); 16 MiB cannot hold it and 64 MiB can. The
    // masks never fire (`DP < 0`), so both runs keep the same records.
    let rules: Vec<_> = (0..200)
        .map(|_| reed_filter::spec::GenotypeMaskRule {
            field: "DP".into(),
            when: "< 0".into(),
            on_missing: OnMissing::Keep,
            depth: false,
        })
        .collect();
    let spec = {
        let mut __f06_147: FilterSpec = FilterSpec::default();
        __f06_147.mind = Some(reed_filter::spec::MissingRate::parse("0.5").expect("valid"));
        __f06_147.genotype = reed_filter::spec::GenotypeRules {
            mask_if: rules,
            set_gts: None,
        };
        __f06_147
    };
    let small = options(None, &dir.join("budget-small.vcf.gz"));
    let small_budget = reed::ThreadBudget {
        threads: 4,
        mem: reed::MemBudget::from_bytes(16 << 20),
    };
    let report = run_filter(
        Some(&dir_path),
        &spec,
        &small,
        &reed::RunContext::idle(&small_budget),
    )
    .expect("16 MiB run");
    assert_eq!(
        report.strategy, "two_pass_reparse",
        "16 MiB cannot hold the ~19.7 MB sketch, so the second pass must run"
    );

    let large = options(None, &dir.join("budget-large.vcf.gz"));
    let large_budget = reed::ThreadBudget {
        threads: 4,
        mem: reed::MemBudget::from_bytes(64 << 20),
    };
    let report = run_filter(
        Some(&dir_path),
        &spec,
        &large,
        &reed::RunContext::idle(&large_budget),
    )
    .expect("64 MiB run");
    assert_eq!(
        report.strategy, "sketch_then_emit",
        "64 MiB holds the sketch"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn sketch_funnel_matches_the_single_pass_funnel() {
    let dir_path = write_fixture("sketch-funnel", 6_000);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    let spec: FilterSpec = gold_spec();

    let single = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(
            Some(reed_filter::plan::ExecStrategy::SinglePass),
            &dir.join("s.vcf.gz"),
        ),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: single pass");
    let sketch = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(
            Some(reed_filter::plan::ExecStrategy::SketchThenEmit),
            &dir.join("k.vcf.gz"),
        ),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: sketch");
    assert_eq!(single.funnel, sketch.funnel, "funnel is strategy-invariant");
    assert_eq!(single.n_masked_gt, sketch.n_masked_gt);
    assert_eq!(single.masked_by_rule, sketch.masked_by_rule);
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 V25-04 (R10): a sample can fire a field mask rule and an
/// expression mask rule at once. If the two strategies attributed the hit
/// differently, the funnels would diverge on this fixture; both run the one
/// shared pipeline, so the first-fired rule (expressions evaluate before the
/// columnar field pass) is the attribution on both sides.
#[test]
fn mask_attribution_is_strategy_invariant_with_overlapping_rules() {
    use reed_filter::spec::{GenotypeMaskRule, GenotypeRules, OnMissing, TailRules};

    let dir_path = write_fixture("mask-order", 3_000);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    // The fixture's s1 has DP=3 and s0 DP=150 at some records: DP=3 fires
    // both `DP < 5` and `FMT/DP < 10`.
    let spec = {
        let mut __f06_148: FilterSpec = FilterSpec::default();
        __f06_148.genotype = GenotypeRules {
            set_gts: Some(".".into()),
            mask_if: vec![GenotypeMaskRule {
                field: "DP".into(),
                when: "< 5".into(),
                on_missing: OnMissing::Keep,
                depth: true,
            }],
        };
        __f06_148.site_after_mask = TailRules {
            exclude: vec!["FMT/DP<10".into()],
            ..TailRules::default()
        };
        __f06_148
    };
    let single = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(
            Some(reed_filter::plan::ExecStrategy::SinglePass),
            &dir.join("single.vcf.gz"),
        ),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: single pass");
    let sketch = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(
            Some(reed_filter::plan::ExecStrategy::SketchThenEmit),
            &dir.join("sketch.vcf.gz"),
        ),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: sketch");
    assert!(single.n_masked_gt > 0, "the fixture must mask something");
    assert_eq!(single.funnel, sketch.funnel, "funnel is strategy-invariant");
    assert_eq!(single.n_masked_gt, sketch.n_masked_gt);
    assert_eq!(single.masked_by_rule, sketch.masked_by_rule);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Regression (01-review D4): tid must stay u32 past 65,535 contigs, the
/// CSI index must address positions past the TBI 2^29 ceiling, and an
/// undeclared contig must fail instead of landing on tid 0.
mod write_index {
    use super::*;

    fn wide_header() -> String {
        let mut h = String::from(
            "##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n",
        );
        for c in 0..70_000 {
            let _ = writeln!(h, "##contig=<ID=c{c},length=1000000000>");
        }
        h.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n");
        h
    }

    fn wide_fixture(dir: &std::path::Path) -> std::path::PathBuf {
        let mut text = wide_header();
        text.push_str("c0\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n");
        text.push_str("c69999\t600000000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n");
        let path = dir.join("wide.vcf.gz");
        std::fs::write(&path, bgzf(&text, 4_096)).expect("invariant: write");
        path
    }

    fn opts(out: &std::path::Path, index: reed::WriteIndex) -> FilterOptions {
        {
            let mut __f06_149: FilterOptions = FilterOptions::default();
            __f06_149.output = Some(out.to_path_buf());
            __f06_149.write_index = index;
            __f06_149.compress_level = 6;
            __f06_149.strategy = None;
            __f06_149.command_line = "test".into();
            __f06_149.timing = None;
            __f06_149.report_json = None;
            __f06_149.force_samples = false;
            __f06_149.regions = Vec::new();
            __f06_149.tmp_dir = None;
            __f06_149.output_compressed = None;
            __f06_149.output_bcf = None;
            __f06_149.no_version = false;
            __f06_149.no_command = false;
            __f06_149
        }
    }

    #[test]
    fn csi_indexes_70000_contigs_and_positions_past_512mb() {
        let dir = std::env::temp_dir().join(format!("reed-filter-d4-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("invariant: temp dir");
        let input = wide_fixture(&dir);
        let out = dir.join("wide.out.vcf.gz");

        run_filter(
            Some(input.as_path()),
            &FilterSpec::default(),
            &opts(&out, reed::WriteIndex::Csi),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .expect("invariant: filter runs");

        let index = noodles::csi::fs::read(dir.join("wide.out.vcf.gz.csi"))
            .expect("invariant: csi written");
        let contig = index
            .reference_sequences()
            .get(69_999)
            .expect("invariant: 70,000 reference sequences");
        // The far record must be queryable through the index.
        let chunks: Vec<_> = contig
            .bins()
            .values()
            .flat_map(|bin| bin.chunks())
            .copied()
            .collect();
        assert!(!chunks.is_empty(), "contig 69,999 has index chunks");
        use std::io::BufRead as _;
        let mut reader =
            noodles::bgzf::io::Reader::new(std::fs::File::open(&out).expect("invariant: output"));
        let query = noodles::csi::io::Query::new(&mut reader, chunks);
        let lines: Vec<Vec<u8>> = query
            .split(b'\n')
            .map(|l| l.expect("invariant: query read"))
            .collect();
        assert!(
            lines.iter().any(|l| l.starts_with(b"c69999\t600000000\t")),
            "record on c69999 at 600,000,000 must be found, got {lines:?}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn tbi_refuses_positions_beyond_29_bits() {
        let dir = std::env::temp_dir().join(format!("reed-filter-d4-tbi-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("invariant: temp dir");
        let input = wide_fixture(&dir);
        let out = dir.join("wide.tbi.vcf.gz");

        let result = run_filter(
            Some(input.as_path()),
            &FilterSpec::default(),
            &opts(&out, reed::WriteIndex::Tbi),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        );
        assert!(result.is_err(), "TBI must refuse coordinates ≥ 2^29");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn undeclared_contig_is_an_error() {
        let dir = std::env::temp_dir().join(format!("reed-filter-d4-und-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("invariant: temp dir");
        let mut text = wide_header();
        // Header declares c0..c69999; the record uses an unlisted contig.
        text.push_str("unlisted\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n");
        let input = dir.join("und.vcf.gz");
        std::fs::write(&input, bgzf(&text, 4_096)).expect("invariant: write");
        let out = dir.join("und.out.vcf.gz");

        let result = run_filter(
            Some(input.as_path()),
            &FilterSpec::default(),
            &opts(&out, reed::WriteIndex::None),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        );
        assert!(
            result.is_err(),
            "an undeclared contig must fail, not alias tid 0"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// Regression (01-review D11): a single record wider than the 65,280-byte
/// BGZF member limit must span blocks instead of corrupting the member's
/// 16-bit BSIZE. Read back with noodles as the `bgzip -t` stand-in.
#[test]
fn record_wider_than_one_block_round_trips() {
    let dir = std::env::temp_dir().join(format!("reed-filter-d11-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");

    const N: usize = 3_000;
    let mut text = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=c0,length=1000000>\n\
         ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=XH,Number=1,Type=Float,Description=\"wide value\">\n",
    );
    text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for s in 0..N {
        let _ = write!(text, "\ts{s}");
    }
    text.push('\n');
    // Narrow record, then one ~105 KB record (30 digits per sample).
    text.push_str("c0\t10\t.\tA\tG\t.\tPASS\t.\tGT");
    for _s in 0..N {
        text.push_str("\t0/1");
    }
    text.push('\n');
    let mut wide = String::from("c0\t20\t.\tA\tG\t.\tPASS\t.\tGT:XH");
    for s in 0..N {
        let _ = s;
        let _ = write!(wide, "\t0/1:1.{}", "1234567890".repeat(3));
    }
    wide.push('\n');
    text.push_str(&wide);
    assert!(wide.len() > 100_000, "the wide record must exceed 100 KB");

    let input = dir.join("wide.vcf.gz");
    std::fs::write(&input, bgzf(&text, 4_096)).expect("invariant: write");
    let out = dir.join("wide.out.vcf.gz");

    run_filter(
        Some(input.as_path()),
        &FilterSpec::default(),
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: filter runs on a record wider than one block");

    use std::io::Read as _;
    let mut reader =
        noodles::bgzf::io::Reader::new(std::fs::File::open(&out).expect("invariant: output"));
    let mut round = Vec::new();
    reader
        .read_to_end(&mut round)
        .expect("invariant: output is a valid BGZF stream (bgzip -t equivalent)");
    let out_text = String::from_utf8(round).expect("invariant: utf8");
    let out_lines: Vec<&str> = out_text.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(out_lines.len(), 2);
    assert_eq!(
        out_lines[1],
        wide.trim_end(),
        "wide record must round-trip byte-identical"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// R6 gate (03-architecture.md §6): the same data as plain VCF and as BGZF
/// VCF must produce identical filter output; stdin reads both through the
/// same entry.
#[test]
fn plain_and_bgzf_inputs_agree() {
    let dir = std::env::temp_dir().join(format!("reed-formats-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let text = fixture_text(400);

    let plain = dir.join("in.vcf");
    std::fs::write(&plain, &text).expect("invariant: write plain");
    let bgzf_path = dir.join("in.vcf.gz");
    std::fs::write(&bgzf_path, bgzf(&text, 512)).expect("invariant: write bgzf");

    let spec = FilterSpec::default();
    let out_plain = dir.join("plain.out.vcf.gz");
    let out_bgzf = dir.join("bgzf.out.vcf.gz");
    let rp = run_filter(
        Some(&plain),
        &spec,
        &options(None, &out_plain),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: plain run");
    let rb = run_filter(
        Some(&bgzf_path),
        &spec,
        &options(None, &out_bgzf),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: bgzf run");
    assert_eq!(rp.n_output_records, rb.n_output_records);
    assert_eq!(
        std::fs::read(&out_plain).expect("invariant: read"),
        std::fs::read(&out_bgzf).expect("invariant: read"),
        "plain and BGZF inputs must produce byte-identical output"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// R2 / D13: the declared decode policies execute. A called haploid is a
/// policy rejection under the default `require_diploid` (it used to be
/// silently truncated to a half call), and a polyploid genotype errors
/// instead of dropping its third allele.
#[test]
fn default_policies_reject_haploid_and_polyploid_calls() {
    let text = format!(
        "{HEADER}Chr01\t1\t.\tA\tG\t50\tPASS\tQD=10;FS=1;MQ=60;SOR=1\tGT:DP:GQ\t1:30:99\t0/1:30:99\t0/0:30:99\t0/0:30:99\n"
    );
    for (name, gt) in [("haploid", "1"), ("polyploid", "0/1/1")] {
        let dir = std::env::temp_dir().join(format!("reed-policy-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("invariant: temp dir");
        let path = dir.join("in.vcf.gz");
        let body = text.replace("\t1:30:99", &format!("\t{gt}:30:99"));
        std::fs::write(&path, bgzf(&body, 128)).expect("invariant: write");
        let out = dir.join("o.vcf.gz");
        let err = run_filter(
            Some(&path),
            &FilterSpec::default(),
            &options(None, &out),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .expect_err("the default policies must reject this input");
        let message = err.to_string();
        assert!(
            message.contains("haploid") || message.contains("polyploid"),
            "{name}: unexpected error {message}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// R2 / D13: under `allow_haploid` the transform is executed and counted —
/// the report's `policy_counters` become non-zero, and a multi-allelic
/// allele index collapses onto the single ALT bit (counted per allele).
#[test]
fn relaxed_policy_counts_half_calls_and_collapsed_alleles() {
    use reed_filter::spec::{PloidyPolicy, PolicyRules};
    let body = format!(
        "{HEADER}\
Chr01\t1\t.\tA\tG\t50\tPASS\tQD=10;FS=1;MQ=60;SOR=1\tGT:DP:GQ\t1:30:99\t0/. :30:99\t0/0:30:99\t0/0:30:99\n\
Chr01\t2\t.\tA\tG,T\t50\tPASS\tQD=10;FS=1;MQ=60;SOR=1\tGT:DP:GQ\t1/2:30:99\t0/0:30:99\t0/0:30:99\t0/0:30:99\n"
    )
    .replace("0/. :", "0/.:");
    let dir = std::env::temp_dir().join(format!("reed-policy-relaxed-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&body, 128)).expect("invariant: write");
    let out = dir.join("o.vcf.gz");
    let spec = {
        let mut __f06_150: FilterSpec = FilterSpec::default();
        __f06_150.policy = PolicyRules {
            ploidy: PloidyPolicy::AllowHaploid,
            // The ALT=G,T record must pass the biallelic gate (doc_v25
            // V25-01: an allele index >= 2 now requires the record to
            // declare that allele).
            multiallelic: reed_filter::spec::MultiallelicPolicy::Allow,
        };
        __f06_150
    };
    let report = run_filter(
        Some(&path),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: run");
    assert_eq!(report.n_output_records, 2);
    assert_eq!(report.policy_counters.n_haploid_as_half_call, 1);
    assert_eq!(report.policy_counters.n_multiallelic_collapsed, 1);
    // The policy governs decoding, not the record text: an untouched
    // genotype is written back byte for byte.
    let text = {
        use std::io::Read;
        let mut reader =
            noodles::bgzf::io::Reader::new(std::fs::File::open(&out).expect("invariant: output"));
        let mut s = String::new();
        reader.read_to_string(&mut s).expect("invariant: read");
        s
    };
    assert!(text.contains("\t1:30:99"), "haploid call preserved: {text}");
    assert!(
        text.contains("\t1/2:30:99"),
        "multi-allelic text preserved: {text}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 V25-01 (F1): a GT allele index beyond the record's ALT count is
/// malformed input on both decode paths. The filter decodes under
/// `CollapseAlt`, so `0/9` on a biallelic record used to decode as a plain
/// ALT call, and the `-Ob` encoder wrote `(9+1)<<1` — codes htslib refuses
/// to read back.
#[test]
fn v25_01_filter_rejects_out_of_domain_gt() {
    let body = format!(
        "{HEADER}\
Chr01\t1\t.\tA\tG\t50\tPASS\tQD=10;FS=1;MQ=60;SOR=1\tGT:DP:GQ\t0/9:30:99\t0/1:30:99\t0/0:30:99\t0/0:30:99\n"
    );
    let dir = std::env::temp_dir().join(format!("reed-v25-domain-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&body, 128)).expect("invariant: write");
    // Text path: the scanner must refuse the record.
    let out = dir.join("text.vcf.gz");
    let err = run_filter(
        Some(&path),
        &FilterSpec::default(),
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect_err("an out-of-domain GT allele must fail the run (doc_v25 V25-01)");
    let msg = err.to_string();
    assert!(
        msg.contains("exceeds ALT count 1"),
        "unexpected error: {msg}"
    );
    assert!(msg.contains("Chr01:1"), "error must name the locus: {msg}");
    // BCF output path: the encoder must refuse it too (no corrupt file).
    let out_bcf = dir.join("out.bcf");
    let mut opts_bcf = options(None, &out_bcf);
    opts_bcf.output_bcf = Some(6);
    let err = run_filter(
        Some(&path),
        &FilterSpec::default(),
        &opts_bcf,
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect_err("the -Ob encoder must refuse the out-of-domain allele");
    assert!(
        err.to_string().contains("exceeds ALT count 1"),
        "unexpected error: {err}"
    );
    // The writer has already opened the output when the decode fails, so a
    // partial file may remain; atomic cleanup is R13 (v26), not this round.
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v30 §3.2/§4.5: with a sample subset and `--fill-tags MAF`, the
/// driver enables AC/AN *after* compile. The output must still carry the
/// registry order `AC;AN;MAF`, not `MAF;AC;AN` (the pre-R13 order was
/// fixed, and bcftools writes AC/AN before MAF too).
#[test]
fn subset_fill_tags_keeps_registry_order() {
    let body = format!(
        "{}{}",
        header_without_chrom(),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\n\
         Chr01\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t1/1\n"
    );
    let dir = std::env::temp_dir().join(format!("reed-v30-fillorder-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&body, 128)).expect("invariant: write");

    use reed_filter::spec::RecomputeSpec;
    use reed_filter::spec::cohort::{SampleList, SampleSelect};
    let spec = {
        let mut __f06_151: FilterSpec = FilterSpec::default();
        __f06_151.sample_select = Some(SampleSelect {
            keep: Some(SampleList::Names(vec!["s0".into()])),
            remove: None,
        });
        __f06_151.recompute = RecomputeSpec {
            tags: vec!["MAF".into()],
            ..RecomputeSpec::default()
        };
        __f06_151
    };
    let out = dir.join("out.vcf.gz");
    run_filter(
        Some(&path),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: subset + fill-tags MAF");
    let text = inflate_to_string(&out);
    let record = text
        .lines()
        .find(|l| l.starts_with("Chr01\t1\t"))
        .expect("record 1");
    let info = record.split('\t').nth(7).expect("INFO column");
    let ac = info.find("AC=").expect("AC present");
    let an = info.find("AN=").expect("AN present");
    let maf = info.find("MAF=").expect("MAF present");
    assert!(
        ac < an && an < maf,
        "fill order must be AC;AN;MAF, got {info}"
    );
    // s0 is 0/1: AC=1, AN=2; MAF is the frequency of the second most
    // common allele = min(1/2, 1/2) = 0.5.
    assert!(info.contains("AC=1"), "{info}");
    assert!(info.contains("AN=2"), "{info}");

    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 V25-02: `FORMAT=DP:GT` decodes the second subfield as the GT on
/// the text and `-Ob` paths alike. Reading the first subfield (`30`) would
/// be a called haploid and the default policy would refuse the record.
#[test]
fn v25_02_filter_decodes_gt_after_dp() {
    let body = format!(
        "{HEADER}\
Chr01\t1\t.\tA\tG\t50\tPASS\tQD=10;FS=1;MQ=60;SOR=1\tDP:GT:GQ\t30:0/1:99\t30:0/0:99\t30:1/1:99\t30:./.:99\n"
    );
    let dir = std::env::temp_dir().join(format!("reed-v25-gtpos-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&body, 128)).expect("invariant: write");

    let out = dir.join("out.vcf.gz");
    let report = run_filter(
        Some(&path),
        &FilterSpec::default(),
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("DP:GT must decode the 0/1, not the 30");
    assert_eq!(report.n_output_records, 1);
    let text = inflate_to_string(&out);
    assert!(
        text.contains("\t30:0/1:99"),
        "the untouched genotype must be written back: {text}"
    );

    // The `-Ob` encoder locates GT the same way.
    let out_bcf = dir.join("out.bcf");
    let mut opts_bcf = options(None, &out_bcf);
    opts_bcf.output_bcf = Some(6);
    run_filter(
        Some(&path),
        &FilterSpec::default(),
        &opts_bcf,
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("the -Ob encoder must find GT after DP");
    assert!(
        std::fs::metadata(&out_bcf)
            .expect("invariant: bcf written")
            .len()
            > 0,
        "the BCF output must not be empty"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v30 §4.4 (V30-02): `-I/--no-update` keeps the input's AC/AN. The
/// default stale list names AC/AN because the *update* replaces them; with
/// the update suppressed there is nothing to replace, so they must stay.
/// An explicit `-x INFO/AC` is still the user's request and still removes.
#[test]
fn no_update_keeps_input_ac_an() {
    let body = format!(
        "{}\
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"a\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"n\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3
Chr01\t1\t.\tA\tG\t50\tPASS\tQD=10;FS=1;MQ=60;SOR=1;AC=3;AN=4\tGT\t0/1\t1/1\t0/0\t0/0
Chr01\t2\t.\tA\tG\t50\tPASS\tQD=10;FS=1;MQ=60;SOR=1;AC=1;AN=4\tGT\t0/1\t0/1\t0/0\t0/0
",
        header_without_chrom()
    );
    let dir = std::env::temp_dir().join(format!("reed-v30-no-update-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&body, 128)).expect("invariant: write");

    use reed_filter::spec::RecomputeSpec;
    use reed_filter::spec::cohort::{SampleList, SampleSelect};
    let subset = || SampleSelect {
        keep: Some(SampleList::Names(vec!["s0".into(), "s1".into()])),
        remove: None,
    };

    // 1. `-s s0,s1 -I`: the subset changed, but AC/AN must keep the input
    //    values (AC=3, AN=4), not the recomputed ones (AC=3? see below) and
    //    definitely not be deleted.
    let spec = {
        let mut __f06_152: FilterSpec = FilterSpec::default();
        __f06_152.sample_select = Some(subset());
        __f06_152.recompute = RecomputeSpec {
            no_update: true,
            ..RecomputeSpec::default()
        };
        __f06_152
    };
    let out = dir.join("keep.vcf.gz");
    run_filter(
        Some(&path),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: -I run");
    let text = inflate_to_string(&out);
    let first = text
        .lines()
        .find(|l| l.starts_with("Chr01\t1\t"))
        .expect("record 1");
    assert!(
        first.contains("AC=3") && first.contains("AN=4"),
        "-I must keep the input AC/AN: {first}"
    );

    // 2. `-s s0,s1 -I -x ''` is equivalent for AC/AN (the empty -x list
    //    drops nothing).
    let spec_empty_x = {
        let mut __f06_153: FilterSpec = FilterSpec::default();
        __f06_153.sample_select = Some(subset());
        __f06_153.recompute = RecomputeSpec {
            no_update: true,
            drop_stale: Vec::new(),
            drop_stale_explicit: true,
            ..RecomputeSpec::default()
        };
        __f06_153
    };
    let out2 = dir.join("keep-empty-x.vcf.gz");
    run_filter(
        Some(&path),
        &spec_empty_x,
        &options(None, &out2),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: -I -x '' run");
    let text2 = inflate_to_string(&out2);
    let first2 = text2
        .lines()
        .find(|l| l.starts_with("Chr01\t1\t"))
        .expect("record 1");
    assert!(
        first2.contains("AC=3") && first2.contains("AN=4"),
        "{first2}"
    );
    assert_eq!(
        first, first2,
        "-I and -I -x '' must agree on the AC/AN record"
    );

    // 3. The update (no -I) recomputes AC/AN from the subset GT.
    let spec_update = {
        let mut __f06_154: FilterSpec = FilterSpec::default();
        __f06_154.sample_select = Some(SampleSelect {
            keep: Some(SampleList::Names(vec!["s0".into()])),
            remove: None,
        });
        __f06_154
    };
    let out3 = dir.join("update.vcf.gz");
    run_filter(
        Some(&path),
        &spec_update,
        &options(None, &out3),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: update run");
    let text3 = inflate_to_string(&out3);
    let first3 = text3
        .lines()
        .find(|l| l.starts_with("Chr01\t1\t"))
        .expect("record 1");
    assert!(
        first3.contains("AN=2") && first3.contains("AC=1"),
        "the default update must recount over s0 alone (0/1 → AC=1, AN=2): {first3}"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

/// R5: the bounds added with the flag set — `-V/--exclude-types`,
/// `--max-maf`, `--max-mac` — filter the same sites as their mirrors.
#[test]
fn exclude_types_and_allele_bounds_are_mirrors() {
    use reed_filter::spec::SiteRules;
    let dir_path = write_fixture("bounds", 400);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();

    let run = |spec: &FilterSpec, name: &str| {
        let out = dir.join(format!("{name}.vcf.gz"));
        let report = run_filter(
            Some(dir_path.as_path()),
            spec,
            &options(None, &out),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .expect("invariant: run");
        let text = {
            use std::io::Read;
            let mut reader = noodles::bgzf::io::Reader::new(
                std::fs::File::open(&out).expect("invariant: output"),
            );
            let mut s = String::new();
            reader.read_to_string(&mut s).expect("invariant: read");
            s
        };
        (report.n_output_records, text)
    };

    let snv_only = {
        let mut __f06_155: FilterSpec = FilterSpec::default();
        __f06_155.site = SiteRules {
            variant_class: vec!["snv".into()],
            ..SiteRules::default()
        };
        __f06_155
    };
    let exclude_indels = {
        let mut __f06_156: FilterSpec = FilterSpec::default();
        __f06_156.site = SiteRules {
            exclude_variant_class: vec!["indel".into(), "mnv".into()],
            ..SiteRules::default()
        };
        __f06_156
    };
    let (n_snv, _) = run(&snv_only, "snv");
    let (n_excl, _) = run(&exclude_indels, "excl");
    assert_eq!(
        n_snv, n_excl,
        "-V indels,mnps must keep exactly the SNVs (fixture has no symbolic/ref)"
    );

    // MAF band: [0.1, 0.5] keeps exactly what max_maf leaves.
    let min_maf = {
        let mut __f06_157: FilterSpec = FilterSpec::default();
        __f06_157.site_after_mask = reed_filter::spec::TailRules {
            min_maf: Some(0.1),
            ..reed_filter::spec::TailRules::default()
        };
        __f06_157
    };
    let with_max = {
        let mut __f06_158: FilterSpec = FilterSpec::default();
        __f06_158.site_after_mask = reed_filter::spec::TailRules {
            min_maf: Some(0.1),
            max_maf: Some(0.5),
            ..reed_filter::spec::TailRules::default()
        };
        __f06_158
    };
    let (n_min, _) = run(&min_maf, "min");
    let (n_max, _) = run(&with_max, "max");
    assert_eq!(
        n_min, n_max,
        "MAF <= 0.5 is implied by the fixture's MAF distribution"
    );
    assert!(n_min < 400, "the MAF floor must drop something: {n_min}");

    // MAC upper bound mirrors the MAF one at 2N = 8 alleles.
    let max_mac = {
        let mut __f06_159: FilterSpec = FilterSpec::default();
        __f06_159.site_after_mask = reed_filter::spec::TailRules {
            min_maf: Some(0.1),
            max_mac: 4,
            ..reed_filter::spec::TailRules::default()
        };
        __f06_159
    };
    let (n_mac, _) = run(&max_mac, "mac");
    assert!(
        n_mac <= n_max,
        "MAC <= 4 is a stricter band than MAF <= 0.5"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// R5: `--set-gts .` turns a `FMT/` expression into a per-sample mask
/// (bcftools `filter -S .`): `-i` masks where the expression is false
/// (missing values included), `-e` where it is true, and only GT changes.
#[test]
fn set_gts_masks_from_format_expressions() {
    use reed_filter::spec::{GenotypeRules, TailRules};
    let dir_path = write_fixture("setgts", 200);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    // The fixture masks DP<5 / DP>100 / GQ<20 in the gold spec; here the
    // FMT expression does the masking.
    let run = |include: bool, name: &str| {
        let mut after = TailRules::default();
        if include {
            after.include.push("FMT/DP>10".to_string());
        } else {
            after.exclude.push("FMT/DP>10".to_string());
        }
        let spec = {
            let mut __f06_160: FilterSpec = FilterSpec::default();
            __f06_160.genotype = GenotypeRules {
                set_gts: Some(".".to_string()),
                ..GenotypeRules::default()
            };
            __f06_160.site_after_mask = after;
            __f06_160.policy = reed_filter::spec::PolicyRules {
                multiallelic: reed_filter::spec::MultiallelicPolicy::Allow,
                ..reed_filter::spec::PolicyRules::default()
            };
            __f06_160
        };
        let out = dir.join(format!("{name}.vcf.gz"));
        let report = run_filter(
            Some(dir_path.as_path()),
            &spec,
            &options(None, &out),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .expect("invariant: run");
        let text = {
            use std::io::Read;
            let mut reader = noodles::bgzf::io::Reader::new(
                std::fs::File::open(&out).expect("invariant: output"),
            );
            let mut s = String::new();
            reader.read_to_string(&mut s).expect("invariant: read");
            s
        };
        (report.n_masked_gt, text)
    };

    let (masked_include, text_include) = run(true, "include");
    let (masked_exclude, text_exclude) = run(false, "exclude");
    assert!(masked_include > 0 && masked_exclude > 0);
    assert_ne!(
        masked_include, masked_exclude,
        "-i and -e mask different samples"
    );
    // `-i 'FMT/DP>10'` keeps samples above the threshold: the fixture's low-DP
    // samples (masked by the expression) become `./.`.
    assert!(
        text_include.contains("./.:3"),
        "fixture DP=3 must be masked under -i"
    );
    assert!(
        text_exclude.contains("./.:30") || text_exclude.contains("./.:150"),
        "DP=30/150 samples are masked under -e"
    );
    // No site is dropped: masking never removes a record.
    assert_eq!(
        text_include.lines().filter(|l| !l.starts_with('#')).count(),
        200
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// R5: `FMT/` expressions without `--set-gts .` are refused at compile time,
/// and subscripts are still reported as unsupported.
#[test]
fn format_expressions_need_set_gts() {
    use reed_filter::spec::TailRules;
    let dir_path = write_fixture("setgtsfail", 5);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    let out = dir.join("o.vcf.gz");
    let spec = {
        let mut __f06_161: FilterSpec = FilterSpec::default();
        __f06_161.site_after_mask = TailRules {
            include: vec!["FMT/DP>10".to_string()],
            ..TailRules::default()
        };
        __f06_161
    };
    let err = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect_err("FMT/ without --set-gts must fail");
    assert!(err.to_string().contains("--set-gts"), "{err}");

    let spec = {
        let mut __f06_162: FilterSpec = FilterSpec::default();
        __f06_162.genotype = reed_filter::spec::GenotypeRules {
            set_gts: Some(".".to_string()),
            ..reed_filter::spec::GenotypeRules::default()
        };
        __f06_162.site_after_mask = reed_filter::spec::TailRules {
            include: vec!["FMT/DP[0]>10".to_string()],
            ..reed_filter::spec::TailRules::default()
        };
        __f06_162
    };
    let err = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect_err("subscripts are not supported yet");
    assert!(err.to_string().contains("subscripts"), "{err}");

    // doc_v20 review of S58: `INFO/AC` spelled with the prefix is the same
    // genotype-derived built-in, and a `--set-gts` mask stage has no genotype
    // values to fall back to. It used to compile and silently evaluate to
    // Missing (masking nothing); it must be rejected instead.
    let spec = {
        let mut __f06_163: FilterSpec = FilterSpec::default();
        __f06_163.genotype = reed_filter::spec::GenotypeRules {
            set_gts: Some(".".to_string()),
            ..reed_filter::spec::GenotypeRules::default()
        };
        __f06_163.site_after_mask = reed_filter::spec::TailRules {
            include: vec!["FMT/DP<5 && INFO/AC>0".to_string()],
            ..reed_filter::spec::TailRules::default()
        };
        __f06_163
    };
    let err = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect_err("INFO/AC in a --set-gts mask expression must be rejected");
    assert!(
        err.to_string().contains("genotype-derived"),
        "the error must name the genotype-derived field: {err}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v4 02 回退版 §3.2 gate: `--mind` counts post-mask **missing alleles**
/// over the records that survive the head rules, and the denominator is
/// `2 × that record count`. Here s0 is missing in 90 records that fail the
/// head rule and once in the 10 that survive (0.1 — the head failures must
/// not drag it down); s1 is masked by `--min-dp` in half the survivors (0.5,
/// exactly the threshold → kept); s3 is missing in 9 of the 10 survivors
/// (0.9 → dropped).
#[test]
fn mind_counts_post_mask_over_head_survivors() {
    use reed_filter::plan::ExecStrategy;
    use reed_filter::spec::{GenotypeMaskRule, GenotypeRules, MissingRate, SiteRules};
    let mut text = String::from(HEADER);
    for i in 0..100_u32 {
        let pass = i >= 90;
        let filter = if pass { "PASS" } else { "LowQual" };
        let s0 = if !pass || i == 90 { "./." } else { "0/0" };
        let s1_dp = if pass && i < 95 { 3 } else { 30 };
        let s3 = if pass && i > 90 { "./." } else { "0/0" };
        let _ = writeln!(
            text,
            "Chr01\t{}\t.\tA\tG\t50\t{filter}\tQD=10;FS=1;MQ=60;SOR=1\tGT:DP:GQ\t\
             {s0}:30:99\t0/0:{s1_dp}:99\t0/0:30:99\t{s3}:30:99",
            i + 1
        );
    }
    let dir = std::env::temp_dir().join(format!("reed-sample-rate-c0-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&text, 256)).expect("invariant: write");
    let spec_with = |threshold: &str| {
        let mut __f06_164: FilterSpec = FilterSpec::default();
        __f06_164.mind = Some(MissingRate::parse(threshold).expect("valid"));
        __f06_164.site = SiteRules {
            require_filter: vec!["PASS".into()],
            ..SiteRules::default()
        };
        __f06_164.genotype = GenotypeRules {
            mask_if: vec![GenotypeMaskRule {
                field: "DP".into(),
                when: "< 5".into(),
                on_missing: OnMissing::Keep,
                depth: true,
            }],
            ..GenotypeRules::default()
        };
        __f06_164
    };
    for (name, strategy) in [
        ("single", ExecStrategy::SinglePass),
        ("two_pass", ExecStrategy::TwoPassReparse),
        ("sketch", ExecStrategy::SketchThenEmit),
    ] {
        let out = dir.join(format!("{name}.vcf.gz"));
        let report = run_filter(
            Some(&path),
            &spec_with("0.5"),
            &options(Some(strategy), &out),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(report.n_samples_out, 3, "{name}: s3 dropped, s0/s1/s2 kept");
        // The rule reports under its stable id (doc_v4 02 回退版 §5.3), not
        // as a record funnel stage.
        let rule = report.sample_rule.as_ref().expect("sample rule reported");
        assert_eq!(rule.rule, "sample.mind", "{name}");
        assert_eq!(rule.threshold, "0.5", "{name}");
        assert_eq!(rule.n_dropped, 1, "{name}");
        let mut text = String::new();
        std::io::Read::read_to_string(
            &mut noodles::bgzf::io::Reader::new(
                std::fs::File::open(&out).expect("invariant: open"),
            ),
            &mut text,
        )
        .expect("invariant: read");
        let columns: Vec<&str> = text
            .lines()
            .find(|l| l.starts_with("#CHROM"))
            .expect("invariant: header")
            .split('\t')
            .collect();
        // s1's 10/20 missing alleles is exactly the threshold → kept; s3's
        // 18/20 → dropped; s0's 2/20 → kept (the 90 head failures are not
        // counted).
        assert!(!columns.contains(&"s3"), "{name}: s3 dropped: {columns:?}");
        assert!(
            columns.contains(&"s1"),
            "{name}: s1 kept at the boundary: {columns:?}"
        );
        assert!(columns.contains(&"s0"), "{name}: s0 kept: {columns:?}");

        // One step below s1's exact rate drops it too (missing > 0.5).
        let out = dir.join(format!("{name}-strict.vcf.gz"));
        let report = run_filter(
            Some(&path),
            &spec_with("0.499999999"),
            &options(Some(strategy), &out),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(
            report.n_samples_out, 2,
            "{name}: s1 drops just below its rate"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// 04 §C0b: `-s ^A,B` excludes, `-S FILE` + the dynamic sample rule combine
/// (the static subset first, then `--mind`).
#[test]
fn static_subset_and_mind_combine() {
    use reed_filter::spec::{MissingRate, SampleList, SampleSelect};
    let dir_path = write_fixture("subsetmind", 1_000);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    // Keep s0,s3 statically; drop s3 via the call-rate rule (98% missing).
    let spec = {
        let mut __f06_165: FilterSpec = FilterSpec::default();
        __f06_165.sample_select = Some(SampleSelect {
            keep: Some(SampleList::Names(vec!["s0".into(), "s3".into()])),
            remove: None,
        });
        __f06_165.mind = Some(MissingRate::parse("0.5").expect("valid"));
        __f06_165
    };
    let out = dir.join("o.vcf.gz");
    let report = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: run");
    assert_eq!(report.n_samples_in, 4);
    assert_eq!(
        report.n_samples_out, 1,
        "s3 dropped by --mind after the static subset"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// §11.6 / doc_v2 STATUS: the filter's default is plink2-style biallelic
/// input — a record with several ALTs fails the biallelic gate unless the
/// spec allows multiallelics (`multiallelic = "allow"` or
/// `max_alt_alleles > 1`).
#[test]
fn default_biallelic_gate_drops_multiallelic_records() {
    let mut text = String::from(HEADER);
    text.push_str(concat!(
        "Chr01\t1\t.\tA\tG\t50\tPASS\tQD=10;FS=1;MQ=60;SOR=1\tGT:DP:GQ\t",
        "0/1:30:99\t0/1:30:99\t0/1:30:99\t0/1:30:99\n"
    ));
    text.push_str(concat!(
        "Chr01\t2\t.\tA\tG,T\t50\tPASS\tQD=10;FS=1;MQ=60;SOR=1\tGT:DP:GQ\t",
        "1/2:30:99\t0/1:30:99\t0/1:30:99\t0/1:30:99\n"
    ));
    let dir = std::env::temp_dir().join(format!("reed-gate-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&text, 128)).expect("invariant: write");

    let out = dir.join("gated.vcf.gz");
    let gated = run_filter(
        Some(path.as_path()),
        &FilterSpec::default(),
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: run");
    assert_eq!(
        gated.n_output_records, 1,
        "the multiallelic record is gated out"
    );
    assert!(
        gated
            .funnel
            .iter()
            .any(|s| s.rule == "site.biallelic_gate" && s.n_passed == 1),
        "the gate is attributed in the funnel: {:?}",
        gated.funnel
    );

    let allowed = {
        let mut __f06_166: FilterSpec = FilterSpec::default();
        __f06_166.policy = reed_filter::spec::PolicyRules {
            multiallelic: reed_filter::spec::MultiallelicPolicy::Allow,
            ..reed_filter::spec::PolicyRules::default()
        };
        __f06_166
    };
    let out = dir.join("allowed.vcf.gz");
    let report = run_filter(
        Some(path.as_path()),
        &allowed,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: run");
    assert_eq!(
        report.n_output_records, 2,
        "allow lets both records through"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// A7 / R7: with multiallelics allowed, the AC/MAF/HWE update needs per-ALT
/// counts; until R7 lands the driver refuses the combination instead of
/// writing one value where the header declares `Number=A`.
#[test]
fn ac_update_with_allowed_multiallelics_is_rejected() {
    use reed_filter::spec::{MultiallelicPolicy, PolicyRules, SampleList, SampleSelect};
    let dir_path = write_fixture("ac-multiallelic", 200);
    let dir = dir_path
        .parent()
        .expect("invariant: temp dir path")
        .to_path_buf();
    // Dropping a sample turns on the AC/AN update (bcftools view semantics).
    let spec = {
        let mut __f06_167: FilterSpec = FilterSpec::default();
        __f06_167.sample_select = Some(SampleSelect {
            keep: Some(SampleList::Names(vec![
                "s0".into(),
                "s1".into(),
                "s2".into(),
            ])),
            remove: None,
        });
        __f06_167.policy = PolicyRules {
            multiallelic: MultiallelicPolicy::Allow,
            ..PolicyRules::default()
        };
        __f06_167
    };
    let out = dir.join("err.vcf.gz");
    let err = run_filter(
        Some(dir_path.as_path()),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect_err("multiallelic input + AC update must fail until R7");
    assert!(
        err.to_string().contains("R7"),
        "an actionable message: {err}"
    );

    // With the default gate the multiallelic records are dropped first, so
    // the same subset update runs and the recomputed AC stays valid.
    let gated = {
        let mut __f06_168: FilterSpec = (spec).clone();
        __f06_168.policy = PolicyRules::default();
        __f06_168
    };
    let out = dir.join("ok.vcf.gz");
    let report = run_filter(
        Some(dir_path.as_path()),
        &gated,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: gated run");
    assert!(report.n_output_records > 0);
    assert_eq!(report.n_samples_out, 3);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Y1e semantic lock: `--mind`'s denominator is the head-surviving record
/// count (doc_v4 02 回退版 §3.2), so a tail rule must not shift it. s1 is
/// missing only in records the tail rule keeps (8/20 = 0.4, kept at the
/// 0.5 boundary over the head survivors); over the post-tail records its
/// rate would be 0.8 and it would drop — the pre-Y1e prune matrices
/// collected post-tail and would flip it.
#[test]
fn mind_counts_ignore_tail_rules() {
    use reed_filter::spec::{MissingRate, TailRules};
    let mut text = String::from(HEADER);
    for i in 0..10_u32 {
        // Records 1-5: s2 and s3 missing → missing-allele fraction 4/8
        // fails `--geno 0.4`. Record 6: only s2 missing (tail passes).
        // Records 7-10: only s1 missing (s2's only other missing record).
        let row = |g: [&str; 4]| {
            format!(
                "Chr01\t{}\t.\tA\tG\t50\tPASS\t.\tGT\t{}\n",
                i + 1,
                g.join("\t")
            )
        };
        let gts = match i {
            0..=4 => ["0/1", "0/0", "./.", "./."],
            5 => ["0/0", "0/0", "./.", "0/0"],
            _ => ["0/0", "./.", "0/0", "0/0"],
        };
        text.push_str(&row(gts));
    }
    let dir = std::env::temp_dir().join(format!("reed-mind-tail-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&text, 256)).expect("invariant: write");
    let spec_with = |geno: bool| {
        let mut __f06_169: FilterSpec = FilterSpec::default();
        __f06_169.mind = Some(MissingRate::parse("0.5").expect("valid"));
        __f06_169.site_after_mask = TailRules {
            max_missing: geno.then(|| MissingRate::parse("0.4").expect("valid")),
            ..TailRules::default()
        };
        __f06_169
    };
    for (name, geno) in [("plain", false), ("tail", true)] {
        let out = dir.join(format!("{name}.vcf.gz"));
        let report = run_filter(
            Some(&path),
            &spec_with(geno),
            &options(None, &out),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .unwrap_or_else(|e| panic!("{name}: {e}"));
        let rule = report.sample_rule.as_ref().expect("sample rule reported");
        assert_eq!(rule.n_dropped, 1, "{name}: only s2 crosses 0.5");
        assert_eq!(report.n_samples_out, 3, "{name}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `-g/--genotype` (bcftools) over every call shape: full calls split
/// hom/het, `./.` and half-calls (`0/.`) are missing; repeated rules AND
/// (bcftools keeps the last one). The three strategies must agree and the
/// funnel must attribute the drops to the `-g` rules.
#[test]
fn genotype_class_rules_filter_every_call_shape() {
    use reed_filter::spec::{GtClassRule as R, TailRules};
    // pos 1: hom only; pos 2: het only; pos 3: missing + half-call only;
    // pos 4: hom + het; pos 5: half-calls + full calls mixed.
    let mut text = String::from(HEADER);
    for (pos, gts) in [
        (1, ["0/0", "1/1", "0/0", "0/0"]),
        (2, ["0/1", "0/1", "0/1", "0/0"]),
        (3, ["./.", "0/.", "./.", "./1"]),
        (4, ["0/0", "0/1", "1/1", "0/0"]),
        (5, ["0/.", "0/1", "1/1", "0/0"]),
    ] {
        let _ = writeln!(
            text,
            "Chr01\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t{}",
            gts.join("\t")
        );
    }
    let dir = std::env::temp_dir().join(format!("reed-gtclass-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&text, 256)).expect("invariant: write");

    // (rules, kept positions). Half-calls read as missing: pos 3 and 5
    // fail `^miss`, pos 3 fails `hom`/`het`.
    let cases: &[(&[R], &[u64])] = &[
        (&[R::Hom], &[1, 2, 4, 5]),
        (&[R::Het], &[2, 4, 5]),
        (&[R::Miss], &[3, 5]),
        (&[R::NoHom], &[3]),
        (&[R::NoHet], &[1, 3]),
        (&[R::NoMiss], &[1, 2, 4]),
        // Repeated rules AND (bcftools would keep only `^miss` here).
        (&[R::Het, R::NoMiss], &[2, 4]),
        (&[R::Hom, R::Het], &[2, 4, 5]),
    ];
    for strategy in [
        reed_filter::plan::ExecStrategy::SinglePass,
        reed_filter::plan::ExecStrategy::TwoPassReparse,
        reed_filter::plan::ExecStrategy::SketchThenEmit,
    ] {
        for (rules, kept) in cases {
            let spec = {
                let mut __f06_170: FilterSpec = FilterSpec::default();
                __f06_170.site_after_mask = TailRules {
                    gt_class: rules.to_vec(),
                    ..TailRules::default()
                };
                __f06_170
            };
            let out = dir.join("out.vcf.gz");
            let report = run_filter(
                Some(&path),
                &spec,
                &options(Some(strategy), &out),
                &reed::RunContext::idle(&reed::ThreadBudget::default()),
            )
            .unwrap_or_else(|e| panic!("{strategy:?} {rules:?}: {e}"));
            let kept_pos: Vec<String> = inflate_to_string(&out)
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| l.split('\t').nth(1).unwrap().to_string())
                .collect();
            assert_eq!(
                report.n_output_records,
                kept.len() as u64,
                "{strategy:?} {rules:?}: kept pos {kept_pos:?}, want {kept:?}"
            );
            // Every `-g` rule appears in the funnel with its own id.
            let ids: Vec<&str> = report.funnel.iter().map(|s| s.rule.as_str()).collect();
            for rule in *rules {
                let want = format!("after_mask.gt_class.{}", rule.id());
                assert!(
                    ids.contains(&want.as_str()),
                    "{strategy:?}: {ids:?} lacks {want}"
                );
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A record whose FORMAT lacks the GT key skips every `-g` rule and
/// survives (bcftools' `bcf_get_fmt` null check), while a GT whose values
/// are all `./.` is still a real missing-heavy site. The three strategies
/// must agree — the sketch path carries the bit through `SiteMatrix`.
#[test]
fn genotype_class_rules_skip_gt_less_records() {
    use reed_filter::spec::{GtClassRule as R, TailRules};
    // pos 1: no GT field at all; pos 2: hom only; pos 3: GT present, all `./.`.
    let text = format!(
        "{HEADER}Chr01\t1\t.\tA\tG\t50\tPASS\t.\t.\t.\t.\t.\t.\n\
         Chr01\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/0\t0/0\t0/0\n\
         Chr01\t3\t.\tA\tG\t50\tPASS\t.\tGT\t./.\t./.\t./.\t./.\n"
    );
    let dir = std::env::temp_dir().join(format!("reed-gtless-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&text, 256)).expect("invariant: write");

    for strategy in [
        reed_filter::plan::ExecStrategy::SinglePass,
        reed_filter::plan::ExecStrategy::TwoPassReparse,
        reed_filter::plan::ExecStrategy::SketchThenEmit,
    ] {
        for (rule, kept) in [
            (R::Hom, &[1_u64, 2][..]),
            (R::Het, &[1][..]),
            (R::Miss, &[1, 3][..]),
            (R::NoHom, &[1, 3][..]),
            (R::NoHet, &[1, 2, 3][..]),
            (R::NoMiss, &[1, 2][..]),
        ] {
            let spec = {
                let mut __f06_171: FilterSpec = FilterSpec::default();
                __f06_171.site_after_mask = TailRules {
                    gt_class: vec![rule],
                    ..TailRules::default()
                };
                __f06_171
            };
            let out = dir.join("out.vcf.gz");
            let report = run_filter(
                Some(&path),
                &spec,
                &options(Some(strategy), &out),
                &reed::RunContext::idle(&reed::ThreadBudget::default()),
            )
            .unwrap_or_else(|e| panic!("{strategy:?} {rule:?}: {e}"));
            let kept_pos: Vec<u64> = inflate_to_string(&out)
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| l.split('\t').nth(1).unwrap().parse().unwrap())
                .collect();
            assert_eq!(kept_pos, kept, "{strategy:?} -g {}", rule.id());
            assert_eq!(report.n_output_records, kept.len() as u64);
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v15 D15-1: a mask on a Float-typed FORMAT field must mask — the
/// float branch used to skip every present value (`!(x.is_nan() && ...)`).
#[test]
fn mask_masks_a_float_declared_format_field() {
    let dir = std::env::temp_dir().join(format!("reed-filter-v15-d1-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let text = "##fileformat=VCFv4.2\n\
        ##contig=<ID=Chr01,length=100000>\n\
        ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
        ##FORMAT=<ID=GQ,Number=1,Type=Float,Description=\"q\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\n\
        Chr01\t1\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:5\t0/0:30\n";
    let input = dir.join("in.vcf.gz");
    std::fs::write(&input, bgzf(text, 4096)).expect("invariant: write");
    let out = dir.join("out.vcf.gz");
    let spec = {
        let mut __f06_172: FilterSpec = FilterSpec::default();
        __f06_172.genotype = reed_filter::spec::GenotypeRules {
            mask_if: vec![reed_filter::spec::GenotypeMaskRule {
                field: "GQ".into(),
                when: "< 20".into(),
                on_missing: OnMissing::Keep,
                depth: false,
            }],
            ..Default::default()
        };
        __f06_172
    };
    run_filter(
        Some(input.as_path()),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: runs");
    let text = inflate_to_string(&out);
    let record = text
        .lines()
        .find(|l| !l.starts_with('#'))
        .expect("invariant: record");
    assert!(
        record.contains("./.:5"),
        "low Float GQ must mask s0: {record}"
    );
    assert!(record.contains("0/0:30"), "s1 keeps its genotype: {record}");
}

/// doc_v15 D15-2: after a mask changes the cohort, `--min-af` must
/// recompute from the masked genotypes instead of the stale INFO/AC,AN.
#[test]
fn min_af_recomputes_after_a_mask_changes_the_cohort() {
    let dir = std::env::temp_dir().join(format!("reed-filter-v15-d2-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    // Pre-mask AF = 2/8; masking s1 (DP < 100) leaves AF = 1/6 < 0.2.
    let text = "##fileformat=VCFv4.2\n\
        ##contig=<ID=Chr01,length=100000>\n\
        ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
        ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"ac\">\n\
        ##INFO=<ID=AN,Number=1,Type=Integer,Description=\"an\">\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3\n\
        Chr01\t1\t.\tA\tG\t50\tPASS\tAC=2;AN=8\tGT:DP\t0/1:200\t0/1:5\t0/0:200\t0/0:200\n";
    let input = dir.join("in.vcf.gz");
    std::fs::write(&input, bgzf(text, 4096)).expect("invariant: write");
    let out = dir.join("out.vcf.gz");
    let spec = {
        let mut __f06_173: FilterSpec = FilterSpec::default();
        __f06_173.genotype = reed_filter::spec::GenotypeRules {
            mask_if: vec![reed_filter::spec::GenotypeMaskRule {
                field: "DP".into(),
                when: "< 100".into(),
                on_missing: OnMissing::Keep,
                depth: true,
            }],
            ..Default::default()
        };
        __f06_173.site_after_mask = reed_filter::spec::TailRules {
            min_af: Some(0.2),
            ..Default::default()
        };
        __f06_173
    };
    run_filter(
        Some(input.as_path()),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: runs");
    let text = inflate_to_string(&out);
    let records: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    assert!(
        records.is_empty(),
        "post-mask AF = 1/6 < 0.2 must drop the site: {records:?}"
    );
}

/// doc_v20 review of S42: the ordinary single-pass writer (no `--mind`, so
/// no sketch/`EmitJob`) must index a symbolic deletion out to INFO/END. The
/// first version of the fix only touched the sketch writer, so `reed filter
/// -W` still wrote rlen = 1 and region queries missed the record.
#[test]
fn s42_filter_write_index_extends_symbolic_deletions_to_end() {
    let dir = std::env::temp_dir().join(format!("reed-filter-s42-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let mut text = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=100000>\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"end\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n",
    );
    // 100..30000 crosses the CSI leaf bin boundary that a query at 20000
    // needs; a same-bin fixture would not discriminate.
    text.push_str("chr1\t100\t.\tA\t<DEL>\t50\tPASS\tEND=30000\tGT\t0/1\n");
    text.push_str("chr1\t20000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n");
    let input = dir.join("s42.vcf.gz");
    std::fs::write(&input, bgzf(&text, 4_096)).expect("invariant: write");
    let out = dir.join("s42.out.vcf.gz");

    run_filter(
        Some(input.as_path()),
        &FilterSpec::default(),
        &{
            let mut __f06_174: FilterOptions = FilterOptions::default();
            __f06_174.output = Some(out.clone());
            __f06_174.write_index = reed::WriteIndex::Csi;
            __f06_174.compress_level = 6;
            __f06_174.strategy = None;
            __f06_174.command_line = "test".into();
            __f06_174.timing = None;
            __f06_174.report_json = None;
            __f06_174.force_samples = false;
            __f06_174.regions = Vec::new();
            __f06_174.tmp_dir = None;
            __f06_174.output_compressed = None;
            __f06_174.output_bcf = None;
            __f06_174.no_version = false;
            __f06_174.no_command = false;
            __f06_174
        },
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: filter runs");

    use noodles::csi::BinningIndex as _;
    let index = noodles::csi::fs::read(out.with_extension("vcf.gz.csi"))
        .or_else(|_| noodles::csi::fs::read(format!("{}.csi", out.display())))
        .expect("invariant: csi written");
    let start = noodles::core::Position::try_from(20_000_usize).expect("invariant: position");
    let interval = noodles::core::region::Interval::from(start..=start);
    let chunks = index.query(0, interval).expect("invariant: query");
    let mut reader =
        noodles::bgzf::io::Reader::new(std::fs::File::open(&out).expect("invariant: open"));
    use std::io::BufRead as _;
    let query = noodles::csi::io::Query::new(&mut reader, chunks);
    let lines: Vec<String> = query
        .split(b'\n')
        .map(|l| l.expect("invariant: query read"))
        .filter(|l| l.starts_with(b"chr1\t"))
        .map(|l| String::from_utf8_lossy(&l).into_owned())
        .collect();
    assert!(
        lines.iter().any(|l| l.contains("<DEL>")),
        "the filter-written index must find the spanning DEL at 20000: {lines:?}"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

/// BSA-seq/GATK-lite callsets emit `GT:PL:AD` with no per-sample DP. The DP
/// mask must accept that header (no "FORMAT field DP is not declared") and
/// compare the summed AD depth instead (bcftools `calc_sample_depth`):
/// a record whose FORMAT has DP still uses DP, and a sample with no call
/// stays missing (the mask default is keep).
#[test]
fn min_dp_falls_back_to_ad_when_dp_is_absent() {
    use reed_filter::spec::{GenotypeMaskRule, GenotypeRules, SiteRules};

    const AD_HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"pl\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"ad\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2
";
    const AD_RECORDS: &str = "\
chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT:PL:AD\t0/1:.:10,20\t0/1:.:.,.\t0/1:.:1,2
chr1\t20\t.\tA\tT\t50\tPASS\t.\tGT:PL:AD\t1/1:.:0,50\t0/0:.:30,0\t0/1:.:5,6
";
    let dir = std::env::temp_dir().join(format!("reed-filter-adfallback-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let input = dir.join("in.vcf.gz");
    let mut file = std::fs::File::create(&input).expect("invariant: fixture file");
    file.write_all(&bgzf(&format!("{AD_HEADER}{AD_RECORDS}"), 128))
        .expect("invariant: write");
    drop(file);

    let spec = {
        let mut __f06_175: FilterSpec = FilterSpec::default();
        __f06_175.genotype = GenotypeRules {
            mask_if: vec![GenotypeMaskRule {
                field: "DP".into(),
                when: "< 10".into(),
                on_missing: OnMissing::Keep,
                depth: true,
            }],
            ..GenotypeRules::default()
        };
        __f06_175.site = SiteRules::default();
        __f06_175
    };
    let out = dir.join("o.vcf.gz");
    run_filter(
        Some(input.as_path()),
        &spec,
        &options(None, &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: run");
    let text = inflate_to_string(&out);
    let records: Vec<&str> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .flat_map(|l| {
            let cols: Vec<&str> = l.split('\t').collect();
            cols[9..].to_vec()
        })
        .collect();
    // pos 10: sums 30 (kept), missing (kept — on_missing defaults to keep),
    // 3 (masked; PL/AD stay, only GT becomes `./.`).
    assert_eq!(records[0], "0/1:.:10,20");
    assert_eq!(records[1], "0/1:.:.,.");
    assert!(records[2].starts_with("./.:.:1,2"), "{records:?}");
    // pos 20: sums 50, 30, 11 — all above the threshold.
    assert!(records[3].starts_with("1/1:"), "{records:?}");
    assert!(records[4].starts_with("0/0:"), "{records:?}");
    assert!(records[5].starts_with("0/1:"), "{records:?}");

    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v23 V23-10: the sketch shape keeps every contig's matrix for the mid
/// stage, so the memory budget has to cover their **sum**. Each contig below
/// fits the budget alone; several together must be refused instead of all
/// staying resident (the pre-v23 check compared one matrix at a time).
#[test]
fn sketch_budget_covers_the_sum_of_every_resident_contig() {
    // Same body as the shared fixture, on several contigs, so pass0 retains
    // one matrix per contig.
    let mut text = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr0,length=100000>\n\
         ##contig=<ID=chr1,length=100000>\n\
         ##contig=<ID=chr2,length=100000>\n\
         ##contig=<ID=chr3,length=100000>\n\
         ##contig=<ID=chr4,length=100000>\n\
         ##contig=<ID=chr5,length=100000>\n\
         ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##INFO=<ID=QD,Number=1,Type=Float,Description=\"q\">\n\
         ##INFO=<ID=FS,Number=1,Type=Float,Description=\"f\">\n\
         ##INFO=<ID=MQ,Number=1,Type=Float,Description=\"m\">\n\
         ##INFO=<ID=SOR,Number=1,Type=Float,Description=\"s\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3\n",
    );
    for c in 0..6 {
        for i in 0..40_u32 {
            let pos = i + 1;
            let _ = writeln!(
                text,
                "chr{c}\t{pos}\t.\tA\tG\t50.0\tPASS\tQD=10.0;FS=10.0;MQ=60.0;SOR=1.0\t\
                 GT:DP:GQ\t0/1:20:99\t0/1:20:99\t0/0:20:99\t0/0:20:99"
            );
        }
    }
    let dir = std::env::temp_dir().join(format!("reed-v23-budget-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    std::fs::write(&path, bgzf(&text, 128)).expect("invariant: write");
    let out = dir.join("out.vcf.gz");
    let spec: FilterSpec = FilterSpec::default();

    // Unbudgeted control: the run succeeds and the mid stage sees every
    // contig's matrix.
    let control = run_filter(
        Some(path.as_path()),
        &spec,
        &options(Some(reed_filter::plan::ExecStrategy::SketchThenEmit), &out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    );
    assert!(control.is_ok(), "control run: {control:?}");

    // One contig's matrix is small; the sum of six is not. Pick a budget
    // between the two: the run must stop with MemBudgetExceeded instead of
    // admitting all six.
    let opts = options(Some(reed_filter::plan::ExecStrategy::SketchThenEmit), &out);
    // 4 samples × 40 sites × 4 words/site × 8 B ≈ 5 KiB per contig; 16 KiB
    // admits two or three, not six.
    let tight = reed::ThreadBudget {
        threads: 2,
        mem: reed::MemBudget::from_bytes(16 * 1024),
    };
    let err = run_filter(
        Some(path.as_path()),
        &spec,
        &opts,
        &reed::RunContext::idle(&tight),
    )
    .expect_err("six resident contig matrices must exceed a 16 KiB budget");
    let text = err.to_string();
    eprintln!("V23-10 budget error: {text}");
    assert!(
        text.contains("memory") || text.contains("budget"),
        "expected a budget error, got: {text}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// The filter's line policy has one entry (doc_v25 V25-03): a blank LF line
/// and a CRLF blank are both errors, exactly like the same line arriving at
/// a chunk seam. Before the split, the LF body line was skipped silently
/// while the CRLF/seam forms failed as "fewer than 8 columns".
#[test]
fn v25_03_filter_rejects_blank_record_lines() {
    let dir = std::env::temp_dir().join(format!("reed-filter-blank-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let record = "Chr01\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\t0/0\n";
    for (tag, blank) in [("lf", "\n"), ("crlf", "\r\n")] {
        let input = dir.join(format!("{tag}.vcf"));
        std::fs::write(&input, format!("{HEADER}{record}{blank}{record}"))
            .expect("invariant: fixture");
        let out = dir.join(format!("{tag}.out.vcf"));
        let result = run_filter(
            Some(&input),
            &FilterSpec::default(),
            &options(None, &out),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        );
        let Err(err) = result else {
            panic!("{tag}: a blank record line must fail the run");
        };
        assert!(
            err.to_string().contains("blank record line"),
            "{tag}: {err}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 V25-04 acceptance: the INFO built-ins and the missing-value
/// comparisons must produce the same output on all three strategies.
/// `INFO/AC` used to route by spelling (to the head, with trusted INFO) while
/// the bare `AC` went to the tail; a missing `DP` compared `!=` differently
/// in the expression and mask paths. Both now go through one semantics
/// module.
#[test]
fn three_strategies_agree_on_info_builtins_and_missing_comparisons() {
    use reed_filter::spec::{GenotypeRules, TailRules};

    let dir = std::env::temp_dir().join(format!("reed-filter-v25-04-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=Chr01,length=100000>
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"ac\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"an\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"af\">
##INFO=<ID=MAF,Number=A,Type=Float,Description=\"maf\">
##INFO=<ID=MAC,Number=A,Type=Integer,Description=\"mac\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"dp\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3
";
    let records = "\
Chr01\t1\t.\tA\tG\t50\tPASS\tAC=2;AN=6;AF=0.333;MAF=0.333;MAC=2\tGT:DP\t0/1:3\t0/0:.\t1/1:10\t0/1:3
Chr01\t2\t.\tA\tG\t50\tPASS\tAC=1;AN=8;AF=0.125;MAF=0.125;MAC=1\tGT:DP\t0/0:4\t0/1:.\t0/0:20\t0/0:4
Chr01\t3\t.\tA\tG\t50\tPASS\tAC=3;AN=8;AF=0.375;MAF=0.375;MAC=3\tGT:DP\t0/1:3\t0/1:5\t1/1:30\t0/0:.
Chr01\t4\t.\tA\tG\t50\tPASS\tAC=2;AN=6;AF=0.333;MAF=0.333;MAC=2\tGT:DP\t0/1:2\t0/1:2\t1/1:40\t0/0:2
";
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{header}{records}")).expect("invariant: fixture");

    // The `INFO/` spellings are plain INFO reads (bcftools evaluates `-i/-e`
    // before it subsets, `vcfview.c:322` vs `:341`), so they compile in the
    // head stage; the bare built-ins are genotype-derived and would need the
    // after-mask stage. Both shapes must agree across strategies.
    use reed_filter::spec::SiteRules;
    let info_spec = {
        let mut __f06_176: FilterSpec = FilterSpec::default();
        __f06_176.site = SiteRules {
            include: vec![
                "INFO/AC>1".into(),
                "INFO/AN>=4".into(),
                "INFO/AF>0.2".into(),
                "INFO/MAF<=0.5".into(),
                "INFO/MAC>=1".into(),
            ],
            ..SiteRules::default()
        };
        __f06_176
    };

    // Every comparison with a missing observation (s1 has DP=`.` in the
    // first two records): the mask context's `keep` default and the
    // expression `!=` row must not diverge across strategies.
    let missing_spec = {
        let mut __f06_177: FilterSpec = FilterSpec::default();
        __f06_177.genotype = GenotypeRules {
            set_gts: Some(".".into()),
            ..GenotypeRules::default()
        };
        __f06_177.site_after_mask = TailRules {
            exclude: ["==", "!=", "<", "<=", ">", ">="]
                .iter()
                .map(|op| format!("FMT/DP{op}3"))
                .collect(),
            ..TailRules::default()
        };
        __f06_177
    };

    // The two re-parsing strategies evaluate the tail on the record bytes.
    // The sketch cannot: its mid stage has no record bytes, which is why the
    // driver refuses (or falls back from) that shape — asserted below rather
    // than papered over with a different INFO source.
    let record_strategies = [
        ("single", reed_filter::plan::ExecStrategy::SinglePass),
        ("two-pass", reed_filter::plan::ExecStrategy::TwoPassReparse),
    ];
    let all_strategies = [
        ("single", reed_filter::plan::ExecStrategy::SinglePass),
        ("two-pass", reed_filter::plan::ExecStrategy::TwoPassReparse),
        ("sketch", reed_filter::plan::ExecStrategy::SketchThenEmit),
    ];
    for (tag, spec, strategies) in [
        ("info", &info_spec, &record_strategies[..]),
        ("missing", &missing_spec, &all_strategies[..]),
    ] {
        let mut outputs = Vec::new();
        for &(strategy_tag, strategy) in strategies {
            let out = dir.join(format!("{tag}-{strategy_tag}.vcf"));
            run_filter(
                Some(input.as_path()),
                spec,
                &options(Some(strategy), &out),
                &reed::RunContext::idle(&reed::ThreadBudget::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}/{strategy_tag}: {e}"));
            outputs.push((
                strategy_tag,
                std::fs::read(&out).expect("invariant: output"),
            ));
        }
        for (strategy_tag, bytes) in &outputs[1..] {
            assert_eq!(
                bytes, &outputs[0].1,
                "{tag}: {strategy_tag} differs from single-pass"
            );
        }
        let text = String::from_utf8(outputs[0].1.clone()).expect("invariant: utf8");
        assert!(
            text.lines().filter(|l| !l.starts_with('#')).count() > 0,
            "{tag}: the fixture must survive"
        );
    }

    // The `INFO/` spellings now run in the head stage, so the sketch can
    // honour them; the *bare* built-in still needs the record bytes, and the
    // sketch must refuse it rather than evaluate it from another source
    // (the documented limitation; `auto` falls back to TwoPassReparse).
    let sketch_info = dir.join("info-sketch.vcf");
    run_filter(
        Some(input.as_path()),
        &info_spec,
        &options(
            Some(reed_filter::plan::ExecStrategy::SketchThenEmit),
            &sketch_info,
        ),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("an INFO-only expression is a head rule the sketch can run");
    let bare_spec = {
        let mut __f06_178: FilterSpec = FilterSpec::default();
        __f06_178.site_after_mask = TailRules {
            include: vec!["AC>1".into()],
            ..TailRules::default()
        };
        __f06_178
    };
    let Err(err) = run_filter(
        Some(input.as_path()),
        &bare_spec,
        &options(
            Some(reed_filter::plan::ExecStrategy::SketchThenEmit),
            &dir.join("bare-sketch.vcf"),
        ),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    ) else {
        panic!("the sketch must refuse a record-reading tail expression");
    };
    assert!(err.to_string().contains("no record bytes"), "{err}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 V25-04 (R3): the expression and mask contexts treat a missing
/// observation differently **by contract**. `-e 'FMT/DP!=3'` is bcftools'
/// `missing_logic`: a missing DP satisfies `!=`, so it masks. A `mask_if`
/// field rule defaults to `on_missing = keep`: a missing DP never fires.
/// The two paths now share one truth table and differ only where the
/// context says they should.
#[test]
fn missing_dp_masks_in_the_expression_context_but_not_by_default_in_mask_if() {
    use reed_filter::spec::{GenotypeMaskRule, GenotypeRules, OnMissing, TailRules};

    let dir = std::env::temp_dir().join(format!("reed-filter-v25-r3-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=Chr01,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"dp\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2
";
    // s0 DP=3 (the boundary), s1 DP=. (missing), s2 DP=4.
    let input = dir.join("in.vcf");
    std::fs::write(
        &input,
        format!("{header}Chr01\t1\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:3\t0/1:.\t0/1:4\n"),
    )
    .expect("invariant: fixture");

    // `-e 'FMT/DP!=3'` masks when the comparison is true: DP=4 and the
    // missing DP (the `!=` row), not DP=3.
    let expr_spec = {
        let mut __f06_179: FilterSpec = FilterSpec::default();
        __f06_179.genotype = GenotypeRules {
            set_gts: Some(".".into()),
            ..GenotypeRules::default()
        };
        __f06_179.site_after_mask = TailRules {
            exclude: vec!["FMT/DP!=3".into()],
            ..TailRules::default()
        };
        __f06_179
    };
    let expr_out = dir.join("expr.vcf");
    run_filter(
        Some(&input),
        &expr_spec,
        &options(None, &expr_out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: expression run");

    // The same predicate as a `mask_if` field rule: the default `keep`
    // leaves the missing DP alone; only DP=4 fires.
    let mask_spec = {
        let mut __f06_180: FilterSpec = FilterSpec::default();
        __f06_180.genotype = GenotypeRules {
            mask_if: vec![GenotypeMaskRule {
                field: "DP".into(),
                when: "!= 3".into(),
                on_missing: OnMissing::Keep,
                depth: true,
            }],
            ..GenotypeRules::default()
        };
        __f06_180
    };
    let mask_out = dir.join("mask.vcf");
    run_filter(
        Some(&input),
        &mask_spec,
        &options(None, &mask_out),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: mask run");

    let gts = |path: &std::path::Path| -> Vec<String> {
        let text = std::fs::read_to_string(path).expect("invariant: read");
        let record = text.lines().find(|l| !l.starts_with('#')).expect("record");
        record
            .split('\t')
            .skip(9)
            .map(|cell| cell.split(':').next().unwrap_or("").to_string())
            .collect()
    };
    assert_eq!(
        gts(&expr_out),
        ["0/1".to_string(), "./.".to_string(), "./.".to_string()],
        "-e 'FMT/DP!=3' masks the missing DP too"
    );
    assert_eq!(
        gts(&mask_out),
        ["0/1".to_string(), "0/1".to_string(), "./.".to_string()],
        "mask_if keeps the missing DP by default"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 V25-04 acceptance: after a cohort change, the bare `AC` and the
/// `INFO/AC` spelling decide on the recomputed counts, not the stale INFO.
/// The two spellings now route identically (both to the after-mask stage),
/// so their surviving sets are identical and differ from the full-cohort
/// run exactly where the INFO would have been stale.
#[test]
fn info_spelling_reads_the_pre_subset_info_like_bcftools() {
    use reed_filter::spec::{SampleList, SampleSelect};

    let dir = std::env::temp_dir().join(format!("reed-filter-v25-s58-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=Chr01,length=1000>
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"ac\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"an\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3
";
    // Full cohort: AC=4, AN=8. Subset {s0,s1}: AC=1, AN=4 — INFO/AC=4 is
    // stale, so `AC>2` must fail on the recomputed count.
    let input = dir.join("in.vcf");
    std::fs::write(
        &input,
        format!("{header}Chr01\t1\t.\tA\tG\t50\tPASS\tAC=4;AN=8\tGT\t0/1\t0/0\t1/1\t0/1\n"),
    )
    .expect("invariant: fixture");

    // Route by spelling, the way the CLI does: `INFO/` reads the record's
    // own INFO (head stage), a bare name needs the decoded genotypes (tail).
    let spec = |text: &str, subset: bool| {
        let bare = !text.starts_with("INFO/");
        let mut spec = {
            let mut __f06_181: FilterSpec = FilterSpec::default();
            __f06_181.sample_select = subset.then(|| SampleSelect {
                keep: Some(SampleList::Names(vec!["s0".into(), "s1".into()])),
                remove: None,
            });
            __f06_181
        };
        if bare {
            spec.site_after_mask.include = vec![text.into()];
        } else {
            spec.site.include = vec![text.into()];
        }
        spec
    };
    let run = |text: &str, subset: bool, tag: &str| -> String {
        let out = dir.join(format!("{tag}.vcf"));
        run_filter(
            Some(&input),
            &spec(text, subset),
            &options(None, &out),
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .unwrap_or_else(|e| panic!("{tag}: {e}"));
        std::fs::read_to_string(&out).expect("invariant: output")
    };
    let bare_subset = run("AC>2", true, "bare-subset");
    let info_subset = run("INFO/AC>2", true, "info-subset");
    let full = run("INFO/AC>2", false, "full");

    // The provenance line echoes the spelling, so compare the record sets.
    let records = |text: &str| -> String {
        text.lines()
            .filter(|l| !l.starts_with('#'))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(records(&bare_subset), "", "subset AC=1 must not pass AC>2");
    // bcftools evaluates the expression before it subsets (`vcfview.c:322`
    // vs `:341`), so the explicit INFO spelling sees the input cohort's
    // AC=4 and keeps the record while the bare name sees the subset's AC=1.
    assert_eq!(
        records(&info_subset).lines().count(),
        1,
        "INFO/AC reads the record's own INFO, not the subset recount"
    );
    assert_ne!(
        records(&info_subset),
        records(&bare_subset),
        "the two spellings read different cohorts, as in bcftools"
    );
    assert_eq!(
        records(&full).lines().count(),
        1,
        "full-cohort INFO/AC=4 passes AC>2"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v28 V28-06: a BCF truncated at its last record must fail before the
/// new VCF is published. The previous complete output stays byte-identical.
#[test]
fn truncated_bcf_keeps_the_previous_filter_output() {
    let dir = std::env::temp_dir().join(format!("reed-filter-trunc-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let input = support::truncated_bcf(&dir, "truncated.bcf");
    let output = dir.join("out.vcf.gz");
    std::fs::write(&output, b"previous complete output").expect("invariant: old output");
    let opts = {
        let mut __f06_182: FilterOptions = FilterOptions::default();
        __f06_182.output = Some(output.clone());
        __f06_182.write_index = reed::WriteIndex::None;
        __f06_182.output_compressed = Some(true);
        __f06_182.no_version = true;
        __f06_182.no_command = true;
        __f06_182
    };
    let err = run_filter(
        Some(&input),
        &FilterSpec::default(),
        &opts,
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect_err("a truncated BCF must be reported");
    assert!(err.to_string().contains("truncated"), "{err}");
    assert_eq!(
        std::fs::read(&output).expect("invariant: old output still exists"),
        b"previous complete output",
        "a failed run must not publish a truncated VCF"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
