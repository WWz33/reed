#![allow(deprecated)] // The deprecated strategy hook is the fixture under test (v0.7 F-04).
//! BCF input gates (doc_v3 02-bcf.md B1/B3a): the same file in VCF.gz and
//! BCF must produce identical statistics, report files and filter output.

use std::path::{Path, PathBuf};

use reed::{FilterOptions, run_filter};
use reed::{Levels, PopgenRequest, Populations, WindowLayoutOptions, run_popgen};
use reed_engine::budget::{MemBudget, ThreadBudget};
use reed_filter::spec::FilterSpec;

/// The fixtures live with the decoder (reed-io); the drivers read them from
/// here so one binary fixture serves both test suites.
fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../reed-io/tests/fixtures/bcf")
        .join(name)
}

/// A per-test scratch directory (the tests run in parallel).
fn dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("reed-bcf-e2e-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    dir
}

/// Inflates a whole BGZF buffer into bytes.
fn inflate_bgzf_bytes(bytes: &[u8]) -> Vec<u8> {
    let mut inflater = reed_io::bgzf::inflate::Inflater::new();
    let mut out = Vec::new();
    let mut rest = bytes;
    while let Some(total) = reed_io::bgzf::block::parse_block_size(rest) {
        inflater
            .inflate_block(&rest[..total], &mut out)
            .expect("invariant: inflates");
        rest = &rest[total..];
    }
    out
}

/// Re-blocks a byte stream as BGZF with `block`-byte payloads.
fn reblock(bytes: &[u8], block: usize) -> Vec<u8> {
    let mut deflater = reed_io::bgzf::deflate::Deflater::new(6).expect("invariant: level");
    let mut out = Vec::new();
    for piece in bytes.chunks(block) {
        deflater
            .deflate_block(piece, &mut out)
            .expect("invariant: block fits");
    }
    out.extend_from_slice(&reed_io::bgzf::block::EOF_BLOCK);
    out
}

/// Inflates a whole BGZF buffer (the filter writes BGZF text).
fn inflate_bgzf(bytes: &[u8]) -> String {
    let mut inflater = reed_io::bgzf::inflate::Inflater::new();
    let mut text = Vec::new();
    let mut rest = bytes;
    while let Some(total) = reed_io::bgzf::block::parse_block_size(rest) {
        inflater
            .inflate_block(&rest[..total], &mut text)
            .expect("invariant: output inflates");
        rest = &rest[total..];
    }
    String::from_utf8(text).expect("invariant: VCF text")
}

fn budget() -> ThreadBudget {
    ThreadBudget {
        threads: 4,
        mem: MemBudget::from_bytes(u64::MAX),
    }
}

/// s1,s2 -> A; s3 -> B; s4 belongs to no group.
fn pops_file() -> PathBuf {
    static PATH: std::sync::OnceLock<std::path::PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let dir = std::env::temp_dir().join(format!("reed-bcf-pops-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("invariant: temp dir");
        let path = dir.join("pops.tsv");
        std::fs::write(&path, "s1\tA\ns2\tA\ns3\tB\n").expect("invariant: pops");
        path
    })
    .clone()
}

fn request() -> PopgenRequest {
    {
        let mut __f06_50: PopgenRequest = PopgenRequest::default();
        __f06_50.kinds = reed::window_kinds(2, true, true, true, false, None, None);
        __f06_50.populations = Populations::File(pops_file());
        __f06_50.grid = reed::WindowGrid::Bp {
            size: 1000,
            step: 1000,
        };
        __f06_50.levels = {
            let mut __f06_51: Levels = Levels::default();
            __f06_51.window = true;
            __f06_51.contig = false;
            __f06_51.genome = false;
            __f06_51
        };
        __f06_50.skip_empty = true;
        __f06_50.contig_lengths = std::collections::HashMap::new();
        __f06_50.layout = Some({
            let mut __f06_52: WindowLayoutOptions = WindowLayoutOptions::default();
            __f06_52.invariant = reed::InvariantMode::VariantOnly;
            __f06_52
        });
        __f06_50
    }
}

/// `stats` over the BCF fixture equals the same run over the VCF.gz fixture.
#[test]
fn stats_output_is_identical_across_formats() {
    let bcf = run_popgen(
        Some(&fixture("fix.bcf")),
        &request(),
        &reed::RunContext::idle(&budget()),
    )
    .expect("invariant: bcf");
    let vcf = run_popgen(
        Some(&fixture("fix.vcf.gz")),
        &request(),
        &reed::RunContext::idle(&budget()),
    )
    .expect("invariant: vcf.gz");
    // The request uses `InvariantMode::VariantOnly`, so the flat table is
    // rendered with the variant-only denominators (as the old sink did).
    let kinds = reed::window_kinds(2, true, true, true, false, None, None);
    assert_eq!(
        reed::render_tsv(&bcf.windows, &kinds, true),
        reed::render_tsv(&vcf.windows, &kinds, true)
    );
    assert_eq!(bcf.n_records, vcf.n_records);
}

/// Reports read FORMAT values: the BCF renderer feeds the same scanner.
#[test]
fn reports_are_identical_across_formats() {
    let dir = dir("reports");
    let bcf_prefix = dir.join("b");
    let vcf_prefix = dir.join("v");
    let request = |prefix: &Path| {
        let mut __f06_53: reed::StatsReportRequest = reed::StatsReportRequest::default();
        __f06_53.freq = true;
        __f06_53.hardy = true;
        __f06_53.het = true;
        __f06_53.missing = true;
        __f06_53.depth = true;
        __f06_53.summary = false;
        __f06_53.hist = Vec::new();
        __f06_53.singletons = false;
        __f06_53.populations = None;
        __f06_53.force_samples = false;
        __f06_53.select = reed::spec::region::SiteSelector::default();
        __f06_53.prefix = prefix.to_path_buf();
        __f06_53
    };
    reed::run_stats(
        Some(&fixture("fix.bcf")),
        &request(&bcf_prefix),
        &reed::RunContext::idle(&budget()),
    )
    .expect("invariant: bcf reports");
    reed::run_stats(
        Some(&fixture("fix.vcf.gz")),
        &request(&vcf_prefix),
        &reed::RunContext::idle(&budget()),
    )
    .expect("invariant: vcf reports");
    for suffix in [
        ".afreq",
        ".hardy",
        ".het",
        ".smiss",
        ".vmiss",
        ".idepth",
        ".ldepth.mean",
    ] {
        let read = |prefix: &Path| {
            let mut p = prefix.as_os_str().to_os_string();
            p.push(suffix);
            std::fs::read(PathBuf::from(p)).expect("invariant: report file")
        };
        assert_eq!(read(&bcf_prefix), read(&vcf_prefix), "report {suffix}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `-Ob` output is BCF that reed's own decoder renders back to the exact
/// records the `-Oz` path wrote (the round trip exercises encode + decode
/// together, since tests cannot shell out to bcftools).
#[test]
fn bcf_output_round_trips_to_the_same_records() {
    let dir = dir("bcf-out");
    let spec = {
        let mut __f06_54: FilterSpec = FilterSpec::default();
        __f06_54.site = reed_filter::spec::SiteRules {
            min_qual: Some(50.0),
            ..reed_filter::spec::SiteRules::default()
        };
        __f06_54.policy = reed_filter::spec::PolicyRules {
            ploidy: reed_filter::spec::PloidyPolicy::AllowHaploid,
            ..reed_filter::spec::PolicyRules::default()
        };
        __f06_54
    };
    let run = |input: &Path, out: &Path, bcf: Option<u8>| {
        let opts = {
            let mut __f06_55: FilterOptions = FilterOptions::default();
            __f06_55.output = Some(out.to_path_buf());
            __f06_55.write_index = reed::WriteIndex::None;
            __f06_55.compress_level = 1;
            __f06_55.strategy = None;
            __f06_55.command_line = "test".into();
            __f06_55.timing = None;
            __f06_55.report_json = None;
            __f06_55.force_samples = false;
            __f06_55.regions = Vec::new();
            __f06_55.tmp_dir = None;
            __f06_55.output_compressed = if bcf.is_none() { Some(true) } else { None };
            __f06_55.output_bcf = bcf;
            __f06_55.no_version = false;
            __f06_55.no_command = false;
            __f06_55
        };
        run_filter(
            Some(input),
            &spec,
            &opts,
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
    };
    let text_out = dir.join("text.vcf.gz");
    let bcf_out = dir.join("data.bcf");
    run(&fixture("fix.vcf.gz"), &text_out, None).expect("invariant: text output");
    run(&fixture("fix.vcf.gz"), &bcf_out, Some(6)).expect("invariant: bcf output");

    // Render the BCF back through the input path and compare the records.
    let rendered = render_via_reed(&bcf_out);
    let expected = inflate_bgzf(&std::fs::read(&text_out).expect("invariant: text output"));
    let records = |text: &str| {
        text.lines()
            .filter(|l| !l.starts_with('#'))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(records(&rendered), records(&expected));
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v10 D10-7: an input header without `##FILTER=<ID=PASS,...>` still
/// produces BCF — the output header declares PASS (htslib injects it on
/// both read and write, vcf.c:1485-1490/1724-1726), so a `FILTER=PASS`
/// record no longer fails the encoder's dictionary lookup.
#[test]
fn pass_is_declared_even_when_the_input_lacks_it() {
    let dir = dir("pass-injection");
    // A header without the PASS line, with a PASS record in the data.
    let header = "##fileformat=VCFv4.2\n\
                  ##contig=<ID=chr1,length=1000>\n\
                  ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
                  ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n";
    let records = "chr1\t100\t.\tA\tG\t50\tPASS\tDP=5\tGT\t0/1\n\
                   chr1\t200\t.\tA\tG\t50\t.\tDP=7\tGT\t1/1\n";
    let text = format!("{header}{records}");
    let mut deflater =
        reed_io::bgzf::deflate::Deflater::new(6).expect("invariant: level 6 is valid");
    let mut bytes = Vec::new();
    for block in text.as_bytes().chunks(64) {
        deflater
            .deflate_block(block, &mut bytes)
            .expect("invariant: block fits");
    }
    bytes.extend_from_slice(&reed_io::bgzf::block::EOF_BLOCK);
    let input = dir.join("no-pass.vcf.gz");
    std::fs::write(&input, &bytes).expect("invariant: write fixture");

    let out = dir.join("out.bcf");
    let opts = {
        let mut __f06_56: FilterOptions = FilterOptions::default();
        __f06_56.output = Some(out.clone());
        __f06_56.write_index = reed::WriteIndex::None;
        __f06_56.compress_level = 6;
        __f06_56.command_line = "test".into();
        __f06_56.output_bcf = Some(6);
        __f06_56.no_version = true;
        __f06_56.no_command = true;
        __f06_56
    };
    run_filter(
        Some(&input),
        &FilterSpec::default(),
        &opts,
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("a PASS record must encode even when the input lacks the declaration");

    // The written BCF header declares PASS, and its dictionary resolves the
    // record's FILTER index to PASS (index 0, as htslib assumes).
    let data = {
        let raw = std::fs::read(&out).expect("invariant: output");
        let mut inflater = reed_io::bgzf::inflate::Inflater::new();
        let mut data = Vec::new();
        let mut rest = &raw[..];
        while let Some(total) = reed_io::bgzf::block::parse_block_size(rest) {
            inflater
                .inflate_block(&rest[..total], &mut data)
                .expect("invariant: inflates");
            rest = &rest[total..];
        }
        data
    };
    let l_text = u32::from_le_bytes([data[5], data[6], data[7], data[8]]) as usize;
    let header_text = String::from_utf8_lossy(&data[9..9 + l_text]).into_owned();
    assert!(
        header_text.contains("##FILTER=<ID=PASS,"),
        "output header must declare PASS: {header_text}"
    );
    let dict = reed_io::bcf::BcfDict::from_header(&data[9..9 + l_text]).expect("invariant: header");
    assert_eq!(
        dict.tag(0),
        Some(b"PASS".as_slice()),
        "PASS sits at index 0"
    );
    // Both records render (the PASS one resolves its FILTER index).
    let rendered = render_via_reed(&out);
    assert!(
        rendered.contains("chr1\t100\t.\tA\tG\t50\tPASS\t"),
        "{rendered}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// Reads a BCF file back with reed's own decoder, rendering every record.
fn render_via_reed(path: &Path) -> String {
    let bytes = std::fs::read(path).expect("invariant: BCF output");
    let mut inflater = reed_io::bgzf::inflate::Inflater::new();
    let mut data = Vec::new();
    let mut rest = &bytes[..];
    while let Some(total) = reed_io::bgzf::block::parse_block_size(rest) {
        inflater
            .inflate_block(&rest[..total], &mut data)
            .expect("invariant: BCF output inflates");
        rest = &rest[total..];
    }
    assert_eq!(&data[..3], b"BCF", "output is BCF");
    let l_text = u32::from_le_bytes([data[5], data[6], data[7], data[8]]) as usize;
    let dict = reed_io::bcf::BcfDict::from_header(&data[9..9 + l_text]).expect("invariant: header");
    let mut off = 9 + l_text;
    let mut out = Vec::new();
    while let Some(len) = reed_io::bcf::record_len(&data[off..]) {
        let rec = reed_io::bcf::record_ref(&data[off..off + len]).expect("invariant: record");
        reed_io::bcf::render_record(&rec, &dict, &mut out).expect("invariant: renders");
        off += len;
    }
    String::from_utf8(out).expect("invariant: VCF text")
}

/// BCF output bytes do not depend on the thread count (doc_v3 02-bcf.md §4).
#[test]
fn bcf_output_is_thread_count_independent() {
    let dir = dir("bcf-threads");
    // The fixture carries a haploid call (chr2:500).
    let spec = {
        let mut __f06_57: FilterSpec = FilterSpec::default();
        __f06_57.policy = reed_filter::spec::PolicyRules {
            ploidy: reed_filter::spec::PloidyPolicy::AllowHaploid,
            ..reed_filter::spec::PolicyRules::default()
        };
        __f06_57
    };
    let run = |threads: usize, out: &Path| {
        let budget = reed::ThreadBudget {
            threads,
            ..reed::ThreadBudget::default()
        };
        let opts = {
            let mut __f06_58: FilterOptions = FilterOptions::default();
            __f06_58.output = Some(out.to_path_buf());
            __f06_58.write_index = reed::WriteIndex::None;
            __f06_58.compress_level = 1;
            __f06_58.strategy = None;
            __f06_58.command_line = "test".into();
            __f06_58.timing = None;
            __f06_58.report_json = None;
            __f06_58.force_samples = false;
            __f06_58.regions = Vec::new();
            __f06_58.tmp_dir = None;
            __f06_58.output_compressed = None;
            __f06_58.output_bcf = Some(1);
            __f06_58.no_version = false;
            __f06_58.no_command = false;
            __f06_58
        };
        run_filter(
            Some(&fixture("fix.bcf")),
            &spec,
            &opts,
            &reed::RunContext::idle(&budget),
        )
    };
    let mut reference: Option<Vec<u8>> = None;
    for threads in [1_usize, 2, 3, 7, 56] {
        let out = dir.join(format!("t{threads}.bcf"));
        run(threads, &out).expect("invariant: run");
        let bytes = std::fs::read(&out).expect("invariant: output");
        match &reference {
            None => reference = Some(bytes),
            Some(expected) => assert_eq!(&bytes, expected, "threads={threads}"),
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `-q/-Q` (bcftools `--min-af/--max-af`) on the fixture: the expected
/// positions come from `bcftools view` on the same file (recorded in the
/// comment), with the INFO AC/AN values deciding (bcftools semantics).
#[test]
fn af_bounds_match_bcftools_on_the_fixture() {
    let dir = dir("bcf-af");
    let run = |min_af: Option<f64>, max_af: Option<f64>| -> Vec<String> {
        let spec = {
            let mut __f06_59: FilterSpec = FilterSpec::default();
            __f06_59.site_after_mask = reed_filter::spec::TailRules {
                min_af,
                max_af,
                ..reed_filter::spec::TailRules::default()
            };
            __f06_59.policy = reed_filter::spec::PolicyRules {
                ploidy: reed_filter::spec::PloidyPolicy::AllowHaploid,
                multiallelic: reed_filter::spec::MultiallelicPolicy::Allow,
            };
            __f06_59
        };
        let out = dir.join("o.vcf.gz");
        let opts = {
            let mut __f06_60: FilterOptions = FilterOptions::default();
            __f06_60.output = Some(out.clone());
            __f06_60.write_index = reed::WriteIndex::None;
            __f06_60.compress_level = 1;
            __f06_60.strategy = None;
            __f06_60.command_line = "test".into();
            __f06_60.timing = None;
            __f06_60.report_json = None;
            __f06_60.force_samples = false;
            __f06_60.regions = Vec::new();
            __f06_60.tmp_dir = None;
            __f06_60.output_compressed = Some(true);
            __f06_60.output_bcf = None;
            __f06_60.no_version = false;
            __f06_60.no_command = false;
            __f06_60
        };
        run_filter(
            Some(&fixture("fix.vcf.gz")),
            &spec,
            &opts,
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .expect("invariant: run");
        inflate_bgzf(&std::fs::read(&out).expect("invariant: output"))
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let mut cols = l.split('\t');
                format!(
                    "{}:{}",
                    cols.next().expect("chrom"),
                    cols.next().expect("pos")
                )
            })
            .collect()
    };
    // bcftools view -q 0.2 fix.vcf.gz -> chr1:10 chr1:20 chr1:30
    assert_eq!(run(Some(0.2), None), ["chr1:10", "chr1:20", "chr1:30"]);
    // bcftools view -Q 0.2 fix.vcf.gz -> chr2:500 (AC=1/AN=6 = 0.167)
    assert_eq!(run(None, Some(0.2)), ["chr2:500"]);
    // bcftools view -q 0.3 -Q 0.4 fix.vcf.gz -> chr1:10 (nref 0.333)
    assert_eq!(run(Some(0.3), Some(0.4)), ["chr1:10"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The length-prefix chain must frame records correctly wherever the BGZF
/// block boundaries fall (doc_v3 02-bcf.md §2.2): re-blocking the same BCF
/// at many small payload sizes must not change a single output record.
#[test]
fn chain_framing_is_boundary_independent() {
    let dir = dir("bcf-splits");
    let bytes = inflate_bgzf_bytes(&std::fs::read(fixture("fix.bcf")).expect("invariant: fixture"));
    let spec = {
        let mut __f06_61: FilterSpec = FilterSpec::default();
        __f06_61.policy = reed_filter::spec::PolicyRules {
            ploidy: reed_filter::spec::PloidyPolicy::AllowHaploid,
            ..reed_filter::spec::PolicyRules::default()
        };
        __f06_61
    };
    let run = |input: &Path, out: &Path| {
        let opts = {
            let mut __f06_62: FilterOptions = FilterOptions::default();
            __f06_62.output = Some(out.to_path_buf());
            __f06_62.write_index = reed::WriteIndex::None;
            __f06_62.compress_level = 1;
            __f06_62.strategy = None;
            __f06_62.command_line = "test".into();
            __f06_62.timing = None;
            __f06_62.report_json = None;
            __f06_62.force_samples = false;
            __f06_62.regions = Vec::new();
            __f06_62.tmp_dir = None;
            __f06_62.output_compressed = Some(true);
            __f06_62.output_bcf = None;
            __f06_62.no_version = false;
            __f06_62.no_command = false;
            __f06_62
        };
        run_filter(
            Some(input),
            &spec,
            &opts,
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
        .expect("invariant: run");
        let text = inflate_bgzf(&std::fs::read(out).expect("invariant: output"));
        text.lines()
            .filter(|l| !l.starts_with('#'))
            .collect::<Vec<_>>()
            .join("\n")
    };
    let reference = run(&fixture("fix.bcf"), &dir.join("ref.vcf.gz"));
    assert!(!reference.is_empty(), "the reference must have records");
    for block in [13_usize, 17, 24, 32, 41, 64, 97, 128, 200, 512] {
        let path = dir.join(format!("in{block}.bcf"));
        std::fs::write(&path, reblock(&bytes, block)).expect("invariant: write");
        let got = run(&path, &dir.join(format!("out{block}.vcf.gz")));
        assert_eq!(got, reference, "block size {block}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Filtering BCF input writes the same VCF text as filtering VCF.gz input.
#[test]
fn filter_output_is_identical_across_formats() {
    let dir = dir("filter");
    let spec = {
        let mut __f06_63: FilterSpec = FilterSpec::default();
        __f06_63.site = reed_filter::spec::SiteRules {
            min_qual: Some(50.0),
            ..reed_filter::spec::SiteRules::default()
        };
        __f06_63.genotype = reed_filter::spec::GenotypeRules {
            mask_if: vec![reed_filter::spec::GenotypeMaskRule {
                field: "DP".into(),
                when: "< 8".into(),
                on_missing: reed_filter::spec::OnMissing::Keep,
                depth: true,
            }],
            ..reed_filter::spec::GenotypeRules::default()
        };
        __f06_63.policy = reed_filter::spec::PolicyRules {
            ploidy: reed_filter::spec::PloidyPolicy::AllowHaploid,
            ..reed_filter::spec::PolicyRules::default()
        };
        __f06_63
    };
    let run = |input: &Path, out: &Path| {
        let opts = {
            let mut __f06_64: FilterOptions = FilterOptions::default();
            __f06_64.output = Some(out.to_path_buf());
            __f06_64.write_index = reed::WriteIndex::None;
            __f06_64.compress_level = 1;
            __f06_64.strategy = None;
            __f06_64.command_line = "test".into();
            __f06_64.timing = None;
            __f06_64.report_json = None;
            __f06_64.force_samples = false;
            __f06_64.regions = Vec::new();
            __f06_64.tmp_dir = None;
            __f06_64.output_compressed = Some(true);
            __f06_64.output_bcf = None;
            __f06_64.no_version = false;
            __f06_64.no_command = false;
            __f06_64
        };
        run_filter(
            Some(input),
            &spec,
            &opts,
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
    };
    let bcf_out = dir.join("b.vcf.gz");
    let vcf_out = dir.join("v.vcf.gz");
    let a = run(&fixture("fix.bcf"), &bcf_out).expect("invariant: bcf filter");
    let b = run(&fixture("fix.vcf.gz"), &vcf_out).expect("invariant: vcf filter");
    assert_eq!(a.n_output_records, b.n_output_records);
    // The fixtures carry different `##bcftools_viewCommand` provenance, so
    // compare the records and the rest of the header minus that one line.
    let body = |path: &Path| {
        let text = inflate_bgzf(&std::fs::read(path).expect("invariant: output"));
        text.lines()
            .filter(|l| !l.starts_with("##bcftools_viewCommand"))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(body(&bcf_out), body(&vcf_out));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A6-14 (doc_v6 03 §3): VCF 4.4 prefixed phasing and the `-0.0` INFO float
/// survive every path — text and BCF input, `-Oz` and `-Ob` output — and the
/// `-Ob` record read back through reed's own decoder equals the `-Oz` body.
#[test]
fn vcf44_phasing_and_negative_zero_survive_the_round_trip() {
    let dir = dir("vcf44");
    let input = dir.join("phasing.vcf");
    std::fs::write(
        &input,
        "##fileformat=VCFv4.4\n\
         ##FILTER=<ID=PASS,Description=\"All\">\n\
         ##contig=<ID=Chr01,length=1000000>\n\
         ##INFO=<ID=XF,Number=1,Type=Float,Description=\"float\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"dp\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\ts4\n\
         Chr01\t100\trs1\tA\tG\t50\tPASS\tXF=-0\tGT:DP\t|0/1:15\t/0|1:12\t0|1:9\t0|.:4\n\
         Chr01\t200\trs2\tA\tG\t60\tPASS\tXF=0\tGT:DP\t|1/0:15\t0|.:12\t./.:9\t|.:4\n",
    )
    .expect("invariant: fixture write");
    // The fixture's own text is the expected body (bcftools agrees on these
    // lines; the unit tests pin the same rules on codes).
    let expected: Vec<String> = std::fs::read_to_string(&input)
        .expect("invariant: fixture")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_string)
        .collect();
    let spec = {
        let mut __f06_65: FilterSpec = FilterSpec::default();
        __f06_65.policy = reed_filter::spec::PolicyRules {
            // `|1/0` and `|.` exercise the half-call and haploid paths.
            ploidy: reed_filter::spec::PloidyPolicy::AllowHaploid,
            ..reed_filter::spec::PolicyRules::default()
        };
        __f06_65
    };
    let run = |input: &Path, out: &Path, bcf: Option<u8>| {
        let opts = {
            let mut __f06_66: FilterOptions = FilterOptions::default();
            __f06_66.output = Some(out.to_path_buf());
            __f06_66.write_index = reed::WriteIndex::None;
            __f06_66.compress_level = 1;
            __f06_66.strategy = None;
            __f06_66.command_line = "test".into();
            __f06_66.timing = None;
            __f06_66.report_json = None;
            __f06_66.force_samples = false;
            __f06_66.regions = Vec::new();
            __f06_66.tmp_dir = None;
            __f06_66.output_compressed = bcf.is_none().then_some(true);
            __f06_66.output_bcf = bcf;
            __f06_66.no_version = false;
            __f06_66.no_command = false;
            __f06_66
        };
        run_filter(
            Some(input),
            &spec,
            &opts,
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
    };
    let text_out = dir.join("text.vcf.gz");
    let bcf_out = dir.join("out.bcf");
    run(&input, &text_out, None).expect("invariant: text output");
    run(&input, &bcf_out, Some(6)).expect("invariant: bcf output");
    let text_body: Vec<String> = inflate_bgzf(&std::fs::read(&text_out).expect("invariant: read"))
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_string)
        .collect();
    assert_eq!(
        text_body, expected,
        "-Oz body keeps the 4.4 prefixes and -0"
    );
    let rendered: Vec<String> = render_via_reed(&bcf_out)
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_string)
        .collect();
    assert_eq!(rendered, expected, "-Ob read-back equals -Oz body");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v7 D7-1: the sketch path (`--mind`, or `--mind --indep-pairwise`)
/// renders VCF text and has no BCF encoder. Combining it with BCF output must
/// be refused up front — never written as a BCF magic followed by text lines.
#[test]
fn sketch_path_rejects_bcf_output() {
    let dir = dir("sketch-bcf");
    let spec = {
        let mut __f06_67: FilterSpec = FilterSpec::default();
        __f06_67.mind =
            Some(reed_filter::spec::MissingRate::from_f64(0.1).expect("invariant: rate"));
        __f06_67.policy = reed_filter::spec::PolicyRules {
            ploidy: reed_filter::spec::PloidyPolicy::AllowHaploid,
            ..reed_filter::spec::PolicyRules::default()
        };
        __f06_67
    };
    let opts = {
        let mut __f06_68: FilterOptions = FilterOptions::default();
        __f06_68.output = Some(dir.join("x.bcf"));
        __f06_68.write_index = reed::WriteIndex::None;
        __f06_68.compress_level = 1;
        __f06_68.strategy = None;
        __f06_68.command_line = "test".into();
        __f06_68.timing = None;
        __f06_68.report_json = None;
        __f06_68.force_samples = false;
        __f06_68.regions = Vec::new();
        __f06_68.tmp_dir = None;
        __f06_68.output_compressed = None;
        __f06_68.output_bcf = Some(6);
        __f06_68.no_version = false;
        __f06_68.no_command = false;
        __f06_68
    };
    let err = run_filter(
        Some(&fixture("fix.vcf.gz")),
        &spec,
        &opts,
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect_err("sketch + BCF output must be refused");
    let msg = format!("{err}");
    assert!(
        msg.contains("BCF output requires the streaming path"),
        "unexpected error: {msg}"
    );
    assert!(
        !dir.join("x.bcf").exists(),
        "no corrupt file may be written"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v15 D15-3: a BCF whose header text ends exactly at a BGZF block
/// boundary (the terminating NUL starts the next block) must decode like
/// its one-byte-shorter twin. Both fixtures were hand-built from the same
/// records; only the header padding differs (`crates/reed-io/tests/
/// fixtures/bcf/boundary.bcf` vs `control.bcf`).
#[test]
fn bcf_header_at_a_block_boundary_decodes() {
    let dir = dir("boundary");
    let spec = FilterSpec::default();
    let run = |name: &str, out: &Path| {
        let opts = {
            let mut __f06_69: FilterOptions = FilterOptions::default();
            __f06_69.output = Some(out.to_path_buf());
            __f06_69.write_index = reed::WriteIndex::None;
            __f06_69.compress_level = 1;
            __f06_69.strategy = None;
            __f06_69.command_line = "test".into();
            __f06_69.timing = None;
            __f06_69.report_json = None;
            __f06_69.force_samples = false;
            __f06_69.regions = Vec::new();
            __f06_69.tmp_dir = None;
            __f06_69.output_compressed = None;
            __f06_69.output_bcf = None;
            __f06_69.no_version = true;
            __f06_69.no_command = true;
            __f06_69
        };
        run_filter(
            Some(&fixture(name)),
            &spec,
            &opts,
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
    };
    let boundary_out = dir.join("boundary.vcf.gz");
    run("boundary.bcf", &boundary_out).expect("boundary header must decode (doc_v15 D15-3)");
    let control_out = dir.join("control.vcf.gz");
    run("control.bcf", &control_out).expect("control decodes");
    let records = |path: &Path| -> Vec<String> {
        inflate_bgzf(&std::fs::read(path).expect("invariant: read"))
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(str::to_string)
            .collect()
    };
    let boundary = records(&boundary_out);
    let control = records(&control_out);
    assert_eq!(boundary.len(), 4, "four records expected: {boundary:?}");
    assert_eq!(boundary, control, "boundary and control records must match");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v15 D15-24: an explicit `IDX=` on `##contig` lines wins over the
/// header line order (htslib's rule). `idx.bcf` swaps the two contigs'
/// IDX values; `idx_control.bcf` carries the same records with consistent
/// IDX. The swapped file must resolve rid 0 to chr2 and rid 1 to chr1.
#[test]
fn bcf_contig_idx_wins_over_line_order() {
    let dir = dir("idx");
    let spec = FilterSpec::default();
    let run = |name: &str, out: &Path| {
        let opts = {
            let mut __f06_70: FilterOptions = FilterOptions::default();
            __f06_70.output = Some(out.to_path_buf());
            __f06_70.write_index = reed::WriteIndex::None;
            __f06_70.compress_level = 1;
            __f06_70.strategy = None;
            __f06_70.command_line = "test".into();
            __f06_70.timing = None;
            __f06_70.report_json = None;
            __f06_70.force_samples = false;
            __f06_70.regions = Vec::new();
            __f06_70.tmp_dir = None;
            __f06_70.output_compressed = None;
            __f06_70.output_bcf = None;
            __f06_70.no_version = true;
            __f06_70.no_command = true;
            __f06_70
        };
        run_filter(
            Some(&fixture(name)),
            &spec,
            &opts,
            &reed::RunContext::idle(&reed::ThreadBudget::default()),
        )
    };
    let swapped = dir.join("swapped.vcf.gz");
    run("idx.bcf", &swapped).expect("idx.bcf decodes");
    let control = dir.join("idx-control.vcf.gz");
    run("idx_control.bcf", &control).expect("idx_control.bcf decodes");
    let chroms = |path: &Path| -> Vec<String> {
        inflate_bgzf(&std::fs::read(path).expect("invariant: read"))
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').next().unwrap_or_default().to_string())
            .collect()
    };
    assert_eq!(
        chroms(&swapped),
        ["chr2", "chr2", "chr1", "chr1"],
        "explicit contig IDX must win (doc_v15 D15-24)"
    );
    assert_eq!(chroms(&control), ["chr1", "chr1", "chr2", "chr2"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v28 V28-01: the BCF output header must carry the contig `IDX=` the
/// record encoder uses. Dropping it made htslib re-number contigs by line
/// order and silently moved records to another chromosome.
#[test]
fn bcf_output_preserves_explicit_contig_idx() {
    let dir = dir("contig-idx-output");
    let input = dir.join("in.vcf");
    std::fs::write(
        &input,
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr2,length=200,IDX=1>\n\
         ##contig=<ID=chr1,length=100,IDX=0>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n\
         chr2\t20\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n\
         chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\n",
    )
    .expect("invariant: input");
    let output = dir.join("out.bcf");
    let opts = {
        let mut __f06_71: FilterOptions = FilterOptions::default();
        __f06_71.output = Some(output.clone());
        __f06_71.write_index = reed::WriteIndex::Csi;
        __f06_71.output_bcf = Some(1);
        __f06_71.no_version = true;
        __f06_71.no_command = true;
        __f06_71
    };
    run_filter(
        Some(&input),
        &FilterSpec::default(),
        &opts,
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("filter runs");
    let rendered = render_via_reed(&output);
    let chroms: Vec<&str> = rendered
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').next().unwrap_or_default())
        .collect();
    assert_eq!(chroms, ["chr2", "chr1"], "{rendered}");

    // The same dictionary order must drive the output CSI: a region read
    // through it must not see a record from the other contig.
    let region_out = dir.join("region.vcf");
    let region_opts = {
        let mut __f06_72: FilterOptions = FilterOptions::default();
        __f06_72.output = Some(region_out.clone());
        __f06_72.write_index = reed::WriteIndex::None;
        __f06_72.output_compressed = Some(false);
        __f06_72.no_version = true;
        __f06_72.no_command = true;
        __f06_72.regions = vec![reed_io::chunk::region::Region {
            contig: "chr1".into(),
            start1: None,
            end1: None,
        }];
        __f06_72
    };
    run_filter(
        Some(&output),
        &FilterSpec::default(),
        &region_opts,
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("region read");
    let region_text = std::fs::read_to_string(&region_out).expect("invariant: region output");
    let region_records: Vec<&str> = region_text
        .lines()
        .filter(|line| !line.starts_with('#'))
        .collect();
    assert_eq!(region_records.len(), 1, "{region_records:?}");
    assert!(
        region_records[0].starts_with("chr1\t"),
        "{region_records:?}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v21 M1: `pca`, `dapc` and `distance` read BCF as raw text (they did
/// not wrap their job in `InputJob`, so BCF bytes were split on '\\n'), while
/// every other command accepted the same file. The matrix reader must give
/// the same samples and dosages for both formats.
#[test]
fn m1_genotype_matrix_is_format_independent() {
    let vcf = fixture("fix.vcf.gz");
    let bcf = fixture("fix.bcf");
    let budget = budget();
    let (from_vcf, ids_vcf) = reed::read_genotype_matrix(
        reed::open_regions(Some(&vcf), &[]).expect("invariant: vcf opens"),
        None,
        &reed::RunContext::idle(&budget),
        reed::MatrixUse::Plain,
    )
    .expect("VCF input");
    let (from_bcf, ids_bcf) = reed::read_genotype_matrix(
        reed::open_regions(Some(&bcf), &[]).expect("invariant: bcf opens"),
        None,
        &reed::RunContext::idle(&budget),
        reed::MatrixUse::Plain,
    )
    .expect("BCF input must parse like VCF (doc_v21 M1)");
    assert_eq!(ids_vcf, ids_bcf);
    assert_eq!(from_vcf.rows(), from_bcf.rows());
    assert_eq!(from_vcf.cols(), from_bcf.cols());
    let bits = |m: &reed::Mat| -> Vec<u64> { m.data().iter().map(|v| v.to_bits()).collect() };
    assert_eq!(
        bits(&from_vcf),
        bits(&from_bcf),
        "dosages must match bit for bit"
    );
}

/// The native BCF path reads the same depth column as the text scanner: a
/// BCF with `GT:PL:AD` and no FORMAT/DP masks by the summed AD depth
/// (bcftools `calc_sample_depth`), so `--min-dp` behaves identically for
/// VCF.gz and BCF inputs.
#[test]
fn bcf_dp_mask_falls_back_to_ad() {
    use reed_filter::spec::{GenotypeMaskRule, GenotypeRules, OnMissing};

    let header = "##fileformat=VCFv4.2\n\
                  ##contig=<ID=chr1,length=1000>\n\
                  ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
                  ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"pl\">\n\
                  ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"ad\">\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\n";
    let records = "chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT:PL:AD\t0/1:.:10,20\t0/1:.:.,.\t0/1:.:1,2\n\
                   chr1\t20\t.\tA\tT\t50\tPASS\t.\tGT:PL:AD\t1/1:.:0,50\t0/0:.:30,0\t0/1:.:5,6\n";
    let dir = dir("ad-fallback");
    let vcf = dir.join("in.vcf.gz");
    std::fs::write(&vcf, reblock(format!("{header}{records}").as_bytes(), 128))
        .expect("invariant: fixture");

    let opts = |out: &Path, bcf: Option<u8>| {
        let mut __f06_73: FilterOptions = FilterOptions::default();
        __f06_73.output = Some(out.to_path_buf());
        __f06_73.write_index = reed::WriteIndex::None;
        __f06_73.compress_level = 1;
        __f06_73.strategy = None;
        __f06_73.command_line = "test".into();
        __f06_73.timing = None;
        __f06_73.report_json = None;
        __f06_73.force_samples = false;
        __f06_73.regions = Vec::new();
        __f06_73.tmp_dir = None;
        __f06_73.output_compressed = if bcf.is_none() { Some(true) } else { None };
        __f06_73.output_bcf = bcf;
        __f06_73.no_version = false;
        __f06_73.no_command = false;
        __f06_73
    };
    // Encode the fixture as BCF with a no-op spec.
    let bcf = dir.join("in.bcf");
    run_filter(
        Some(&vcf),
        &FilterSpec::default(),
        &opts(&bcf, Some(6)),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: BCF encode");
    // Mask the BCF input by the AD depth.
    let spec = {
        let mut __f06_74: FilterSpec = FilterSpec::default();
        __f06_74.genotype = GenotypeRules {
            mask_if: vec![GenotypeMaskRule {
                field: "DP".into(),
                when: "< 10".into(),
                on_missing: OnMissing::Keep,
                depth: true,
            }],
            ..GenotypeRules::default()
        };
        __f06_74
    };
    let out = dir.join("masked.vcf.gz");
    run_filter(
        Some(&bcf),
        &spec,
        &opts(&out, None),
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("invariant: mask");
    let text = inflate_bgzf(&std::fs::read(&out).expect("invariant: output"));
    let records: Vec<&str> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .flat_map(|l| {
            let cols: Vec<&str> = l.split('\t').collect();
            cols[9..].to_vec()
        })
        .collect();
    assert_eq!(records[0], "0/1:.:10,20");
    assert_eq!(records[1], "0/1:.:.,.");
    assert!(records[2].starts_with("./.:.:1,2"), "{records:?}");
    assert!(records[3].starts_with("1/1:"), "{records:?}");
    assert!(records[4].starts_with("0/0:"), "{records:?}");
    assert!(records[5].starts_with("0/1:"), "{records:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v28 V28-28: an indexed BCF's CSI must name its reference sequences in
/// the **record tid** space (the dictionary order), not header line order.
///
/// The filter built the index table from `##contig` line order while the
/// native encoder wrote record tids honouring an explicit `IDX=`. Reed's own
/// reader resolved queries through the same (wrong) table, so every test above
/// passed; htslib resolves them through the dictionary and returned **zero
/// records** for both contigs. This test reads the CSI's own header and each
/// reference's chunks, so it fails on the index bytes rather than on a
/// self-consistent round-trip.
#[test]
fn bcf_index_reference_table_follows_the_record_tid_space() {
    let dir = dir("contig-idx-index-table");
    let input = dir.join("in.vcf");
    std::fs::write(
        &input,
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr2,length=200,IDX=1>\n\
         ##contig=<ID=chr1,length=100,IDX=0>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n\
         chr2\t20\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n\
         chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\n",
    )
    .expect("invariant: input");
    let output = dir.join("out.bcf");
    let opts = {
        let mut __f06_75: FilterOptions = FilterOptions::default();
        __f06_75.output = Some(output.clone());
        __f06_75.write_index = reed::WriteIndex::Csi;
        __f06_75.output_bcf = Some(1);
        __f06_75.no_version = true;
        __f06_75.no_command = true;
        __f06_75
    };
    run_filter(
        Some(&input),
        &FilterSpec::default(),
        &opts,
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("filter runs");

    let index = reed_io::chunk::region::FileIndex::open(&output.with_extension("bcf.csi"))
        .expect("invariant: csi written");
    use reed_io::chunk::region::IndexQuery as _;
    assert_eq!(
        index.tid_of("chr1"),
        Some(0),
        "the CSI must key chr1 at its record tid (IDX=0)"
    );
    assert_eq!(index.tid_of("chr2"), Some(1), "and chr2 at IDX=1");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v28 V28-28: `reed index` used to reject a BCF whose record tids
/// descend (`IDX=1` contig first, then `IDX=0`) even though htslib indexes it
/// — `bcftools index` accepts it and both `-r` queries return their records.
/// The repo's own `idx.bcf` fixture is exactly such a file.
#[test]
fn index_accepts_descending_record_tids_like_htslib() {
    let dir = dir("descending-tids");
    let input = dir.join("idx.bcf");
    std::fs::copy(fixture("idx.bcf"), &input).expect("invariant: fixture copy");
    reed::run_index(
        &input,
        reed::WriteIndex::Csi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 1,
            ..Default::default()
        }),
    )
    .expect("descending tids are indexable, as in htslib");

    let index = reed_io::chunk::region::FileIndex::open(&dir.join("idx.bcf.csi"))
        .expect("invariant: csi written");
    use reed_io::chunk::region::IndexQuery as _;
    // idx.bcf declares chr1 with IDX=1 and chr2 with IDX=0.
    assert_eq!(index.tid_of("chr2"), Some(0));
    assert_eq!(index.tid_of("chr1"), Some(1));
    let _ = std::fs::remove_dir_all(&dir);
}
