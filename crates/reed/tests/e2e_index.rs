//! `reed index` acceptance: the built CSI/TBI resolve region queries to the
//! same records a scan finds, and the guards (unsorted input, TBI
//! coordinate ceiling) fire.

use std::io::Write;
use std::path::{Path, PathBuf};

use reed::{FilterOptions, WriteIndex, run_filter, run_index};
use reed_filter::spec::FilterSpec;
use std::fmt::Write as _;

mod support;

fn bgzf(text: &str) -> Vec<u8> {
    let mut deflater =
        reed_io::bgzf::deflate::Deflater::new(6).expect("invariant: level 6 is valid");
    let mut out = Vec::new();
    for block in text.as_bytes().chunks(64) {
        deflater
            .deflate_block(block, &mut out)
            .expect("invariant: block fits");
    }
    out.extend_from_slice(&reed_io::bgzf::block::EOF_BLOCK);
    out
}

fn write_fixture(name: &str, text: &str) -> (PathBuf, PathBuf) {
    let dir = std::env::temp_dir().join(format!("reed-index-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let path = dir.join("in.vcf.gz");
    let mut file = std::fs::File::create(&path).expect("invariant: fixture file");
    file.write_all(&bgzf(text)).expect("invariant: write");
    drop(file);
    (dir, path)
}

const HEADER: &str = "\
##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0
";

fn rows() -> String {
    let mut text = String::from(HEADER);
    for pos in [10_u64, 100, 250, 900] {
        let _ = writeln!(text, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1");
    }
    text.push_str("chr2\t500\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n");
    text
}

/// Reads every record line the index's chunks cover for `contig`.
fn query(index_path: &Path, vcf: &Path, contig: &str) -> Vec<String> {
    use noodles::csi::BinningIndex as _;
    let index = noodles::csi::fs::read(index_path).expect("invariant: index reads");
    let names: Vec<String> = index
        .header()
        .map(|h| {
            h.reference_sequence_names()
                .iter()
                .map(|n| n.to_string())
                .collect::<Vec<_>>()
        })
        .unwrap_or_default();
    let tid = names
        .iter()
        .position(|n| n == contig)
        .expect("contig in index");
    let chunks: Vec<_> = index.reference_sequences()[tid]
        .bins()
        .values()
        .flat_map(|bin| bin.chunks())
        .copied()
        .collect();
    let mut reader =
        noodles::bgzf::io::Reader::new(std::fs::File::open(vcf).expect("invariant: vcf"));
    use std::io::BufRead as _;
    let query = noodles::csi::io::Query::new(&mut reader, chunks);
    query
        .split(b'\n')
        .map(|l| l.expect("invariant: query read"))
        .filter(|l| !l.is_empty() && l.starts_with(contig.as_bytes()))
        .map(|l| String::from_utf8_lossy(&l).into_owned())
        .collect()
}

#[test]
fn csi_index_resolves_queries() {
    let (dir, vcf) = write_fixture("csi", &rows());
    let outcome = run_index(
        &vcf,
        WriteIndex::Csi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect("invariant: index builds");
    assert_eq!(outcome.n_records, 5);
    assert_eq!(outcome.path, dir.join("in.vcf.gz.csi"));

    let got = query(&outcome.path, &vcf, "chr1");
    assert_eq!(got.len(), 4, "{got:?}");
    assert!(got.iter().all(|l| l.starts_with("chr1\t")));
    let got2 = query(&outcome.path, &vcf, "chr2");
    assert_eq!(got2.len(), 1, "{got2:?}");

    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v28 V28-02: BCF record tids follow the dictionary (`IDX=`), while a
/// CSI is keyed by header contig order. `idx.bcf` deliberately disagrees, so
/// the index must translate through the contig name.
#[test]
fn bcf_dictionary_tid_is_mapped_to_the_csi_header_order() {
    let dir = std::env::temp_dir().join(format!("reed-index-bcf-tid-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    let vcf = dir.join("idx.bcf");
    std::fs::copy(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../reed-io/tests/fixtures/bcf/idx.bcf"),
        &vcf,
    )
    .expect("invariant: fixture copy");
    let index = dir.join("idx.bcf.csi");
    let outcome = run_index(
        &vcf,
        WriteIndex::Csi,
        Some(&index),
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect("invariant: BCF index builds");
    assert_eq!(outcome.n_records, 4);

    // Read through Reed's region source: a raw binary chunk split works,
    // unlike the text `noodles::csi::io::Query` helper above.
    let output = dir.join("chr1.vcf");
    let opts = {
        let mut __f06_203: FilterOptions = FilterOptions::default();
        __f06_203.output = Some(output.clone());
        __f06_203.write_index = WriteIndex::None;
        __f06_203.output_compressed = Some(false);
        __f06_203.no_version = true;
        __f06_203.no_command = true;
        __f06_203.regions = vec![reed_io::chunk::region::Region {
            contig: "chr1".into(),
            start1: None,
            end1: None,
        }];
        __f06_203
    };
    run_filter(
        Some(&vcf),
        &FilterSpec::default(),
        &opts,
        &reed::RunContext::idle(&reed::ThreadBudget::default()),
    )
    .expect("region read");
    let text = std::fs::read_to_string(&output).expect("invariant: output VCF");
    let records: Vec<&str> = text.lines().filter(|line| !line.starts_with('#')).collect();
    assert_eq!(records.len(), 2, "{records:?}");
    assert!(
        records.iter().all(|line| line.starts_with("chr1\t")),
        "{records:?}"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn tbi_is_written_and_refuses_wide_coordinates() {
    let (dir, vcf) = write_fixture("tbi", &rows());
    let outcome = run_index(
        &vcf,
        WriteIndex::Tbi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect("invariant: tbi builds");
    assert!(outcome.path.to_string_lossy().ends_with(".tbi"));
    // The TBI has its own magic: read it with the tabix reader.
    let index = noodles::tabix::fs::read(&outcome.path).expect("invariant: tbi reads");
    assert_eq!(index.reference_sequences().len(), 2);
    let _ = std::fs::remove_dir_all(&dir);

    // A position ≥ 2^29 cannot be represented in TBI.
    let mut wide = String::from(HEADER);
    wide.push_str("chr1\t600000000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n");
    let (dir2, vcf2) = write_fixture("tbi-wide", &wide);
    let err = run_index(
        &vcf2,
        WriteIndex::Tbi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect_err("invariant: TBI refuses 6e8");
    assert!(err.to_string().contains("TBI coordinates"), "{err}");
    let _ = std::fs::remove_dir_all(&dir2);
}

#[test]
fn unsorted_input_is_refused() {
    let mut text = String::from(HEADER);
    text.push_str("chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n");
    text.push_str("chr1\t50\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n");
    let (dir, vcf) = write_fixture("unsorted", &text);
    let err = run_index(
        &vcf,
        WriteIndex::Csi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect_err("invariant: unsorted refused");
    assert!(err.to_string().contains("ascending"), "{err}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// O4: the parallel index is byte-identical across thread counts (the chunk
/// framing and the seam chain make the record starts thread-independent).
#[test]
fn index_bytes_are_thread_count_independent() {
    let (dir, vcf) = write_fixture("indexthreads", &rows());
    let a = dir.join("a.csi");
    let b = dir.join("b.csi");
    run_index(
        &vcf,
        WriteIndex::Csi,
        Some(&a),
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 1,
            ..Default::default()
        }),
    )
    .expect("invariant: one thread");
    run_index(
        &vcf,
        WriteIndex::Csi,
        Some(&b),
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect("invariant: four threads");
    assert_eq!(
        std::fs::read(&a).expect("invariant: a"),
        std::fs::read(&b).expect("invariant: b")
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// Y6 batch G: the index `run_index` wrote is the same artifact
/// `open_regions` consumes for `-r`-style seeks — opening with a region must
/// yield exactly that region's records (the record predicate the filter and
/// stats drivers rely on).
#[test]
fn open_regions_consumes_its_own_index() {
    let (dir, vcf) = write_fixture("open-regions", &rows());
    let outcome = run_index(
        &vcf,
        WriteIndex::Csi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect("invariant: index builds");

    let opened = reed::open_regions(
        Some(&vcf),
        &[reed::Region {
            contig: "chr1".into(),
            start1: Some(50),
            end1: Some(300),
        }],
    )
    .expect("invariant: open with the built index");
    let (mut source, _facts, _meta) = opened.into_parts();
    let mut inflater = reed_io::bgzf::inflate::Inflater::new();
    let mut text = String::new();
    while let Some(chunk) = source.next_chunk().expect("invariant: chunk read") {
        let bytes = chunk.compressed.as_slice();
        let mut rest = bytes;
        while let Some(total) = reed_io::bgzf::block::parse_block_size(rest) {
            let mut out = Vec::new();
            inflater
                .inflate_block(&rest[..total], &mut out)
                .expect("invariant: block inflates");
            text.push_str(&String::from_utf8_lossy(&out));
            rest = &rest[total..];
        }
    }
    // The seek is byte-range only (the record predicate is the job's target
    // filter, covered elsewhere); the contract here is that every record the
    // region names arrives through the index-sliced source. Bin granularity
    // may add out-of-region records, so assert on the region's own records.
    let records: Vec<(String, u64)> = text
        .lines()
        // The first chunk may start mid-header-line (the header tail rides
        // the region slice); record lines start with the contig name.
        .filter(|l| l.starts_with("chr1\t") || l.starts_with("chr2\t"))
        .map(|l| {
            let mut it = l.split('\t');
            (
                it.next().expect("invariant: contig").to_string(),
                it.next()
                    .expect("invariant: pos")
                    .parse::<u64>()
                    .expect("invariant: pos numeric"),
            )
        })
        .collect();
    let inside: Vec<u64> = records
        .iter()
        .filter(|(c, p)| c == "chr1" && (50..=300).contains(p))
        .map(|(_, p)| *p)
        .collect();
    assert_eq!(inside, [100, 250], "{records:?}");

    let _ = std::fs::remove_dir_all(&dir);
    let _ = outcome;
}

/// doc_v20 S42: htslib derives a record's indexed span (rlen) from INFO/END
/// when ALT is symbolic (`<DEL>`), not from the REF length. `reed index`
/// (and the BCF encoder, and the filter's emit) all used the REF length, so
/// a spanning deletion recorded rlen=1 and region queries missed it. The
/// DEL here spans 100..30000 — across the CSI leaf-bin boundary at 16384 —
/// and the query at 20000 sits inside the span but outside the record's
/// first leaf bin, so it finds the DEL only when the index knows the span.
#[test]
fn s42_region_query_finds_spanning_symbolic_del() {
    let mut text = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=100000>\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"end\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n",
    );
    text.push_str("chr1\t100\t.\tA\t<DEL>\t50\tPASS\tEND=30000\tGT\t0/1\n");
    text.push_str("chr1\t20000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n");
    let (dir, vcf) = write_fixture("s42-del", &text);
    let outcome = run_index(
        &vcf,
        WriteIndex::Csi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect("invariant: index builds");
    assert_eq!(outcome.n_records, 2);

    // The records a chr1:20000-20000 region query covers.
    use noodles::csi::BinningIndex as _;
    let index = noodles::csi::fs::read(&outcome.path).expect("invariant: index reads");
    let start = noodles::core::Position::try_from(20_000_usize).expect("invariant: position");
    let interval = noodles::core::region::Interval::from(start..=start);
    let chunks = index.query(0, interval).expect("invariant: query");
    let mut reader =
        noodles::bgzf::io::Reader::new(std::fs::File::open(&vcf).expect("invariant: vcf"));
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
        "the spanning DEL must be found by a region query inside its span: {lines:?}"
    );
    // Control: the SNP at 20000 is found either way.
    assert!(
        lines.iter().any(|l| l.starts_with("chr1\t20000\t")),
        "the SNP inside the query is always found: {lines:?}"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

/// Regular gzip (no BGZF `BC` block) of the same text.
fn gzip(text: &str) -> Vec<u8> {
    use flate2::Compression;
    use flate2::write::GzEncoder;
    let mut enc = GzEncoder::new(Vec::new(), Compression::default());
    enc.write_all(text.as_bytes())
        .expect("invariant: gzip write");
    enc.finish().expect("invariant: gzip finish")
}

/// doc_v7 D7-3: tabix/CSI address BGZF blocks; a plain VCF or a regular gzip
/// stream has none, so indexing it must be refused — not silently written as
/// an all-zero-offset index.
#[test]
fn plain_and_gzip_inputs_are_refused() {
    let dir = std::env::temp_dir().join(format!("reed-index-plain-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");

    let plain = dir.join("in.vcf");
    std::fs::write(&plain, rows()).expect("invariant: write plain");
    let err = run_index(
        &plain,
        WriteIndex::Csi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect_err("plain VCF must be refused");
    assert!(err.to_string().contains("BGZF"), "{err}");

    let gz = dir.join("in.vcf.gz");
    std::fs::write(&gz, gzip(&rows())).expect("invariant: write gzip");
    let err = run_index(
        &gz,
        WriteIndex::Csi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect_err("regular gzip must be refused");
    assert!(err.to_string().contains("BGZF"), "{err}");

    // Control: the BGZF form still indexes.
    let (dir2, bgzf_path) = write_fixture("plain-control", &rows());
    run_index(
        &bgzf_path,
        WriteIndex::Csi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect("BGZF still indexes");

    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&dir2);
}

/// doc_v7 D7-15: Tabix has no BCF flavour, so `reed index -t` on a BCF input
/// must be refused (it used to write a VCF-format .tbi for a BCF).
#[test]
fn bcf_input_refuses_tbi() {
    let bcf = Path::new(env!("CARGO_MANIFEST_DIR")).join("../reed-io/tests/fixtures/bcf/fix.bcf");
    let err = run_index(
        &bcf,
        WriteIndex::Tbi,
        None,
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect_err("BCF + TBI must be refused");
    assert!(err.to_string().contains("CSI"), "{err}");
    // CSI still works on the same BCF.
    let out = std::env::temp_dir().join(format!("reed-bcf-csi-{}.csi", std::process::id()));
    run_index(
        &bcf,
        WriteIndex::Csi,
        Some(&out),
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 4,
            ..Default::default()
        }),
    )
    .expect("BCF + CSI must work");
    let _ = std::fs::remove_file(&out);
}

/// doc_v7 D7-16: a truncated BCF must produce an error, never an
/// out-of-bounds panic in `declared_total`.
#[test]
fn truncated_bcf_errors_without_panicking() {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("../reed-io/tests/fixtures/bcf/fix.bcf");
    let bytes = std::fs::read(&src).expect("invariant: fixture");
    let dir = std::env::temp_dir().join(format!("reed-bcf-trunc-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    // Several cut points exercise different crossing-record cases.
    for frac in [10_usize, 20, 50, 75, 90, 99] {
        let cut = bytes.len() * frac / 100;
        let out = dir.join(format!("in{frac}.bcf"));
        std::fs::write(&out, &bytes[..cut]).expect("invariant: write");
        let _ = run_index(
            &out,
            WriteIndex::Csi,
            None,
            &reed::RunContext::idle(&reed::ThreadBudget {
                threads: 4,
                ..Default::default()
            }),
        )
        .expect_err("a truncated BCF must be reported, not panic");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v28 V28-06: the index is written only after `FrameChain` confirms the
/// BCF tail. A truncated input must leave the previous index byte-identical.
#[test]
fn truncated_bcf_keeps_the_previous_index() {
    let dir = std::env::temp_dir().join(format!("reed-index-trunc-keep-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let input = support::truncated_bcf(&dir, "truncated.bcf");
    let index = dir.join("truncated.bcf.csi");
    std::fs::write(&index, b"previous complete index").expect("invariant: old index");
    let err = run_index(
        &input,
        WriteIndex::Csi,
        Some(&index),
        &reed::RunContext::idle(&reed::ThreadBudget {
            threads: 1,
            ..Default::default()
        }),
    )
    .expect_err("a truncated BCF must be reported");
    assert!(err.to_string().contains("truncated"), "{err}");
    assert_eq!(
        std::fs::read(&index).expect("invariant: old index still exists"),
        b"previous complete index",
        "a failed run must not publish a new index"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
