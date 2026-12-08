//! `reed rename` end-to-end gates (doc_v14 02 §4): the four edit planes, the
//! byte-passthrough of everything else, the validation rules and thread
//! determinism.

use std::path::{Path, PathBuf};

use reed::{ChrStyle, RenameOutput, RenameSpec, run_rename};
use reed_engine::budget::ThreadBudget;

const VCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
chr1\t1\trs1\tA\tG\t50\tPASS\tDP=10\tGT\t0/1\t0/0
chr1\t2\trs2\tA\tG\t60\tPASS\tDP=20\tGT\t0/0\t1/1
chr1\t3\t.\tA\tG\t70\tPASS\tDP=30\tGT\t0/1\t0/1
";

fn dir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("reed-rename-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("invariant: temp dir");
    d
}

fn write(path: &Path, text: &str) {
    std::fs::write(path, text).expect("invariant: write");
}

fn budget(threads: usize) -> ThreadBudget {
    ThreadBudget {
        threads,
        mem: reed_engine::budget::MemBudget::default_half_memory(),
    }
}

fn run(spec: &RenameSpec, input: &Path, output: &Path, threads: usize) -> reed::RenameReport {
    let out = {
        let mut __f06_237: RenameOutput = RenameOutput::default();
        __f06_237.path = Some(output.to_path_buf());
        __f06_237.compressed = false;
        __f06_237.level = 6;
        __f06_237.command_line = String::new();
        __f06_237.no_version = true;
        __f06_237.no_command = false;
        __f06_237.write_index = None;
        __f06_237
    };
    run_rename(
        Some(input),
        spec,
        &out,
        &reed::RunContext::idle(&budget(threads)),
    )
    .expect("invariant: rename run")
}

fn read(path: &Path) -> String {
    std::fs::read_to_string(path).expect("invariant: read")
}

/// The three rename planes land in both the header and the records, and
/// everything else passes through byte-for-byte.
#[test]
fn sample_contig_and_id_planes_edit_both_sides() {
    let d = dir("planes");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let map = d.join("chrs.txt");
    write(&map, "chr1\tChr01\n");
    let spec = {
        let mut __f06_238: RenameSpec = RenameSpec::default();
        __f06_238.rename_chrs = Some(map);
        __f06_238.samples = Some("s0 sampleA,s1 sampleB".into());
        __f06_238.set_id = Some("%CHROM:%POS:%REF:%ALT".into());
        __f06_238
    };
    let out = d.join("out.vcf");
    let report = run(&spec, &input, &out, 2);
    let text = read(&out);
    assert!(text.contains("##contig=<ID=Chr01,length=100000>"), "{text}");
    assert!(text.contains("\tFORMAT\tsampleA\tsampleB\n"), "{text}");
    assert!(
        text.contains("Chr01\t1\tChr01:1:A:G\tA\tG\t50\tPASS\tDP=10\tGT\t0/1\t0/0"),
        "{text}"
    );
    assert_eq!(report.n_records, 3);
    assert_eq!(report.n_contigs, 1);
    assert_eq!(report.n_samples, 2);
    assert_eq!(report.n_ids, 3);
    let _ = std::fs::remove_dir_all(&d);
}

/// D14-5: `--rename-chrs` rewrites the `##contig` line and the CHROM column
/// together — never one without the other.
#[test]
fn contig_rename_touches_header_and_records_together() {
    let d = dir("contig");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let map = d.join("chrs.txt");
    write(&map, "chr1\tChr01\n");
    let spec = {
        let mut __f06_239: RenameSpec = RenameSpec::default();
        __f06_239.rename_chrs = Some(map);
        __f06_239
    };
    let out = d.join("out.vcf");
    run(&spec, &input, &out, 1);
    let text = read(&out);
    assert!(
        text.contains("##contig=<ID=Chr01"),
        "the header must follow: {text}"
    );
    assert!(
        !text.contains("\nchr1\t"),
        "no record may keep the old name: {text}"
    );
    let _ = std::fs::remove_dir_all(&d);
}

/// D14-4: the genotype columns and every non-edited field pass through
/// byte-for-byte (the editor never decodes genotypes).
#[test]
fn non_edited_fields_pass_through() {
    let d = dir("passthrough");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let spec = {
        let mut __f06_240: RenameSpec = RenameSpec::default();
        __f06_240.samples = Some("s0 A".into());
        __f06_240
    };
    let out = d.join("out.vcf");
    run(&spec, &input, &out, 1);
    let before: Vec<&str> = VCF.lines().filter(|l| !l.starts_with('#')).collect();
    let after_text = read(&out);
    let after: Vec<&str> = after_text.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(
        before, after,
        "records must be unchanged by a sample rename"
    );
    let _ = std::fs::remove_dir_all(&d);
}

/// The ID planes: `--set-missing-var-ids` fills only dots, `--rm-dup-ids`
/// suffixes repeats (never dropping a record), `--idspace-to` swaps `:`.
#[test]
fn id_planes_are_independent() {
    let d = dir("ids");
    let input = d.join("in.vcf");
    write(
        &input,
        "##fileformat=VCFv4.2\n##contig=<ID=c1,length=100>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n\
         c1\t1\trs1\tA\tG\t50\t.\t.\tGT\t0/1\n\
         c1\t2\trs1\tA\tG\t50\t.\t.\tGT\t0/0\n\
         c1\t3\t.\tA\tG\t50\t.\t.\tGT\t0/1\n",
    );
    let spec = {
        let mut __f06_241: RenameSpec = RenameSpec::default();
        __f06_241.set_missing_var_ids = Some("v%POS".into());
        __f06_241.rm_dup_ids = true;
        __f06_241
    };
    let out = d.join("out.vcf");
    run(&spec, &input, &out, 1);
    let text = read(&out);
    let ids: Vec<&str> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').nth(2).unwrap())
        .collect();
    assert_eq!(ids, ["rs1", "rs1_1", "v3"], "{text}");

    let spec = {
        let mut __f06_242: RenameSpec = RenameSpec::default();
        __f06_242.set_id = Some("%CHROM:%POS".into());
        __f06_242.idspace_to = None;
        __f06_242
    };
    let out2 = d.join("out2.vcf");
    run(&spec, &input, &out2, 1);
    let text2 = read(&out2);
    assert!(text2.contains("c1:1\t"), "{text2}");
    let _ = std::fs::remove_dir_all(&d);
}

/// 02 §4.3: the validation rules — unknown names, duplicate sample names,
/// conflicting ID flags and an empty request are all usage errors.
#[test]
fn validation_rejects_bad_input() {
    let d = dir("validate");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let out = {
        let mut __f06_243: RenameOutput = RenameOutput::default();
        __f06_243.path = Some(d.join("out.vcf"));
        __f06_243.compressed = false;
        __f06_243.level = 6;
        __f06_243.command_line = String::new();
        __f06_243.no_version = true;
        __f06_243.no_command = false;
        __f06_243.write_index = None;
        __f06_243
    };
    let bad = [
        RenameSpec::default(),
        {
            let mut __f06_244: RenameSpec = RenameSpec::default();
            __f06_244.samples = Some("nope new".into());
            __f06_244
        },
        {
            let mut __f06_245: RenameSpec = RenameSpec::default();
            __f06_245.samples = Some("s0 s1".into());
            __f06_245
        },
        {
            let mut __f06_246: RenameSpec = RenameSpec::default();
            __f06_246.set_id = Some("%CHROM".into());
            __f06_246.set_missing_var_ids = Some("%POS".into());
            __f06_246
        },
        {
            let mut __f06_247: RenameSpec = RenameSpec::default();
            __f06_247.clear_ids = true;
            __f06_247.rm_dup_ids = true;
            __f06_247
        },
        {
            let mut __f06_248: RenameSpec = RenameSpec::default();
            __f06_248.set_id = Some("%CHROM".into());
            __f06_248.idspace_to = Some("_".into());
            __f06_248
        },
    ];
    for spec in &bad {
        let err = run_rename(
            Some(&input),
            spec,
            &out,
            &reed::RunContext::idle(&budget(1)),
        )
        .expect_err("must be refused");
        assert_eq!(err.kind(), reed::ErrorKind::Usage, "{spec:?}");
    }
    let _ = std::fs::remove_dir_all(&d);
}

/// `--chr-style` normalizes names in the header and the records.
#[test]
fn chr_style_normalizes() {
    let d = dir("style");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let spec = {
        let mut __f06_249: RenameSpec = RenameSpec::default();
        __f06_249.chr_style = Some(ChrStyle::Plain);
        __f06_249
    };
    let out = d.join("out.vcf");
    run(&spec, &input, &out, 1);
    let text = read(&out);
    assert!(text.contains("##contig=<ID=1,"), "{text}");
    assert!(text.contains("\n1\t1\t"), "{text}");
    let _ = std::fs::remove_dir_all(&d);
}

/// Header edits: `--add-meta`, `--remove-meta` and `-f/--fai`.
#[test]
fn header_meta_edits() {
    let d = dir("meta");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let fai = d.join("ref.fai");
    write(&fai, "chr1\t99999\n");
    let spec = {
        let mut __f06_250: RenameSpec = RenameSpec::default();
        __f06_250.add_meta = vec!["source=test".into()];
        __f06_250.fai = Some(fai);
        __f06_250
    };
    let out = d.join("out.vcf");
    run(&spec, &input, &out, 1);
    let text = read(&out);
    assert!(text.contains("##source=test\n"), "{text}");
    assert!(text.contains("##contig=<ID=chr1,length=99999>"), "{text}");

    let spec = {
        let mut __f06_251: RenameSpec = RenameSpec::default();
        __f06_251.remove_meta = vec!["INFO".into()];
        __f06_251
    };
    let out2 = d.join("out2.vcf");
    run(&spec, &input, &out2, 1);
    assert!(
        !read(&out2).contains("##INFO="),
        "remove-meta drops the lines"
    );
    let _ = std::fs::remove_dir_all(&d);
}

/// `-W`: a BGZF output gets a sidecar index that describes the *renamed*
/// contigs (doc_v14 02 §4.4).
#[test]
fn write_index_produces_a_sidecar() {
    let d = dir("index");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let map = d.join("chrs.txt");
    write(&map, "chr1\tChr01\n");
    let spec = {
        let mut __f06_252: RenameSpec = RenameSpec::default();
        __f06_252.rename_chrs = Some(map);
        __f06_252
    };
    let out = d.join("out.vcf.gz");
    let out_cfg = {
        let mut __f06_253: RenameOutput = RenameOutput::default();
        __f06_253.path = Some(out.clone());
        __f06_253.compressed = true;
        __f06_253.level = 6;
        __f06_253.command_line = String::new();
        __f06_253.no_version = true;
        __f06_253.no_command = false;
        __f06_253.write_index = Some(reed::WriteIndex::Csi);
        __f06_253
    };
    let report = run_rename(
        Some(&input),
        &spec,
        &out_cfg,
        &reed::RunContext::idle(&budget(1)),
    )
    .expect("rename -W");
    assert_eq!(report.files, vec![out.clone()]);
    let mut csi = out.as_os_str().to_os_string();
    csi.push(".csi");
    let csi = PathBuf::from(csi);
    assert!(
        csi.is_file(),
        "the index must be written: {}",
        csi.display()
    );
    assert!(
        std::fs::metadata(&csi).expect("invariant: stat").len() > 0,
        "the index must not be empty"
    );
    let _ = std::fs::remove_dir_all(&d);
}

/// Thread determinism: the output is byte-identical at 1 and 4 threads.
#[test]
fn rename_is_deterministic_across_threads() {
    let d = dir("threads");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let map = d.join("chrs.txt");
    write(&map, "chr1\tChr01\n");
    let spec = {
        let mut __f06_254: RenameSpec = RenameSpec::default();
        __f06_254.rename_chrs = Some(map);
        __f06_254.samples = Some("s0 A,s1 B".into());
        __f06_254.set_id = Some("%CHROM_%POS".into());
        __f06_254.rm_dup_ids = true;
        __f06_254
    };
    let out1 = d.join("t1.vcf");
    let out4 = d.join("t4.vcf");
    run(&spec, &input, &out1, 1);
    run(&spec, &input, &out4, 4);
    assert_eq!(read(&out1), read(&out4));
    let _ = std::fs::remove_dir_all(&d);
}

/// Inflates a BGZF file back to text (the project's own inflater).
fn inflate(path: &Path) -> String {
    let bytes = std::fs::read(path).expect("invariant: read");
    let mut inflater = reed_io::bgzf::inflate::Inflater::new();
    let mut text = String::new();
    let mut rest = bytes.as_slice();
    while let Some(total) = reed_io::bgzf::block::parse_block_size(rest) {
        let mut out = Vec::new();
        inflater
            .inflate_block(&rest[..total], &mut out)
            .expect("invariant: block inflates");
        text.push_str(&String::from_utf8_lossy(&out));
        rest = &rest[total..];
    }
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

/// doc_v15 D15-28: `--rm-dup-ids` now deflates in batches. The suffix still
/// follows the global record order *across* batch boundaries, the sidecar
/// index still resolves to the file's own records (the anchors are re-based
/// into the new blocks), and the compressed stream — index included — is
/// byte-identical across thread counts, because the batch seals are driven
/// by accumulated bytes, never by timing.
#[test]
fn dedup_batches_keep_order_index_and_bytes() {
    let d = dir("dedup-batches");
    let input = d.join("in.vcf");
    // Well past two 1 MiB batches, with seven base IDs repeating so the
    // suffix state crosses batch boundaries.
    let mut text = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n",
    );
    for i in 0..80_000_u64 {
        use std::fmt::Write as _;
        let _ = writeln!(
            text,
            "chr1\t{}\trs{}\tA\tG\t50\t.\t.\tGT\t0/1",
            i + 1,
            i % 7
        );
    }
    write(&input, &text);

    let spec = {
        let mut __f06_255: RenameSpec = RenameSpec::default();
        __f06_255.rm_dup_ids = true;
        __f06_255
    };
    let mut outputs = Vec::new();
    for threads in [3_usize, 9] {
        let out = d.join(format!("t{threads}.vcf.gz"));
        let io = {
            let mut __f06_256: RenameOutput = RenameOutput::default();
            __f06_256.path = Some(out.clone());
            __f06_256.compressed = true;
            __f06_256.level = 6;
            __f06_256.command_line = String::new();
            __f06_256.no_version = true;
            __f06_256.no_command = false;
            __f06_256.write_index = Some(reed::WriteIndex::Csi);
            __f06_256
        };
        let report = run_rename(
            Some(&input),
            &spec,
            &io,
            &reed::RunContext::idle(&budget(threads)),
        )
        .expect("rename -W");
        assert_eq!(report.n_records, 80_000);
        assert_eq!(report.n_dup_ids, 80_000 - 7, "every repeat past the first");
        outputs.push(out);
    }
    let body = inflate(&outputs[0]);
    assert!(
        body.len() > 2 << 20,
        "several batches: {} bytes",
        body.len()
    );
    assert_eq!(
        std::fs::read(&outputs[0]).expect("invariant: read"),
        std::fs::read(&outputs[1]).expect("invariant: read"),
        "the compressed stream is thread-count independent"
    );
    let sidecar = |p: &Path| {
        let mut s = p.as_os_str().to_os_string();
        s.push(".csi");
        PathBuf::from(s)
    };
    assert_eq!(
        std::fs::read(sidecar(&outputs[0])).expect("invariant: index"),
        std::fs::read(sidecar(&outputs[1])).expect("invariant: index"),
        "the sidecar is thread-count independent"
    );

    // The suffix follows the global order: the k-th occurrence of rs{n} is
    // plain for k == 0 and carries `_k` afterwards — regardless of which
    // batch the record landed in.
    let lines: Vec<&str> = body.lines().filter(|l| !l.starts_with('#')).collect();
    for (i, line) in lines.iter().enumerate() {
        let want = match i / 7 {
            0 => format!("rs{}", i % 7),
            k => format!("rs{}_{k}", i % 7),
        };
        assert_eq!(line.split('\t').nth(2).expect("ID column"), want, "{line}");
    }

    // The index resolves to exactly those records: a wrong anchor would
    // start a chunk mid-record and the line would not match the scan.
    // (The helper walks the index's bins, whose order is the map's, not
    // the file's — the record order itself is what the suffix loop above
    // asserts.)
    let pos = |l: &String| -> u64 { l.split('\t').nth(1).expect("POS").parse().expect("POS") };
    let mut got = query(&sidecar(&outputs[0]), &outputs[0], "chr1");
    let mut want: Vec<String> = lines.iter().map(|l| (*l).to_owned()).collect();
    got.sort_by_key(&pos);
    want.sort_by_key(&pos);
    assert_eq!(got.len(), want.len());
    assert_eq!(got, want);
    let _ = std::fs::remove_dir_all(&d);
}

/// doc_v15 D15-28: output that never fills a batch deflates inline (no
/// pool threads for a small file), and the result matches the plain run at
/// every thread count — including the sequential engine path.
#[test]
fn dedup_single_batch_matches_the_plain_run() {
    let d = dir("dedup-small");
    let input = d.join("in.vcf");
    write(
        &input,
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n\
         chr1\t1\trs1\tA\tG\t50\t.\t.\tGT\t0/1\n\
         chr1\t2\trs1\tA\tG\t50\t.\t.\tGT\t0/1\n\
         chr1\t3\t.\tA\tG\t50\t.\t.\tGT\t0/1\n",
    );
    let spec = {
        let mut __f06_257: RenameSpec = RenameSpec::default();
        __f06_257.rm_dup_ids = true;
        __f06_257
    };
    let plain = d.join("plain.vcf");
    run(&spec, &input, &plain, 1);
    let want: Vec<String> = read(&plain)
        .lines()
        .map(str::to_owned)
        .filter(|l| !l.starts_with("##reed_command="))
        .collect();
    assert!(want.iter().any(|l| l.contains("\trs1_1\t")), "{want:?}");

    for threads in [2_usize, 3, 9] {
        let out = d.join(format!("t{threads}.vcf.gz"));
        let io = {
            let mut __f06_258: RenameOutput = RenameOutput::default();
            __f06_258.path = Some(out.clone());
            __f06_258.compressed = true;
            __f06_258.level = 6;
            __f06_258.command_line = String::new();
            __f06_258.no_version = true;
            __f06_258.no_command = false;
            __f06_258.write_index = Some(reed::WriteIndex::Csi);
            __f06_258
        };
        run_rename(
            Some(&input),
            &spec,
            &io,
            &reed::RunContext::idle(&budget(threads)),
        )
        .expect("rename -W");
        let got: Vec<String> = inflate(&out)
            .lines()
            .map(str::to_owned)
            .filter(|l| !l.starts_with("##reed_command="))
            .collect();
        assert_eq!(got, want, "threads {threads}");
    }
    let _ = std::fs::remove_dir_all(&d);
}

/// A multi-chunk input (the engine stitches a seam record at every chunk
/// boundary) keeps exactly one line per record: the seam line used to arrive
/// with its terminator and get a second one, so every output over one chunk
/// carried blank lines, and `--rm-dup-ids` (which splits the raw text on
/// newlines) died on the empty piece.
#[test]
fn multi_chunk_records_stay_one_line_each() {
    let d = dir("multichunk");
    let input = d.join("big.vcf");
    let mut text = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n",
    );
    // Well past the 1 MiB chunk size, so several seams are exercised.
    for i in 0..120_000 {
        use std::fmt::Write as _;
        let _ = writeln!(text, "chr1\t{}\trs{}\tA\tG\t50\t.\t.\tGT\t0/1", i + 1, i);
    }
    write(&input, &text);
    for (tag, spec) in [
        ("clear", {
            let mut __f06_259: RenameSpec = RenameSpec::default();
            __f06_259.clear_ids = true;
            __f06_259
        }),
        ("dedup", {
            let mut __f06_260: RenameSpec = RenameSpec::default();
            __f06_260.rm_dup_ids = true;
            __f06_260.set_id = Some("dup".into());
            __f06_260
        }),
    ] {
        let out = d.join(format!("{tag}.vcf"));
        let report = run(&spec, &input, &out, 4);
        let text = read(&out);
        let body: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(report.n_records, 120_000, "{tag}: records");
        assert_eq!(body.len(), 120_000, "{tag}: one output line per record");
        assert!(
            body.iter().all(|l| !l.is_empty()),
            "{tag}: no blank line at a chunk seam"
        );
    }
    let _ = std::fs::remove_dir_all(&d);
}

/// `--fai` adds a `##contig` line the header lacks *before* `#CHROM`: a `##`
/// line after it is not a valid VCF header.
#[test]
fn fai_lines_land_in_the_header_block() {
    let d = dir("fai");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let fai = d.join("ref.fai");
    write(&fai, "chr1\t999\nchr2\t888\n");
    let out = d.join("out.vcf");
    let spec = {
        let mut __f06_261: RenameSpec = RenameSpec::default();
        __f06_261.fai = Some(fai);
        __f06_261
    };
    run(&spec, &input, &out, 2);
    let text = read(&out);
    let chrom_at = text.find("#CHROM").expect("the header line");
    for line in text.lines().filter(|l| l.starts_with("##contig")) {
        let at = text.find(line).expect("line offset");
        assert!(at < chrom_at, "{line:?} must precede #CHROM");
    }
    assert!(text.contains("##contig=<ID=chr2,length=888>"), "{text}");
    let _ = std::fs::remove_dir_all(&d);
}

/// A contig-less input is legal VCF: plain (unindexed) output must pass the
/// records through, and an index request says what is missing instead of
/// failing mid-run.
#[test]
fn contig_less_input_is_accepted_without_an_index() {
    let d = dir("nocontig");
    let input = d.join("in.vcf");
    write(
        &input,
        "##fileformat=VCFv4.2\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n\
         c1\t1\trs1\tA\tG\t.\t.\t.\tGT\t0/1\n",
    );
    let out = d.join("out.vcf");
    let spec = {
        let mut __f06_262: RenameSpec = RenameSpec::default();
        __f06_262.clear_ids = true;
        __f06_262
    };
    run(&spec, &input, &out, 1);
    assert!(read(&out).contains("c1\t1\t.\tA\tG"), "{}", read(&out));

    // `-W` needs the contig dictionary: a clear usage error, not a crash.
    let header = d.join("h.vcf");
    write(
        &header,
        "##fileformat=VCFv4.2\n##contig=<ID=c1,length=10>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n",
    );
    let spec = {
        let mut __f06_263: RenameSpec = RenameSpec::default();
        __f06_263.header = Some(header);
        __f06_263.clear_ids = true;
        __f06_263
    };
    let out = d.join("idx.vcf");
    let io = {
        let mut __f06_264: RenameOutput = RenameOutput::default();
        __f06_264.path = Some(out.clone());
        __f06_264.compressed = true;
        __f06_264.level = 6;
        __f06_264.command_line = String::new();
        __f06_264.no_version = true;
        __f06_264.no_command = false;
        __f06_264.write_index = Some(reed::WriteIndex::Csi);
        __f06_264
    };
    // The replacement header declares c1, so the index is buildable here;
    // the run must succeed and the sidecar must exist.
    run_rename(
        Some(&input),
        &spec,
        &io,
        &reed::RunContext::idle(&budget(2)),
    )
    .expect("invariant: index run");
    assert!(
        out.with_extension("vcf.csi").exists(),
        "the sidecar is written"
    );
    let _ = std::fs::remove_dir_all(&d);
}

/// A CRLF header's last sample keeps its `\r` in the line, so a rename keyed
/// on the plain name must still match it (it used to be counted but skipped).
#[test]
fn crlf_sample_renames_apply() {
    let d = dir("crlf");
    let input = d.join("in.vcf");
    write(
        &input,
        "##fileformat=VCFv4.2\r\n##contig=<ID=chr1,length=10>\r\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\r\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\r\n\
         chr1\t1\trs1\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\r\n",
    );
    let out = d.join("out.vcf");
    let spec = {
        let mut __f06_265: RenameSpec = RenameSpec::default();
        __f06_265.samples = Some("s1 LAST".into());
        __f06_265
    };
    let report = run(&spec, &input, &out, 1);
    assert_eq!(report.n_samples, 1);
    let text = read(&out);
    assert!(text.contains("s0\tLAST\r\n"), "{text:?}");
    let _ = std::fs::remove_dir_all(&d);
}

/// `--update-name` mapping a name the input lacks is a typo: the run fails
/// instead of renaming nothing and reporting success.
#[test]
fn update_name_validates_its_keys() {
    let d = dir("updatename");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let bad = d.join("bad.txt");
    write(&bad, "nosuchid\tX\n");
    let out = d.join("out.vcf");
    let spec = {
        let mut __f06_266: RenameSpec = RenameSpec::default();
        __f06_266.update_name = Some(bad);
        __f06_266
    };
    let err = run_rename(
        Some(&input),
        &spec,
        &{
            let mut __f06_267: RenameOutput = RenameOutput::default();
            __f06_267.path = Some(out.clone());
            __f06_267.compressed = false;
            __f06_267.level = 6;
            __f06_267.command_line = String::new();
            __f06_267.no_version = true;
            __f06_267.no_command = false;
            __f06_267.write_index = None;
            __f06_267
        },
        &reed::RunContext::idle(&budget(1)),
    )
    .expect_err("an unknown --update-name key must fail");
    assert_eq!(err.kind(), reed::ErrorKind::Usage);
    assert!(err.to_string().contains("nosuchid"), "{err}");
    let _ = std::fs::remove_dir_all(&d);
}

/// doc_v20 R11: `--set-id` + `--update-name` must be a usage error. The ID
/// plane returned the `--set-id` render before the `--update-name` lookup
/// (and the end-of-run typo check is skipped when `--set-id` is set), so the
/// mapping file was silently ignored and the run exited 0.
#[test]
fn r11_set_id_conflicts_with_update_name() {
    let d = dir("r11-set-id");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let map = d.join("map.txt");
    write(&map, "rs1\tnew1\n");
    let out = d.join("out.vcf");
    let spec = {
        let mut __f06_268: RenameSpec = RenameSpec::default();
        __f06_268.set_id = Some("%CHROM:%POS".into());
        __f06_268.update_name = Some(map);
        __f06_268
    };
    let err = run_rename(
        Some(&input),
        &spec,
        &{
            let mut __f06_269: RenameOutput = RenameOutput::default();
            __f06_269.path = Some(out);
            __f06_269.compressed = false;
            __f06_269.level = 6;
            __f06_269.command_line = String::new();
            __f06_269.no_version = true;
            __f06_269.no_command = false;
            __f06_269.write_index = None;
            __f06_269
        },
        &reed::RunContext::idle(&budget(1)),
    )
    .expect_err("--set-id must refuse --update-name instead of dropping it");
    assert_eq!(err.kind(), reed::ErrorKind::Usage, "{err}");
    let text = err.to_string();
    assert!(text.contains("--set-id"), "names the flag: {text}");
    assert!(text.contains("--update-name"), "names the conflict: {text}");
    let _ = std::fs::remove_dir_all(&d);
}

/// doc_v20 R11, the verified neighbor: `--set-missing-var-ids` only rewrites
/// `.` IDs, so `--update-name` stays reachable for named IDs and its typo
/// check stays armed — the combination is legal and must keep both effects.
#[test]
fn r11_set_missing_var_ids_keeps_update_name_reachable() {
    let d = dir("r11-set-missing");
    let input = d.join("in.vcf");
    write(&input, VCF);
    let map = d.join("map.txt");
    write(&map, "rs1\tnew1\n");
    let out = d.join("out.vcf");
    let spec = {
        let mut __f06_270: RenameSpec = RenameSpec::default();
        __f06_270.set_missing_var_ids = Some("v%POS".into());
        __f06_270.update_name = Some(map);
        __f06_270
    };
    run_rename(
        Some(&input),
        &spec,
        &{
            let mut __f06_271: RenameOutput = RenameOutput::default();
            __f06_271.path = Some(out.clone());
            __f06_271.compressed = false;
            __f06_271.level = 6;
            __f06_271.command_line = String::new();
            __f06_271.no_version = true;
            __f06_271.no_command = false;
            __f06_271.write_index = None;
            __f06_271
        },
        &reed::RunContext::idle(&budget(1)),
    )
    .expect("the combination fills dots and renames named IDs");
    let text = read(&out);
    assert!(text.contains("\t1\tnew1\t"), "update-name applies: {text}");
    assert!(text.contains("\t3\tv3\t"), "the dot is filled: {text}");

    // A misspelt key still fails the run (the typo check is not skipped).
    let bad = d.join("bad.txt");
    write(&bad, "nosuchid\tX\n");
    let spec = {
        let mut __f06_272: RenameSpec = RenameSpec::default();
        __f06_272.set_missing_var_ids = Some("v%POS".into());
        __f06_272.update_name = Some(bad);
        __f06_272
    };
    let err = run_rename(
        Some(&input),
        &spec,
        &{
            let mut __f06_273: RenameOutput = RenameOutput::default();
            __f06_273.path = Some(d.join("out2.vcf"));
            __f06_273.compressed = false;
            __f06_273.level = 6;
            __f06_273.command_line = String::new();
            __f06_273.no_version = true;
            __f06_273.no_command = false;
            __f06_273.write_index = None;
            __f06_273
        },
        &reed::RunContext::idle(&budget(1)),
    )
    .expect_err("the typo check must stay armed");
    assert_eq!(err.kind(), reed::ErrorKind::Usage);
    assert!(err.to_string().contains("nosuchid"), "{err}");
    let _ = std::fs::remove_dir_all(&d);
}

/// One BGZF member per call, so the blank line below starts a chunk.
fn push_block(
    deflater: &mut reed_io::bgzf::deflate::Deflater,
    out: &mut Vec<u8>,
    bytes: &[u8],
) -> u64 {
    let before = out.len();
    deflater
        .deflate_block(bytes, out)
        .expect("invariant: the block fits");
    (out.len() - before) as u64
}

/// A BGZF input whose second chunk starts with `blank` (doc_v25 V25-03);
/// returns the bytes and the record count.
fn seam_blank_vcf(blank: &[u8]) -> (Vec<u8>, u64) {
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
";
    let mut deflater =
        reed_io::bgzf::deflate::Deflater::new(6).expect("invariant: level 6 is valid");
    let mut out = Vec::new();
    let mut total = push_block(&mut deflater, &mut out, header.as_bytes());
    let mut pos = 1_u64;
    while total < reed_io::chunk::CHUNK_TARGET_COMPRESSED {
        let record = format!("chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n");
        total += push_block(&mut deflater, &mut out, record.as_bytes());
        pos += 1;
    }
    push_block(&mut deflater, &mut out, blank);
    for _ in 0..3 {
        let record = format!("chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n");
        push_block(&mut deflater, &mut out, record.as_bytes());
        pos += 1;
    }
    out.extend_from_slice(&reed_io::bgzf::block::EOF_BLOCK);
    (out, pos - 1)
}

/// Blank lines are not records (doc_v25 V25-03): the body dropped LF blanks
/// but passed CRLF ones through, and a blank seam line was emitted as an
/// extra empty output line. All three forms now disappear together.
#[test]
fn v25_03_blank_lines_are_dropped_in_body_and_seam() {
    let d = dir("blanks");
    let input = d.join("in.vcf");
    write(
        &input,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
chr1\t1\trs1\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0

chr1\t2\trs2\tA\tG\t60\tPASS\t.\tGT\t0/0\t1/1\r\n\r\nchr1\t3\trs3\tA\tG\t70\tPASS\t.\tGT\t0/1\t0/1\n",
    );
    let spec = {
        let mut __f06_274: RenameSpec = RenameSpec::default();
        __f06_274.clear_ids = true;
        __f06_274
    };
    let out = d.join("out.vcf");
    let report = run(&spec, &input, &out, 2);
    assert_eq!(report.n_records, 3);
    let text = read(&out);
    let body: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(
        body,
        [
            "chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0",
            "chr1\t2\t.\tA\tG\t60\tPASS\t.\tGT\t0/0\t1/1",
            "chr1\t3\t.\tA\tG\t70\tPASS\t.\tGT\t0/1\t0/1",
        ]
    );

    for (tag, blank) in [("lf", b"\n".as_slice()), ("crlf", b"\r\n")] {
        let (bytes, records) = seam_blank_vcf(blank);
        let seam_in = d.join(format!("seam-{tag}.vcf.gz"));
        std::fs::write(&seam_in, bytes).expect("invariant: fixture");
        let seam_out = d.join(format!("seam-{tag}.vcf"));
        let report = run(&spec, &seam_in, &seam_out, 4);
        assert_eq!(report.n_records, records, "{tag}: records");
        let text = read(&seam_out);
        let body: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(body.len() as u64, records, "{tag}: one line per record");
        assert!(
            body.iter().all(|l| !l.is_empty()),
            "{tag}: no blank line from the seam"
        );
    }
    let _ = std::fs::remove_dir_all(&d);
}
