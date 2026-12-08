//! `reed convert` acceptance (docs/rounds/v13): the expected bytes are the
//! *actual* outputs of the reference tools on the same fixture — vcf2phylip
//! 2.9 (PHYLIP/FASTA/NEXUS/binary-NEXUS/used_sites), vcftools 0.1.18
//! (`--012`) and vcf2msa (regions mapped to reed's inclusive convention) —
//! recorded in gold/popgen/run_convert_parity.sh.

use std::path::Path;

use reed::{
    ConvertRequest, ConvertTarget, PhyloFormats, PhyloOptions, PopgenRequest, Populations,
    SfsRequest, run_convert, run_popgen,
};
use reed::{MemBudget, ThreadBudget};

/// The phylogenetic fixture: 20 records over 8 samples, covering biallelic
/// and multiallelic SNPs, MNPs, indels, `*`/`<NON_REF>`/`.` ALT values,
/// phased and haploid genotypes, half calls, a fully missing sample and one
/// malformed (column-count) line.
const VCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##contig=<ID=chr2,length=100000>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3\ts4\ts5\ts6\ts7
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/0\t0/0\t0/1\t0/1\t1/1\t1/1\t./.
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\t0/1\t0/1\t1/1\t1/1\t./.
chr1\t3\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\t0/0\t0/1\t1/1\t1/1\t./.
chr1\t4\t.\tC\tT\t50\tPASS\t.\tGT\t0/0\t0/0\t0/0\t0/0\t0/1\t1/1\t1/1\t./.
chr1\t5\t.\tA\tG,T\t50\tPASS\t.\tGT\t0/0\t0/1\t2/2\t1/2\t0/2\t1/1\t2/2\t./.
chr1\t6\t.\tAT\tGC\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\t0/1\t1/1\t0/0\t0/1\t./.
chr1\t7\t.\tA\tGT\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\t0/1\t1/1\t0/0\t0/1\t./.
chr1\t8\t.\tA\tG,*\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\t2/2\t0/2\t1/1\t2/2\t./.
chr1\t9\t.\tA\t<NON_REF>\t50\tPASS\t.\tGT\t0/0\t0/0\t0/0\t0/1\t0/1\t1/1\t1/1\t./.
chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/0\t0/0\t0/0\t0/0\t0/0\t0/0\t./.
chr1\t11\t.\tA\tG\t50\tPASS\t.\tGT\t0|1\t1|0\t0|0\t1|1\t0/0\t0/1\t1/1\t./.
chr1\t12\t.\tA\tG\t50\tPASS\t.\tGT\t0\t0\t1\t1\t0\t1\t0\t1
chr1\t14\t.\tA\tG\t50\tPASS\t.\tGT\t0/.\t0/0\t0/0\t0/0\t0/1\t1/1\t1/1\t./.
chr1\t15\t.\tA\t.\t50\tPASS\t.\tGT\t0/0\t0/0\t0/0\t0/0\t0/0\t0/0\t0/0\t./.
chr1\t16\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1
chr2\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\t0/0\t0/1\t1/1\t0/0\t./.
chr2\t2\t.\tC\tA\t50\tPASS\t.\tGT\t0/0\t0/0\t0/1\t1/1\t0/0\t0/1\t1/1\t./.
chr2\t3\t.\tT\tG\t50\tPASS\t.\tGT\t0/1\t1/1\t0/0\t0/1\t1/1\t0/0\t0/1\t./.
chr2\t4\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\t0/0\t0/1\t1/1\t0/0\t./.
chr2\t5\t.\tG\tT\t50\tPASS\t.\tGT\t0/1\t0/1\t0/1\t0/1\t0/1\t0/1\t0/1\t./.
";

/// vcf2phylip 2.9's `.min4.phy` for the fixture, `--outgroup s3`.
const REF_PHYLIP: &str = "\
8 17
s3   RRACK-AAGGAAAAKAK
s0   ARACAAAARAaAACKAK
s1   AARCRRAARAAARCGMK
s2   AAGCTGAAAGAAGMTCK
s4   RRRYWaAAAARARCGMK
s5   GGGTGGAARGGAGMTCK
s6   GGGTT-AAGAGAAAKAK
s7   NNNNNNNNNGNNNNNNN
";

/// vcf2phylip 2.9's `.bin.nexus` (NCHAR 14: the biallelic single-character
/// ALT stream), `--outgroup s3`.
const REF_BIN_NEXUS: &str = "\
#NEXUS

BEGIN DATA;
\tDIMENSIONS NTAX=8 NCHAR=14;
\tFORMAT DATATYPE=SNP MISSING=? GAP=- ;
MATRIX
s3   110002?0002101
s0   010001??000101
s1   001001?0010211
s2   002000?0021021
s4   111100?1010211
s5   222201?2021021
s6   222202?2002101
s7   ??????????????
;
END;
";

/// vcf2phylip 2.9's `.used_sites.tsv` (nucleotide-accepted sites only).
const REF_USED_SITES: &str = "\
#CHROM\tPOS\tNUM_SAMPLES
chr1\t1\t7
chr1\t2\t7
chr1\t3\t7
chr1\t4\t7
chr1\t5\t7
chr1\t8\t7
chr1\t9\t7
chr1\t10\t7
chr1\t11\t7
chr1\t12\t8
chr1\t14\t7
chr1\t15\t7
chr2\t1\t7
chr2\t2\t7
chr2\t3\t7
chr2\t4\t7
chr2\t5\t7
";

fn budget() -> ThreadBudget {
    ThreadBudget {
        threads: 2,
        mem: MemBudget::from_bytes(256 << 20),
    }
}

fn fixture_dir(tag: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("reed-convert-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("invariant: temp dir");
    dir
}

fn write_fixture(dir: &Path, name: &str, text: &str) -> std::path::PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, text).expect("invariant: fixture write");
    path
}

fn read(path: &Path) -> String {
    std::fs::read_to_string(path).expect("invariant: output exists")
}

/// The full phylogenetic stream on the fixture reproduces vcf2phylip 2.9
/// byte for byte: PHYLIP, FASTA, NEXUS, binary NEXUS and used_sites
/// (doc_v13 §9.1/§9.2).
#[test]
fn phylo_outputs_match_vcf2phylip_reference() {
    let dir = fixture_dir("phylo");
    let vcf = write_fixture(&dir, "in.vcf", VCF);
    let request = {
        let mut __f06_76: ConvertRequest = ConvertRequest::default();
        __f06_76.targets = vec![
            ConvertTarget::Phylo {
                formats: PhyloFormats {
                    phylip: true,
                    fasta: true,
                    nexus: true,
                },
                options: {
                    let mut __f06_77: PhyloOptions = PhyloOptions::default();
                    __f06_77.outgroup = Some("s3".into());
                    __f06_77.resolve_iupac = false;
                    __f06_77.write_used_sites = true;
                    __f06_77
                },
            },
            ConvertTarget::NexusBin,
        ];
        __f06_76.prefix = dir.join("out");
        __f06_76
    };
    let report =
        run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    assert_eq!(read(&dir.join("out.phy")), REF_PHYLIP);
    assert_eq!(read(&dir.join("out.bin.nexus")), REF_BIN_NEXUS);
    assert_eq!(read(&dir.join("out.used_sites.tsv")), REF_USED_SITES);

    // FASTA is the same model: header + unpadded sequence per sample.
    let fasta = read(&dir.join("out.fasta"));
    assert!(fasta.starts_with(">s3\nRRACK-AAGGAAAAKAK\n"), "{fasta}");
    // NEXUS is the padded model with the DNA header/tail.
    let nexus = read(&dir.join("out.nexus"));
    assert!(
        nexus.starts_with(
            "#NEXUS\n\nBEGIN DATA;\n\tDIMENSIONS NTAX=8 NCHAR=17;\n\tFORMAT DATATYPE=DNA MISSING=N GAP=- ;\nMATRIX\n"
        ),
        "{nexus}"
    );
    assert!(nexus.ends_with(";\nEND;\n"), "{nexus}");

    // The counters mirror vcf2phylip's stdout: 20 lines processed, 0
    // shallow, 2 MNPs, 17 accepted, 14 biallelic, 1 malformed (B13-2).
    let counters = report.counters.expect("row-target counters");
    assert_eq!(counters.total_records, 20);
    assert_eq!(counters.excess_missing, 0);
    assert_eq!(counters.mnps, 2);
    assert_eq!(counters.accepted, 17);
    assert_eq!(counters.biallelic_for_bin, 14);
    assert_eq!(counters.malformed, 1);
    let _ = std::fs::remove_dir_all(&dir);
}

/// B13-9: a record whose REF/ALT falls outside the AMBIG table, or whose GT
/// names an index beyond the declared alleles, is skipped and counted — the
/// reference script crashes on the first and skips the second; reed unifies
/// both onto the malformed path (B13-2's counter).
#[test]
fn ambig_miss_and_index_overflow_are_skipped_and_counted() {
    const VCF_BAD: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
chr1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1
chr1\t2\t.\tR\tG\t.\tPASS\t.\tGT\t0/0\t0/1
chr1\t3\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t3/3
chr1\t4\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\t0/1
";
    let dir = fixture_dir("b139");
    let vcf = write_fixture(&dir, "in.vcf", VCF_BAD);
    let request = {
        let mut __f06_78: ConvertRequest = ConvertRequest::default();
        __f06_78.targets = vec![ConvertTarget::Phylo {
            formats: PhyloFormats {
                phylip: true,
                ..PhyloFormats::default()
            },
            options: PhyloOptions::default(),
        }];
        __f06_78.prefix = dir.join("out");
        __f06_78
    };
    let report =
        run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let phy = read(&dir.join("out.phy"));
    assert!(
        phy.starts_with("2 2\n"),
        "the two good sites survive: {phy}"
    );
    // The survivors are chr1:1 and chr1:4.
    assert!(phy.contains("s0   AG\n"), "{phy}");
    assert!(phy.contains("s1   RR\n"), "{phy}");
    let counters = report.counters.expect("counters");
    assert_eq!(counters.total_records, 4);
    assert_eq!(counters.malformed, 2, "REF=R and the index-3 GT");
    assert_eq!(counters.accepted, 2);
    let _ = std::fs::remove_dir_all(&dir);
}

/// B13-9: the same skip path on the hapmap→VCF side — a cell naming an
/// undeclared allele drops the whole row and counts it, rather than aborting
/// the run.
#[test]
fn hapmap_vcf_skips_rows_with_undeclared_alleles() {
    const HMP: &str = "\
rs#	alleles	chrom	pos	strand	assembly#	center	protLSID	assayLSID	panelLSID	QCcode	s0	s1
chr1:1	A/G	chr1	1	+	NA	NA	NA	NA	NA	NA	A	R
chr1:2	A/G	chr1	2	+	NA	NA	NA	NA	NA	NA	A	C
chr1:3	A/G	chr1	3	+	NA	NA	NA	NA	NA	NA	G	T
";
    let dir = fixture_dir("hmp_bad");
    let hmp = write_fixture(&dir, "in.hmp.txt", HMP);
    let out = dir.join("out.vcf");
    let request = {
        let mut __f06_79: ConvertRequest = ConvertRequest::default();
        __f06_79.targets = vec![ConvertTarget::Vcf {
            compressed: false,
            level: 6,
            output: Some(out.clone()),
            command_line: String::new(),
            no_version: false,
        }];
        __f06_79
    };
    let report =
        run_convert(Some(&hmp), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let text = read(&out);
    // Only the good row is written; the `C` and `T` cells are not declared.
    assert_eq!(report.n_records, 1, "{text}");
    let counters = report.counters.expect("counters");
    assert_eq!(counters.malformed, 2);
    assert_eq!(
        text.lines()
            .filter(|l| !l.starts_with('#'))
            .collect::<Vec<_>>(),
        vec!["chr1\t1\tchr1:1\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1"]
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// The `--min-samples-locus` gate (default 4) and its clamp to the sample
/// count behave like vcf2phylip: `-m 8` leaves 1 site (the all-called
/// haploid row), and `-m 100` clamps to 8 (same as `-m 8`).
#[test]
fn min_samples_locus_gates_and_clamps() {
    let dir = fixture_dir("gate");
    let vcf = write_fixture(&dir, "in.vcf", VCF);
    let run = |gate: u32, prefix: &str| {
        let request = {
            let mut __f06_80: ConvertRequest = ConvertRequest::default();
            __f06_80.targets = vec![ConvertTarget::Phylo {
                formats: PhyloFormats {
                    phylip: true,
                    ..PhyloFormats::default()
                },
                options: PhyloOptions::default(),
            }];
            __f06_80.prefix = dir.join(prefix);
            __f06_80.min_samples_locus = Some(gate);
            __f06_80
        };
        run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
        read(&dir.join(format!("{prefix}.phy")))
    };
    let g8 = run(8, "g8");
    assert!(g8.starts_with("8 1\n"), "{g8}");
    assert_eq!(run(100, "g100"), g8, "the gate clamps to the sample count");
    // A phylo target without an explicit gate defaults to 4.
    let dflt = run(4, "g4");
    assert!(dflt.starts_with("8 17\n"), "{dflt}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `--012` reproduces the vcftools layout byte for byte on full diploid
/// calls; half calls and haploids are reed's `-1` (B13-8), not vcftools'
/// `1`.
#[test]
fn count_matrix_matches_vcftools_and_flags_half_calls() {
    let dir = fixture_dir("012");
    let mut text = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3\n",
    );
    // Clean diploid rows: vcftools' exact values.
    text.push_str("chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\t./.\n");
    text.push_str("chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\t1/0\t0/1\t0/0\n");
    // Multiallelic (skipped: >2 alleles) and ALT='.' (kept: all zeros).
    text.push_str("chr1\t3\t.\tA\tG,T\t50\tPASS\t.\tGT\t0/0\t0/1\t2/2\t./.\n");
    text.push_str("chr1\t4\t.\tA\t.\t50\tPASS\t.\tGT\t0/0\t0/0\t0/0\t0/0\n");
    // Triallelic with no allele-2 usage: the gate counts alleles, not
    // observed indices, so this is skipped too (doc_v15 D15-5 — it used to
    // slip through and be coded against REF/first-ALT only).
    text.push_str("chr1\t6\t.\tA\tG,T\t50\tPASS\t.\tGT\t0/0\t0/1\t0/0\t0/0\n");
    // The B13-8 rows: haploid and half call.
    text.push_str("chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0\t1\t0/.\t./1\n");
    let vcf = write_fixture(&dir, "in.vcf", &text);
    let request = {
        let mut __f06_81: ConvertRequest = ConvertRequest::default();
        __f06_81.targets = vec![ConvertTarget::CountMatrix];
        __f06_81.prefix = dir.join("out");
        __f06_81
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let matrix = read(&dir.join("out.012"));
    // Rows: <original index>\t values. Sites: pos1, pos2, pos4, pos5.
    assert_eq!(
        matrix,
        "0\t0\t2\t0\t-1\n1\t1\t1\t0\t-1\n2\t2\t1\t0\t-1\n3\t-1\t0\t0\t-1\n"
    );
    assert_eq!(
        read(&dir.join("out.012.pos")),
        "chr1\t1\nchr1\t2\nchr1\t4\nchr1\t5\n"
    );
    assert_eq!(read(&dir.join("out.012.indv")), "s0\ns1\ns2\ns3\n");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 V25-01 (F1): convert counts a GT allele beyond the ALT count as
/// malformed on every target (the B13-9 skip path). The `--012` target
/// used to code a *haploid* out-of-domain call (`GT 9`) as `-1` silently —
/// only the diploid shape reached the malformed counter.
#[test]
fn v25_01_count_matrix_counts_out_of_domain_gt_as_malformed() {
    let dir = fixture_dir("v25-012");
    let text = "\
##fileformat=VCFv4.2\n\
##contig=<ID=chr1,length=100>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3\n\
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\t./.\n\
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t9\t0/1\t0/0\t0/0\n\
chr1\t3\t.\tA\tG\t50\tPASS\t.\tGT\t0/9\t0/1\t0/0\t0/0\n";
    let vcf = write_fixture(&dir, "in.vcf", text);
    let request = {
        let mut __f06_82: ConvertRequest = ConvertRequest::default();
        __f06_82.targets = vec![ConvertTarget::CountMatrix];
        __f06_82.prefix = dir.join("out");
        __f06_82
    };
    let report =
        run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let counters = report.counters.expect("counters");
    assert_eq!(counters.total_records, 3);
    assert_eq!(counters.malformed, 2, "the haploid 9 and the diploid 0/9");
    // Only chr1:1 survives (`accepted` is the phylo-stream counter; the
    // count-matrix target's evidence is the written positions).
    assert_eq!(read(&dir.join("out.012.pos")), "chr1\t1\n");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 review: the strict statistics scanner caps an allele token at five
/// digits, but convert's row targets (and bcftools) accept a zero-padded
/// allele (`0000000` = 0). The scanner cap must exclude the record from the
/// composed `--sfs` target only, never from `--012`/`--phylip` — the first
/// version of the `--sfs` policy alignment marked it `bad` for every target.
#[test]
fn zero_padded_allele_stays_in_the_row_targets_but_not_the_sfs() {
    let dir = fixture_dir("v25-zeropad");
    let text = "\
##fileformat=VCFv4.2\n\
##contig=<ID=chr1,length=1000>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\n\
chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0000000/0\t0/0\n\
chr1\t200\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\n";
    let vcf = write_fixture(&dir, "in.vcf", text);
    let request = {
        let mut __f06_83: ConvertRequest = ConvertRequest::default();
        __f06_83.targets = vec![
            ConvertTarget::CountMatrix,
            ConvertTarget::Sfs {
                request: {
                    let mut __f06_84: SfsRequest = SfsRequest::default();
                    __f06_84.projections = vec![4];
                    __f06_84.folded = false;
                    __f06_84
                },
                int_dtype: false,
            },
        ];
        __f06_83.prefix = dir.join("out");
        __f06_83
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    assert_eq!(
        read(&dir.join("out.012.pos")),
        "chr1\t100\nchr1\t200\n",
        "the zero-padded allele is a valid row-target record"
    );
    let spectrum = read(&dir.join("out_sfs/dadi/all-4.sfs"));
    let counts: Vec<u64> = spectrum
        .lines()
        .nth(1)
        .expect("the spectrum's count line")
        .split_whitespace()
        .map(|c| c.parse().expect("a count"))
        .collect();
    assert_eq!(
        counts.iter().sum::<u64>(),
        1,
        "only chr1:200 reaches the strict SFS scanner: {spectrum}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 V25-01 (F1): the composed `--sfs` target follows convert's B13-9
/// policy for a GT outside the ALT domain — count it malformed, skip it, exit
/// 0. It used to reach the strict statistics scanner, so `convert --phylip`
/// succeeded on a file that `convert --phylip --sfs` failed on.
#[test]
fn v25_01_convert_sfs_skips_the_same_out_of_domain_record_as_the_row_targets() {
    let dir = fixture_dir("v25-sfs-domain");
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
";
    let with_bad = format!(
        "{header}chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\n\
         chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/9\t0/1\n\
         chr1\t3\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\t0/1\n"
    );
    let clean = format!(
        "{header}chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\n\
         chr1\t3\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\t0/1\n"
    );
    let with = write_fixture(&dir, "with.vcf", &with_bad);
    let without = write_fixture(&dir, "without.vcf", &clean);
    let run = |input: &Path, tag: &str, malformed: u64| -> String {
        let request = {
            let mut __f06_85: ConvertRequest = ConvertRequest::default();
            __f06_85.targets = vec![
                ConvertTarget::Phylo {
                    formats: PhyloFormats {
                        phylip: true,
                        ..PhyloFormats::default()
                    },
                    options: PhyloOptions::default(),
                },
                ConvertTarget::Sfs {
                    request: {
                        let mut __f06_86: SfsRequest = SfsRequest::default();
                        __f06_86.projections = vec![4];
                        __f06_86.folded = false;
                        __f06_86
                    },
                    int_dtype: false,
                },
            ];
            __f06_85.prefix = dir.join(tag);
            __f06_85
        };
        let report = run_convert(Some(input), &request, &reed::RunContext::idle(&budget()))
            .expect("convert --phylip --sfs must keep B13-9's exit-0 policy");
        assert_eq!(report.counters.expect("counters").malformed, malformed);
        read(&dir.join(format!("{tag}_sfs/dadi/all-4.sfs")))
    };
    assert_eq!(
        run(&with, "with", 1),
        run(&without, "without", 0),
        "the out-of-domain record must not change the spectrum"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 V29-02 / D29-03: `-s` is a physical pre-subset for `--sfs`. The
/// excluded sample's out-of-domain, polyploid and over-long GT tokens must
/// neither enter the spectrum nor veto the record for the retained sample.
#[test]
fn v29_02_sfs_sample_subset_ignores_the_excluded_genotypes() {
    let dir = fixture_dir("v29-sfs-subset");
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
";
    // s1 carries one malformed shape per record; s0 stays projectable.
    let full = format!(
        "{header}chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/9\n\
         chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/0/1\n\
         chr1\t3\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\t0000000/0\n"
    );
    let subset_header = header.replace("FORMAT\ts0\ts1\n", "FORMAT\ts0\n");
    let subsetted = format!(
        "{subset_header}chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n\
         chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\n\
         chr1\t3\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n"
    );
    let full = write_fixture(&dir, "full.vcf", &full);
    let subsetted = write_fixture(&dir, "subsetted.vcf", &subsetted);
    let run = |input: &Path, tag: &str, keep: Option<Vec<bool>>| -> String {
        let request = {
            let mut __f06_87: ConvertRequest = ConvertRequest::default();
            __f06_87.targets = vec![ConvertTarget::Sfs {
                request: {
                    let mut __f06_88: SfsRequest = SfsRequest::default();
                    __f06_88.projections = vec![2];
                    __f06_88.folded = false;
                    __f06_88
                },
                int_dtype: false,
            }];
            __f06_87.prefix = dir.join(tag);
            __f06_87.keep_samples = keep;
            __f06_87
        };
        run_convert(Some(input), &request, &reed::RunContext::idle(&budget()))
            .expect("convert --sfs");
        read(&dir.join(format!("{tag}_sfs/dadi/all-2.sfs")))
    };
    let want = run(&subsetted, "subsetted", None);
    let got = run(&full, "subset", Some(vec![true, false]));
    assert_eq!(
        got, want,
        "an excluded sample's malformed GT must not change the SFS"
    );
    let counts: Vec<&str> = got
        .lines()
        .nth(1)
        .expect("the spectrum's count line")
        .split_whitespace()
        .collect();
    assert_eq!(counts, ["1", "1", "1"], "one site per derived-copy count");
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 V29-05 / D29-05: a requested `--sfs` always writes its outputs. A
/// header-only input produces no chunk at all, so the old drain never saw an
/// `SfsPartial` and wrote nothing; the requested target must yield the same
/// zero spectrum for plain, BGZF and BCF inputs.
#[test]
fn v29_05_header_only_sfs_writes_the_zero_spectrum() {
    let dir = fixture_dir("v29-sfs-header-only");
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
";
    let plain = write_fixture(&dir, "plain.vcf", header);
    let bgzf = dir.join("empty.vcf.gz");
    write_bgzf(&bgzf, header.as_bytes());
    let bcf = dir.join("empty.bcf");
    write_header_only_bcf(&bcf, header);
    for (tag, input) in [("plain", &plain), ("bgzf", &bgzf), ("bcf", &bcf)] {
        let request = {
            let mut __f06_89: ConvertRequest = ConvertRequest::default();
            __f06_89.targets = vec![ConvertTarget::Sfs {
                request: {
                    let mut __f06_90: SfsRequest = SfsRequest::default();
                    __f06_90.projections = vec![4];
                    __f06_90.folded = false;
                    __f06_90
                },
                int_dtype: false,
            }];
            __f06_89.prefix = dir.join(tag);
            __f06_89
        };
        let report = run_convert(Some(input), &request, &reed::RunContext::idle(&budget()))
            .expect("a requested SFS target must write its outputs");
        assert_eq!(report.n_records, 0, "{tag}: no record was read");
        assert_eq!(report.files.len(), 2, "{tag}: dadi + fastsimcoal2");
        let spectrum = read(&dir.join(format!("{tag}_sfs/dadi/all-4.sfs")));
        let counts: Vec<&str> = spectrum
            .lines()
            .nth(1)
            .expect("the spectrum's count line")
            .split_whitespace()
            .collect();
        assert_eq!(counts.len(), 5, "{tag}: one bin per projection state");
        assert!(
            counts.iter().all(|c| *c == "0"),
            "{tag}: every bin must be zero, got {spectrum}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 V29-06: `merge_sfs` must carry `n_records` across chunks. The old
/// merge kept only the first SFS partial's count, so a multi-chunk run
/// under-reported records (the spectrum itself merged correctly).
#[test]
fn v29_06_multi_chunk_sfs_counts_every_record() {
    let dir = fixture_dir("v29-sfs-chunks");
    let input = dir.join("multi.vcf.gz");
    std::fs::write(&input, seam_blank_vcf(None)).expect("invariant: fixture write");
    let text = inflate_bgzf(&input);
    let expected = text
        .split(|&b| b == b'\n')
        .filter(|line| line.starts_with(b"chr1\t"))
        .count() as u64;
    assert!(expected > 0, "the fixture must carry records");
    let request = {
        let mut __f06_91: ConvertRequest = ConvertRequest::default();
        __f06_91.targets = vec![ConvertTarget::Sfs {
            request: {
                let mut __f06_92: SfsRequest = SfsRequest::default();
                __f06_92.projections = vec![4];
                __f06_92.folded = false;
                __f06_92
            },
            int_dtype: false,
        }];
        __f06_91.prefix = dir.join("multi");
        __f06_91
    };
    let report = run_convert(Some(&input), &request, &reed::RunContext::idle(&budget()))
        .expect("convert --sfs");
    assert_eq!(
        report.n_records, expected,
        "every SFS-scanned record must be counted once"
    );
    let spectrum = read(&dir.join("multi_sfs/dadi/all-4.sfs"));
    let counts: Vec<&str> = spectrum
        .lines()
        .nth(1)
        .expect("the spectrum's count line")
        .split_whitespace()
        .collect();
    assert_eq!(
        counts[1],
        expected.to_string(),
        "all sites carry one derived copy (0/1 0/0)"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 review: an input where the SFS projector never sees a site (every
/// record skipped by the row targets: out-of-domain GT, ALT `.`, polyploid,
/// or all-multiallelic) used to abort with the "spectra partial" invariant.
/// The empty spectrum is a legitimate result — `stats` writes one for a
/// 0-site request — so `--sfs` must exit 0 and write the all-zero spectrum.
#[test]
fn convert_sfs_writes_an_empty_spectrum_when_no_site_is_projectable() {
    let dir = fixture_dir("v25-sfs-empty");
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
";
    let cases = [
        ("ood", "chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/9\t0/9\n"),
        ("altdot", "chr1\t1\t.\tA\t.\t50\tPASS\t.\tGT\t0/1\t0/1\n"),
        ("poly", "chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/0/1\t0/1/1\n"),
        ("multi", "chr1\t1\t.\tA\tG,T\t50\tPASS\t.\tGT\t1/2\t1/2\n"),
    ];
    for (tag, body) in cases {
        let vcf = write_fixture(&dir, &format!("{tag}.vcf"), &format!("{header}{body}"));
        let request = {
            let mut __f06_93: ConvertRequest = ConvertRequest::default();
            __f06_93.targets = vec![ConvertTarget::Sfs {
                request: {
                    let mut __f06_94: SfsRequest = SfsRequest::default();
                    __f06_94.projections = vec![4];
                    __f06_94.folded = false;
                    __f06_94
                },
                int_dtype: false,
            }];
            __f06_93.prefix = dir.join(tag);
            __f06_93
        };
        run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget()))
            .expect("an empty spectrum must not abort the run");
        let spectrum = read(&dir.join(format!("{tag}_sfs/dadi/all-4.sfs")));
        let counts: Vec<&str> = spectrum
            .lines()
            .nth(1)
            .expect("the spectrum's count line")
            .split_whitespace()
            .collect();
        assert_eq!(counts.len(), 5, "{tag}: one bin per projection state");
        assert!(
            counts.iter().all(|c| *c == "0"),
            "{tag}: every bin must be zero, got {spectrum}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v25 V25-02: `FORMAT=DP:GT` (GT not first) parses like `GT:DP` on the
/// count-matrix target — the old `memchr(b':')` handed the DP value to the
/// genotype parser, so every sample was malformed (or, once V25-01 rejects
/// the phantom allele, the whole site vanished).
#[test]
fn v25_02_gt_position_follows_the_format_order() {
    let dir = fixture_dir("v25-gtpos");
    let run = |name: &str, format: &str, cells: &[&str]| -> String {
        let text = format!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
             ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3\n\
             chr1\t1\t.\tA\tG\t50\tPASS\t.\t{format}\t{}\n",
            cells.join("\t")
        );
        let vcf = write_fixture(&dir, &format!("{name}.vcf"), &text);
        let request = {
            let mut __f06_95: ConvertRequest = ConvertRequest::default();
            __f06_95.targets = vec![ConvertTarget::CountMatrix];
            __f06_95.prefix = dir.join(name);
            __f06_95
        };
        run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
        read(&dir.join(format!("{name}.012")))
    };
    let gt_first = run("gt-first", "GT:DP", &["0/0:9", "0/1:8", "1/1:7", "./.:."]);
    let dp_first = run("dp-first", "DP:GT", &["9:0/0", "8:0/1", "7:1/1", ".:./."]);
    assert_eq!(gt_first, dp_first, "DP:GT must encode like GT:DP");
    assert_eq!(
        read(&dir.join("dp-first.012.pos")),
        "chr1\t1\n",
        "the record must not be dropped"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v29 V29-01: binary NEXUS must resolve the GT subfield, not the whole
/// sample column. `DP:GT` used to slice `"30:"` / `"40:"` and emit `??`.
#[test]
fn v29_01_binary_nexus_uses_the_gt_subfield_span() {
    let dir = fixture_dir("v29-gtpos-binary");
    let text = "\
##fileformat=VCFv4.3
##contig=<ID=chr1,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2
chr1\t1\t.\tA\tG\t50\tPASS\t.\tDP:GT\t30:0/0\t40:1/1\t50:.
";
    let vcf = write_fixture(&dir, "in.vcf", text);
    let request = {
        let mut __f06_96: ConvertRequest = ConvertRequest::default();
        __f06_96.targets = vec![ConvertTarget::NexusBin];
        __f06_96.prefix = dir.join("out");
        __f06_96.min_samples_locus = Some(1);
        __f06_96
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let nexus = read(&dir.join("out.bin.nexus"));
    assert!(nexus.contains("s0   0"), "{nexus}");
    assert!(nexus.contains("s1   2"), "{nexus}");
    assert!(nexus.contains("s2   ?"), "{nexus}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The hapmap layout: 11 fixed columns, declared REF/ALT alleles, IUPAC
/// cells restricted to TASSEL's diploid alphabet.
#[test]
fn hapmap_layout_and_alphabet() {
    let dir = fixture_dir("hmp");
    let vcf = write_fixture(&dir, "in.vcf", VCF);
    let request = {
        let mut __f06_97: ConvertRequest = ConvertRequest::default();
        __f06_97.targets = vec![ConvertTarget::Hapmap];
        __f06_97.prefix = dir.join("out");
        __f06_97
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let hmp = read(&dir.join("out.hmp.txt"));
    let mut lines = hmp.lines();
    assert_eq!(
        lines.next().expect("header"),
        "rs#\talleles\tchrom\tpos\tstrand\tassembly#\tcenter\tprotLSID\tassayLSID\tpanelLSID\tQCcode\ts0\ts1\ts2\ts3\ts4\ts5\ts6\ts7"
    );
    // chr1:1 (A/G): s3 = R, missing sample = N.
    assert_eq!(
        lines.next().expect("row"),
        "chr1:1\tA/G\tchr1\t1\t+\tNA\tNA\tNA\tNA\tNA\tNA\tA\tA\tA\tR\tR\tG\tG\tN"
    );
    // chr1:8 (A/G,*): the gap allele in the declared set, no lowercase
    // cells (TASSEL reads neither).
    let row8 = hmp
        .lines()
        .find(|l| l.starts_with("chr1:8\t"))
        .expect("row8");
    assert!(row8.starts_with("chr1:8\tA/G/-\t"), "{row8}");
    for cell in row8.split('\t').skip(11) {
        assert!(
            cell.len() == 1 && b"ACGTNRYSWKM-N".contains(&cell.as_bytes()[0]),
            "cell {cell:?} outside the TASSEL alphabet"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A fully round-trippable stream: biallelic diploid SNPs, unphased, no
/// missing genotypes, and `ID` set to `CHROM:POS` — exactly the domain the
/// hapmap cell alphabet (one-letter IUPAC) preserves losslessly.
const VCF_DIPLOID: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3
chr1\t10\tchr1:10\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\t1/1\t0/1
chr1\t20\tchr1:20\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/0\t1/1\t1/1
chr1\t30\tchr1:30\tA\tC\t.\tPASS\t.\tGT\t1/1\t1/1\t0/0\t0/1
chr1\t40\tchr1:40\tG\tT\t.\tPASS\t.\tGT\t0/1\t1/1\t0/1\t0/0
";

/// doc_v29 V29-04: a two-letter HapMap half call keeps its missing allele
/// slot (`AN -> 0/.`, `NG -> 1/.`), instead of collapsing to a homozygote.
#[test]
fn v29_04_hapmap_two_letter_half_calls_keep_a_missing_slot() {
    let dir = fixture_dir("v29-hmp-half");
    let hmp = write_fixture(
        &dir,
        "in.hmp.txt",
        "rs#\talleles\tchrom\tpos\tstrand\tassembly#\tcenter\tprotLSID\tassayLSID\tpanelLSID\tQCcode\ts0\ts1\ts2\n\
         r1\tA/G\tchr1\t1\t+\tNA\tNA\tNA\tNA\tNA\tNA\tAN\tNG\tNN\n",
    );
    let request = {
        let mut __f06_98: ConvertRequest = ConvertRequest::default();
        __f06_98.targets = vec![ConvertTarget::Vcf {
            compressed: false,
            level: 6,
            output: Some(dir.join("out.vcf")),
            command_line: String::new(),
            no_version: true,
        }];
        __f06_98
    };
    let report = run_convert(Some(&hmp), &request, &reed::RunContext::idle(&budget()))
        .expect("hapmap -> vcf");
    assert_eq!(report.n_records, 1);
    assert_eq!(report.counters.expect("counters").malformed, 0);
    let text = read(&dir.join("out.vcf"));
    let row = text.lines().find(|l| !l.starts_with('#')).expect("record");
    let fields: Vec<&str> = row.split('\t').collect();
    assert_eq!(fields[8], "GT");
    assert_eq!(&fields[9..], &["0/.", "1/.", "./."], "{row}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 V29-09 / D29-07 A: a bad input line is one malformed *record*, not
/// one failure per enabled target; the count never exceeds `total_records`.
#[test]
fn v29_09_malformed_counts_once_per_record_across_targets() {
    let dir = fixture_dir("v29-malformed");
    let vcf = write_fixture(
        &dir,
        "in.vcf",
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/9\t0/9
",
    );
    let phylo = ConvertTarget::Phylo {
        formats: PhyloFormats {
            phylip: true,
            ..PhyloFormats::default()
        },
        options: PhyloOptions::default(),
    };
    for (tag, targets) in [
        ("one", vec![phylo.clone()]),
        (
            "three",
            vec![phylo, ConvertTarget::CountMatrix, ConvertTarget::Hapmap],
        ),
    ] {
        let report = run_convert(
            Some(&vcf),
            &{
                let mut __f06_99: ConvertRequest = ConvertRequest::default();
                __f06_99.targets = targets;
                __f06_99.prefix = dir.join(tag);
                __f06_99
            },
            &reed::RunContext::idle(&budget()),
        )
        .expect("convert");
        let counters = report.counters.expect("row targets");
        assert_eq!(counters.total_records, 1, "{tag}");
        assert_eq!(
            counters.malformed, 1,
            "{tag}: the enabled target count must not change the record count"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 V29-10 / D29-08 A: the library validates header-independent
/// invariants before opening the input, and `to_args` is target-only.
#[test]
fn v29_10_library_validation_and_target_only_to_args() {
    let empty = ConvertRequest::default()
        .validate()
        .expect_err("an empty target set is a usage error");
    assert_eq!(empty.kind(), reed::ErrorKind::Usage, "{empty}");

    let sfs = |projection| ConvertTarget::Sfs {
        request: {
            let mut __f06_100: SfsRequest = SfsRequest::default();
            __f06_100.projections = vec![projection];
            __f06_100.folded = false;
            __f06_100
        },
        int_dtype: false,
    };
    let repeated = {
        let mut __f06_101: ConvertRequest = ConvertRequest::default();
        __f06_101.targets = vec![sfs(4), sfs(4)];
        __f06_101
    }
    .validate()
    .expect_err("a repeated --sfs target must be refused");
    assert!(
        repeated.to_string().contains("repeated --sfs"),
        "{repeated}"
    );

    let too_small = {
        let mut __f06_102: ConvertRequest = ConvertRequest::default();
        __f06_102.targets = vec![sfs(1)];
        __f06_102
    }
    .validate()
    .expect_err("one chromosome cannot be projected");
    assert!(too_small.to_string().contains("at least 2"), "{too_small}");

    let vcf = |level, keep: Option<Vec<bool>>| {
        let mut __f06_103: ConvertRequest = ConvertRequest::default();
        __f06_103.targets = vec![ConvertTarget::Vcf {
            compressed: true,
            level,
            output: Some(std::path::PathBuf::from("out.vcf.gz")),
            command_line: String::new(),
            no_version: false,
        }];
        __f06_103.keep_samples = keep;
        __f06_103
    };
    let bad_level = vcf(10, None)
        .validate()
        .expect_err("the compression level is 1..=9");
    assert!(bad_level.to_string().contains("1..=9"), "{bad_level}");
    let kept = vcf(6, Some(vec![true]))
        .validate()
        .expect_err("--vcf cannot honor a sample subset");
    assert!(kept.to_string().contains("does not take"), "{kept}");

    let msa = {
        let mut __f06_104: ConvertRequest = ConvertRequest::default();
        __f06_104.targets = vec![ConvertTarget::Msa {
            reference: std::path::PathBuf::from("ref.fa"),
            regions: vec!["chr1:10-20".into()],
            flank: 0,
            collapse_suffix: Some(String::new()),
        }];
        __f06_104
    };
    let msa_err = msa.validate().expect_err("an empty --collapse-suffix");
    assert_eq!(msa_err.kind(), reed::ErrorKind::Usage, "{msa_err}");

    let args = {
        let mut __f06_105: ConvertRequest = ConvertRequest::default();
        __f06_105.targets = vec![ConvertTarget::Phylo {
            formats: PhyloFormats {
                phylip: true,
                ..PhyloFormats::default()
            },
            options: PhyloOptions::default(),
        }];
        __f06_105.keep_samples = Some(vec![true]);
        __f06_105
    }
    .to_args()
    .expect("target-only spelling");
    assert_eq!(args, ["--phylip"], "to_args does not encode sample subsets");
}

/// v29 D29-06: polyploid genotypes are outside the supported domain. When
/// they reach `--sfs` or `--012`, the occurrence is counted (and warned
/// once); `--sfs` skips the record while `--012` keeps vcftools' `-1`.
#[test]
fn d29_06_polyploid_records_are_counted_not_silent() {
    let dir = fixture_dir("v29-polyploid");
    let vcf = write_fixture(
        &dir,
        "in.vcf",
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/0/1\t0/1
",
    );
    let count = run_convert(
        Some(&vcf),
        &{
            let mut __f06_106: ConvertRequest = ConvertRequest::default();
            __f06_106.targets = vec![ConvertTarget::CountMatrix];
            __f06_106.prefix = dir.join("count");
            __f06_106
        },
        &reed::RunContext::idle(&budget()),
    )
    .expect("convert --012");
    assert_eq!(count.polyploid, 1, "the polyploid record is counted");
    assert_eq!(count.counters.expect("row targets").polyploid, 1);
    assert_eq!(read(&dir.join("count.012.pos")), "chr1\t1\nchr1\t2\n");
    assert_eq!(
        read(&dir.join("count.012")),
        "0\t1\t-1\n1\t0\t1\n",
        "the polyploid cell keeps the documented -1"
    );

    let sfs = run_convert(
        Some(&vcf),
        &{
            let mut __f06_107: ConvertRequest = ConvertRequest::default();
            __f06_107.targets = vec![ConvertTarget::Sfs {
                request: {
                    let mut __f06_108: SfsRequest = SfsRequest::default();
                    __f06_108.projections = vec![4];
                    __f06_108.folded = false;
                    __f06_108
                },
                int_dtype: false,
            }];
            __f06_107.prefix = dir.join("sfs");
            __f06_107
        },
        &reed::RunContext::idle(&budget()),
    )
    .expect("convert --sfs");
    assert_eq!(sfs.polyploid, 1, "SFS-only runs report the count too");
    let spectrum = read(&dir.join("sfs_sfs/dadi/all-4.sfs"));
    let counts: Vec<&str> = spectrum
        .lines()
        .nth(1)
        .expect("the spectrum's count line")
        .split_whitespace()
        .collect();
    assert_eq!(counts, ["0", "1", "0", "0", "0"], "only the normal site");
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 V29-03 / D29-04 A: the complete output set is checked before any
/// writer opens. `foo.012` as input with `--012 -o foo` used to overwrite
/// the input with the matrix.
#[test]
fn v29_03_output_aliasing_the_input_is_refused_before_writing() {
    let dir = fixture_dir("v29-alias");
    let vcf_text = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0
";
    // The VCF is named like the `--012` matrix the run would produce.
    let input = write_fixture(&dir, "input.012", vcf_text);
    let before = std::fs::read(&input).expect("invariant: input");
    let request = {
        let mut __f06_109: ConvertRequest = ConvertRequest::default();
        __f06_109.targets = vec![ConvertTarget::CountMatrix];
        __f06_109.prefix = dir.join("input");
        __f06_109
    };
    let err = run_convert(Some(&input), &request, &reed::RunContext::idle(&budget()))
        .expect_err("an output naming the input must be refused");
    assert_eq!(err.kind(), reed::ErrorKind::Usage, "{err}");
    assert!(err.to_string().contains("would overwrite"), "{err}");
    assert_eq!(
        std::fs::read(&input).expect("invariant: input"),
        before,
        "the refused run must not touch the input"
    );
    assert!(
        !dir.join("input.012.pos").exists(),
        "no sidecar may be written"
    );
    assert!(
        !dir.join("input.012.indv").exists(),
        "no sidecar may be written"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 V29-03 / V29-07: repeated MSA regions converge on one output path;
/// the plan refuses the duplicate before writing either file.
#[test]
fn v29_03_duplicate_msa_regions_are_refused_before_writing() {
    let dir = fixture_dir("v29-msa-dup");
    let vcf = write_fixture(
        &dir,
        "in.vcf",
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1
",
    );
    let reference = write_fixture(&dir, "ref.fa", ">chr1\nAACCGGTTAA\n");
    let region = "chr1:2-6".to_string();
    let request = {
        let mut __f06_110: ConvertRequest = ConvertRequest::default();
        __f06_110.targets = vec![ConvertTarget::Msa {
            reference,
            regions: vec![region.clone(), region],
            flank: 0,
            collapse_suffix: None,
        }];
        __f06_110.prefix = dir.join("out");
        __f06_110
    };
    let err = run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget()))
        .expect_err("two regions writing one FASTA must be refused");
    assert_eq!(err.kind(), reed::ErrorKind::Usage, "{err}");
    assert!(err.to_string().contains("two outputs would write"), "{err}");
    assert!(
        !dir.join("out_chr1_2-6.fasta").exists(),
        "the refused run must write nothing"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v30 §4.7: R04 moved the `--region` bound checks from
/// `ConvertRequest::validate` into `build_msa`, where they are parsed
/// against the reference FASTA's contigs. The old `v29_10` case asserted a
/// 0 bound at the request side; the check is still a usage error, but
/// nothing tested it after the move. A 0 bound would otherwise become a
/// silently empty or off-by-one FASTA.
#[test]
fn msa_region_bounds_are_usage_errors() {
    let dir = fixture_dir("v30-msa-bounds");
    let vcf = write_fixture(
        &dir,
        "in.vcf",
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1
",
    );
    let reference = write_fixture(&dir, "ref.fa", ">chr1\nAACCGGTTAA\n");
    let run = |region: &str| {
        let request = {
            let mut __f06_111: ConvertRequest = ConvertRequest::default();
            __f06_111.targets = vec![ConvertTarget::Msa {
                reference: reference.clone(),
                regions: vec![region.to_string()],
                flank: 0,
                collapse_suffix: None,
            }];
            __f06_111.prefix = dir.join(format!("out-{}", region.replace(':', "-")));
            __f06_111
        };
        run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget()))
            .expect_err("both bounds are usage errors")
    };

    let zero = run("chr1:0-10");
    assert_eq!(zero.kind(), reed::ErrorKind::Usage, "{zero}");
    assert!(zero.to_string().contains("1-based"), "{zero}");

    let inverted = run("chr1:10-2");
    assert_eq!(inverted.kind(), reed::ErrorKind::Usage, "{inverted}");
    assert!(
        inverted.to_string().contains("start above its end"),
        "{inverted}"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 V29-03: the hapmap→VCF route writes `-o` verbatim, so it must refuse
/// an output naming its input before the writer truncates it.
#[test]
fn v29_03_hapmap_to_vcf_refuses_output_eq_input() {
    let dir = fixture_dir("v29-vcf-alias");
    let hmp = write_fixture(
        &dir,
        "in.hmp.txt",
        "rs#\talleles\tchrom\tpos\tstrand\tassembly#\tcenter\tprotLSID\tassayLSID\tpanelLSID\tQCcode\ts0\n\
         r1\tA/G\tchr1\t1\t+\tNA\tNA\tNA\tNA\tNA\tNA\tAA\n",
    );
    let before = std::fs::read(&hmp).expect("invariant: hapmap");
    let request = {
        let mut __f06_112: ConvertRequest = ConvertRequest::default();
        __f06_112.targets = vec![ConvertTarget::Vcf {
            compressed: false,
            level: 6,
            output: Some(hmp.clone()),
            command_line: String::new(),
            no_version: true,
        }];
        __f06_112
    };
    let err = run_convert(Some(&hmp), &request, &reed::RunContext::idle(&budget()))
        .expect_err("the VCF output must not replace the hapmap input");
    assert_eq!(err.kind(), reed::ErrorKind::Usage, "{err}");
    assert!(err.to_string().contains("would overwrite"), "{err}");
    assert_eq!(
        std::fs::read(&hmp).expect("invariant: hapmap"),
        before,
        "the input must be untouched"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// The hapmap↔VCF pair is faithful on its domain and thread-independent:
/// VCF → hapmap → VCF reproduces every record (CHROM/POS/ID/REF/ALT/GT), the
/// header carries the provenance lines and no `##contig`, `--no-version`
/// drops the `##reed_*` lines, and the BGZF output round-trips to the plain
/// text (doc_v13 §3.12).
#[test]
fn hapmap_vcf_round_trip_is_faithful_and_deterministic() {
    let dir = fixture_dir("vcf_rt");
    let vcf = write_fixture(&dir, "in.vcf", VCF_DIPLOID);

    // VCF → hapmap.
    let to_hmp = {
        let mut __f06_113: ConvertRequest = ConvertRequest::default();
        __f06_113.targets = vec![ConvertTarget::Hapmap];
        __f06_113.prefix = dir.join("hmp");
        __f06_113
    };
    run_convert(Some(&vcf), &to_hmp, &reed::RunContext::idle(&budget())).expect("to hapmap");
    let hmp = dir.join("hmp.hmp.txt");

    // hapmap → VCF.
    let to_vcf = |level: u8, output: std::path::PathBuf, no_version: bool| {
        let mut __f06_114: ConvertRequest = ConvertRequest::default();
        __f06_114.targets = vec![ConvertTarget::Vcf {
            compressed: false,
            level,
            output: Some(output),
            command_line: String::new(),
            no_version,
        }];
        __f06_114
    };
    let back = dir.join("back.vcf");
    let report = run_convert(
        Some(&hmp),
        &to_vcf(6, back.clone(), false),
        &reed::RunContext::idle(&budget()),
    )
    .expect("to vcf");
    assert_eq!(report.n_records, 4);
    assert_eq!(report.counters.expect("counters").malformed, 0);

    let want: Vec<&str> = VCF_DIPLOID
        .lines()
        .filter(|l| !l.starts_with('#'))
        .collect();
    let text = read(&back);
    let got: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(got, want, "round-trip broke a record");

    let header = text.split("#CHROM").next().expect("header section");
    assert!(text.starts_with("##fileformat=VCFv4.3\n"), "{text}");
    assert!(
        header.contains("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"),
        "{header}"
    );
    assert!(header.contains("##reed_version="), "{header}");
    assert!(!header.contains("##contig"), "{header}");
    assert!(
        text.lines()
            .find(|l| l.starts_with("#CHROM"))
            .expect("column row")
            .ends_with("\tFORMAT\ts0\ts1\ts2\ts3"),
        "{text}"
    );

    // --no-version: the provenance lines go, the rest stays.
    let bare = dir.join("bare.vcf");
    run_convert(
        Some(&hmp),
        &to_vcf(6, bare.clone(), true),
        &reed::RunContext::idle(&budget()),
    )
    .expect("no-version");
    let bare_text = read(&bare);
    assert!(!bare_text.contains("##reed_"), "{bare_text}");
    assert_eq!(bare_text.lines().filter(|l| !l.starts_with('#')).count(), 4);

    // Threads do not change the bytes (determinism contract, §0.3).
    let wide = ThreadBudget {
        threads: 8,
        mem: MemBudget::from_bytes(256 << 20),
    };
    let wide_out = dir.join("wide.vcf");
    run_convert(
        Some(&hmp),
        &to_vcf(6, wide_out.clone(), false),
        &reed::RunContext::idle(&wide),
    )
    .expect("threads 8");
    assert_eq!(read(&wide_out), text, "thread count changed the output");

    // -Oz is BGZF (gzip magic), not plain text.
    let gz = dir.join("back.vcf.gz");
    let gz_req = {
        let mut __f06_115: ConvertRequest = ConvertRequest::default();
        __f06_115.targets = vec![ConvertTarget::Vcf {
            compressed: true,
            level: 6,
            output: Some(gz.clone()),
            command_line: String::new(),
            no_version: false,
        }];
        __f06_115
    };
    run_convert(Some(&hmp), &gz_req, &reed::RunContext::idle(&budget())).expect("bgzf");
    let bytes = std::fs::read(&gz).expect("gz exists");
    assert_eq!(&bytes[..2], &[0x1f, 0x8b], "not gzip-framed");

    let _ = std::fs::remove_dir_all(&dir);
}

/// The MSA reproduces vcf2msa's sequences on its supported domain (unphased
/// SNPs, no indels), with reed's inclusive 1-based regions.
#[test]
fn msa_matches_vcf2msa_on_its_domain() {
    let dir = fixture_dir("msa");
    let reference = ">chr1\nAACCGGTTAA\n";
    let vcf_text = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t1/1
chr1\t5\t.\tG\tT\t50\tPASS\t.\tGT\t0/0\t0/1\t0/0
chr1\t8\t.\tT\tC\t50\tPASS\t.\tGT\t1/1\t0/1\t0/0
";
    let vcf = write_fixture(&dir, "in.vcf", vcf_text);
    let r#ref = write_fixture(&dir, "ref.fa", reference);
    let request = {
        let mut __f06_116: ConvertRequest = ConvertRequest::default();
        __f06_116.targets = vec![ConvertTarget::Msa {
            reference: r#ref,
            regions: vec!["chr1:1-10".into()],
            flank: 0,
            collapse_suffix: None,
        }];
        __f06_116.prefix = dir.join("out");
        __f06_116
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let fasta = read(&dir.join("out_chr1_1-10.fasta"));
    assert_eq!(
        fasta,
        ">chr1:1-10_s0\nARCCGGTCAA\n>chr1:1-10_s1\nAACCKGTYAA\n>chr1:1-10_s2\nAGCCGGTTAA\n"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// `--resolve-iupac` is deterministic across thread counts (unlike
/// vcf2phylip's global RNG) and leaves no ambiguity codes behind.
#[test]
fn resolve_iupac_is_deterministic() {
    let dir = fixture_dir("resolve");
    let vcf = write_fixture(&dir, "in.vcf", VCF);
    let run = |threads: usize, prefix: &str| {
        let request = {
            let mut __f06_117: ConvertRequest = ConvertRequest::default();
            __f06_117.targets = vec![ConvertTarget::Phylo {
                formats: PhyloFormats {
                    phylip: true,
                    ..PhyloFormats::default()
                },
                options: {
                    let mut __f06_118: PhyloOptions = PhyloOptions::default();
                    __f06_118.outgroup = None;
                    __f06_118.resolve_iupac = true;
                    __f06_118.write_used_sites = false;
                    __f06_118
                },
            }];
            __f06_117.prefix = dir.join(prefix);
            __f06_117
        };
        let mut budget = budget();
        budget.threads = threads;
        run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget)).expect("convert");
        read(&dir.join(format!("{prefix}.phy")))
    };
    let one = run(1, "t1");
    let four = run(4, "t4");
    assert_eq!(one, four, "thread-count independence");
    // Resolved sequences carry no ambiguity letters (only ACGTN/-).
    for line in one.lines().skip(1) {
        let seq = line.split_whitespace().nth(1).expect("sequence");
        assert!(
            seq.bytes().all(|b| b"ACGTN-".contains(&b)),
            "resolved column has an ambiguity letter: {seq}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `reed convert --sfs` is byte-identical to `reed stats --sfs` for the
/// same prefix, request and input (v13 §4.1, D13-6).
#[test]
fn convert_sfs_equals_stats_sfs() {
    let dir = fixture_dir("sfs");
    let vcf = write_fixture(
        &dir,
        "in.vcf",
        &std::fs::read_to_string(
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../gold/fixtures/sfs.vcf"),
        )
        .expect("invariant: shared fixture"),
    );
    let pops = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../gold/fixtures/sfs.pops");
    let convert_request = {
        let mut __f06_119: ConvertRequest = ConvertRequest::default();
        __f06_119.targets = vec![ConvertTarget::Sfs {
            request: {
                let mut __f06_120: SfsRequest = SfsRequest::default();
                __f06_120.projections = vec![6];
                __f06_120.folded = false;
                __f06_120
            },
            int_dtype: false,
        }];
        __f06_119.prefix = dir.join("out");
        __f06_119.populations = Populations::File(pops.clone());
        __f06_119
    };
    run_convert(
        Some(&vcf),
        &convert_request,
        &reed::RunContext::idle(&budget()),
    )
    .expect("convert");
    let stats_request = {
        let mut __f06_121: PopgenRequest = PopgenRequest::default();
        __f06_121.kinds = Vec::new();
        __f06_121.populations = Populations::File(pops);
        __f06_121.force_samples = false;
        __f06_121.grid = reed::WindowGrid::Bp {
            size: 1000,
            step: 1000,
        };
        __f06_121.levels = {
            let mut __f06_122: reed::Levels = reed::Levels::default();
            __f06_122.window = false;
            __f06_122.contig = false;
            __f06_122.genome = true;
            __f06_122
        };
        __f06_121.window_output = None;
        __f06_121.compact_window_accumulators = false;
        __f06_121.skip_empty = true;
        __f06_121.contig_lengths = std::collections::HashMap::new();
        __f06_121.layout = None;
        __f06_121.regions = Vec::new();
        __f06_121.select = reed::spec::region::SiteSelector::default();
        __f06_121.keep_samples = None;
        __f06_121.site = None;
        __f06_121.sfs = Some({
            let mut __f06_123: SfsRequest = SfsRequest::default();
            __f06_123.projections = vec![6];
            __f06_123.folded = false;
            __f06_123
        });
        __f06_121.fstats = None;
        __f06_121.ld = None;
        __f06_121
    };
    let stats_dir = dir.join("stats");
    std::fs::create_dir_all(&stats_dir).expect("invariant: dir");
    // The stats driver writes nothing itself; the writers do. Render both
    // and compare the bytes.
    let stats_report = run_popgen(
        Some(&vcf),
        &stats_request,
        &reed::RunContext::idle(&budget()),
    )
    .expect("stats");
    let mut stats_files = reed::frontend::write_projected_sfs(
        &stats_dir.join("out"),
        &["pop1".to_string()],
        stats_report.sfs.as_ref().expect("sfs report"),
        false,
    )
    .expect("stats write");
    let convert_files = [
        dir.join("out_sfs/dadi/pop1-6.sfs"),
        dir.join("out_sfs/fastsimcoal2/pop1_DAFpop0.obs"),
    ];
    for file in &convert_files {
        assert!(file.exists(), "missing {}", file.display());
    }
    for file in &convert_files {
        let name = file.file_name().expect("name");
        let stats_file = stats_files
            .iter_mut()
            .find(|p| p.file_name() == Some(name))
            .expect("the counterpart file");
        assert_eq!(
            read(file),
            read(stats_file),
            "convert and stats SFS bytes differ for {}",
            file.display()
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A BGZF stream with one member per call, so a test can place a line on a
/// chunk boundary. `deflate_block` is deterministic, which is what makes the
/// boundary placement below predictable.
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

/// Wraps `data` as one BGZF member plus the EOF marker.
fn write_bgzf(path: &Path, data: &[u8]) {
    let mut deflater =
        reed_io::bgzf::deflate::Deflater::new(6).expect("invariant: level 6 is valid");
    let mut out = Vec::new();
    deflater
        .deflate_block(data, &mut out)
        .expect("invariant: one block");
    out.extend_from_slice(&reed_io::bgzf::block::EOF_BLOCK);
    std::fs::write(path, out).expect("invariant: BGZF fixture write");
}

/// The uncompressed bytes of a BGZF stream.
fn inflate_bgzf(path: &Path) -> Vec<u8> {
    let bytes = std::fs::read(path).expect("invariant: BGZF fixture read");
    let mut inflater = reed_io::bgzf::inflate::Inflater::new();
    let mut out = Vec::new();
    let mut rest = bytes.as_slice();
    while let Some(total) = reed_io::bgzf::block::parse_block_size(rest) {
        inflater
            .inflate_block(&rest[..total], &mut out)
            .expect("invariant: BGZF member");
        rest = &rest[total..];
    }
    out
}

/// A BGZF-compressed BCF carrying `header_text` and no records.
fn write_header_only_bcf(path: &Path, header_text: &str) {
    let header: noodles::vcf::Header = header_text.parse().expect("invariant: BCF header parses");
    let raw = reed_io::bcf::bcf_file_header(&header).expect("invariant: BCF file header");
    write_bgzf(path, &raw);
}

/// A two-sample `--sfs` fixture whose second chunk starts with `blank`
/// (doc_v25 V25-03).
///
/// Chunk boundaries follow the input bytes: a chunk is whole BGZF members up
/// to the 1 MiB compressed target. Filling chunk 0 until the next record
/// block would cross that target, then emitting `blank` as its own member,
/// makes the engine's seam line exactly `blank` (chunk 1's head fragment).
fn seam_blank_vcf(blank: Option<&[u8]>) -> Vec<u8> {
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
    if let Some(blank) = blank {
        push_block(&mut deflater, &mut out, blank);
    }
    for _ in 0..3 {
        let record = format!("chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n");
        push_block(&mut deflater, &mut out, record.as_bytes());
        pos += 1;
    }
    out.extend_from_slice(&reed_io::bgzf::block::EOF_BLOCK);
    out
}

/// Runs the two-sample SFS target and returns the spectra bytes.
fn sfs_spectra(dir: &Path, input: &Path, tag: &str) -> Vec<u8> {
    let request = {
        let mut __f06_124: ConvertRequest = ConvertRequest::default();
        __f06_124.targets = vec![ConvertTarget::Sfs {
            request: {
                let mut __f06_125: SfsRequest = SfsRequest::default();
                __f06_125.projections = vec![4];
                __f06_125.folded = false;
                __f06_125
            },
            int_dtype: false,
        }];
        __f06_124.prefix = dir.join(tag);
        __f06_124
    };
    run_convert(Some(input), &request, &reed::RunContext::idle(&budget())).expect("convert --sfs");
    read(&dir.join(format!("{tag}_sfs/dadi/all-4.sfs"))).into_bytes()
}

/// A blank line straddling a chunk seam reached the statistics job as the
/// seam record `"\n"`: `line_is_sane` called it sane (the blanket-true
/// branch), then `StatsJob::run_seam` rejected it as fewer than eight
/// columns, failing `convert --sfs` for one chunk layout only
/// (doc_v25 V25-03, F3).
#[test]
fn v25_03_convert_sfs_skips_a_blank_line_at_a_chunk_seam() {
    for (tag, blank) in [("lf", b"\n".as_slice()), ("crlf", b"\r\n")] {
        let dir = fixture_dir(&format!("seam-blank-{tag}"));
        let with = dir.join("with.vcf.gz");
        std::fs::write(&with, seam_blank_vcf(Some(blank))).expect("invariant: fixture");
        let without = dir.join("without.vcf.gz");
        std::fs::write(&without, seam_blank_vcf(None)).expect("invariant: fixture");
        let got = sfs_spectra(&dir, &with, "with");
        let want = sfs_spectra(&dir, &without, "without");
        assert_eq!(got, want, "{tag}: the blank line changed the spectrum");
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// A CRLF blank line (`"\r"` after the body split) is not a record: the SFS
/// body path skips it instead of handing it to the statistics job, which
/// used to fail the run (doc_v25 V25-03).
#[test]
fn v25_03_convert_sfs_skips_a_crlf_blank_line_in_the_body() {
    let dir = fixture_dir("crlf-blank");
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
";
    let clean_body = "\
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0
chr1\t3\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0
";
    // The same three records with a CRLF blank after the first one.
    let blanked_body = "\
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\r\n\r\n\
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0
chr1\t3\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0
";
    let clean = write_fixture(&dir, "clean.vcf", &format!("{header}{clean_body}"));
    let blanked = write_fixture(&dir, "blank.vcf", &format!("{header}{blanked_body}"));
    let want = sfs_spectra(&dir, &clean, "clean");
    let got = sfs_spectra(&dir, &blanked, "blank");
    assert_eq!(got, want, "the CRLF blank line changed the spectrum");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `--samples` equals pre-subsetting the file: the locus gate counts the
/// kept samples, and the alignment carries only them.
#[test]
fn sample_subset_equals_a_pre_subsetted_file() {
    let dir = fixture_dir("subset");
    // The malformed row has exactly two sample columns; in a 2-sample file it
    // would be a valid record, so the comparison drops it from both sides.
    let base: String = VCF
        .lines()
        .filter(|l| !l.starts_with("chr1\t16\t"))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    let vcf = write_fixture(&dir, "in.vcf", &base);
    // Drop s2..s7 from the header and every record.
    let reduced: String = base
        .lines()
        .map(|line| {
            if line.starts_with("##") || line.is_empty() {
                return line.to_string();
            }
            let cols: Vec<&str> = line.split('\t').collect();
            cols[..11].join("\t")
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    let reduced_vcf = write_fixture(&dir, "reduced.vcf", &reduced);

    let run = |path: &Path, prefix: &str, subset: Option<Vec<bool>>| {
        let request = {
            let mut __f06_126: ConvertRequest = ConvertRequest::default();
            __f06_126.targets = vec![ConvertTarget::Phylo {
                formats: PhyloFormats {
                    phylip: true,
                    ..PhyloFormats::default()
                },
                options: {
                    let mut __f06_127: PhyloOptions = PhyloOptions::default();
                    __f06_127.outgroup = None;
                    __f06_127.resolve_iupac = false;
                    __f06_127.write_used_sites = true;
                    __f06_127
                },
            }];
            __f06_126.prefix = dir.join(prefix);
            __f06_126.keep_samples = subset;
            __f06_126
        };
        let report =
            run_convert(Some(path), &request, &reed::RunContext::idle(&budget())).expect("convert");
        (read(&dir.join(format!("{prefix}.phy"))), report)
    };
    let (subset_phy, subset_report) = run(
        &vcf,
        "subset",
        Some(vec![true, true, false, false, false, false, false, false]),
    );
    let (reduced_phy, reduced_report) = run(&reduced_vcf, "reduced", None);
    assert_eq!(subset_phy, reduced_phy);
    assert_eq!(
        subset_report.counters, reduced_report.counters,
        "the counters are subset-relative too"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// `--flank` widens the MSA region, and `--collapse-suffix` renames the
/// MSA records (refusing to merge two samples onto one name).
#[test]
fn msa_flank_and_collapse_suffix() {
    let dir = fixture_dir("msa2");
    let reference = ">chr1\nAACCGGTTAA\n";
    let vcf_text = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0.x\ts1.x\ts2.x
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t1/1
chr1\t5\t.\tG\tT\t50\tPASS\t.\tGT\t0/0\t0/1\t0/0
chr1\t8\t.\tT\tC\t50\tPASS\t.\tGT\t1/1\t0/1\t0/0
";
    let vcf = write_fixture(&dir, "in.vcf", vcf_text);
    let r#ref = write_fixture(&dir, "ref.fa", reference);
    let request = {
        let mut __f06_128: ConvertRequest = ConvertRequest::default();
        __f06_128.targets = vec![ConvertTarget::Msa {
            reference: r#ref.clone(),
            regions: vec!["chr1:3-6".into()],
            flank: 2,
            collapse_suffix: Some(".".into()),
        }];
        __f06_128.prefix = dir.join("out");
        __f06_128
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    // Region 3-6 with flank 2 widens to the inclusive span 1-8, so the
    // record at 8 contributes too.
    let fasta = read(&dir.join("out_chr1_1-8.fasta"));
    assert_eq!(
        fasta,
        ">chr1:1-8_s0\nARCCGGTC\n>chr1:1-8_s1\nAACCKGTY\n>chr1:1-8_s2\nAGCCGGTT\n"
    );

    // A suffix collapsing two samples onto one name is a usage error.
    let dup_vcf = write_fixture(&dir, "dup.vcf", &vcf_text.replace("s1.x", "s0.y"));
    let failed = run_convert(
        Some(&dup_vcf),
        &{
            let mut __f06_129: ConvertRequest = ConvertRequest::default();
            __f06_129.targets = vec![ConvertTarget::Msa {
                reference: r#ref,
                regions: vec!["chr1".into()],
                flank: 0,
                collapse_suffix: Some(".".into()),
            }];
            __f06_129.prefix = dir.join("dup");
            __f06_129
        },
        &reed::RunContext::idle(&budget()),
    )
    .expect_err("collapsing onto a duplicate name must fail");
    assert_eq!(failed.kind(), reed::ErrorKind::Usage, "{failed}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v30 R04: `--region` is parsed against the reference FASTA's contig
/// names, so a contig literally named `chr1:100` is one contig rather than
/// contig `chr1` plus position 100 (the header-less heuristic's answer).
#[test]
fn v30_r04_msa_region_uses_reference_contig_names() {
    let dir = fixture_dir("v30-r04");
    let vcf = write_fixture(
        &dir,
        "in.vcf",
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1:100,length=10>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0
chr1:100\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1
",
    );
    let reference = write_fixture(&dir, "ref.fa", ">chr1:100\nAACCGGTTAA\n");
    let request = {
        let mut __f06_130: ConvertRequest = ConvertRequest::default();
        __f06_130.targets = vec![ConvertTarget::Msa {
            reference,
            regions: vec!["chr1:100".into()],
            flank: 0,
            collapse_suffix: None,
        }];
        __f06_130.prefix = dir.join("out");
        __f06_130
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let fasta = read(&dir.join("out_chr1:100_1-10.fasta"));
    assert_eq!(fasta, ">chr1:100:1-10_s0\nARCCGGTTAA\n");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Without `--region` the MSA covers every reference contig, named
/// `PREFIX_<contig>.fasta` with coordinates in the record headers.
#[test]
fn msa_covers_whole_contigs_by_default() {
    let dir = fixture_dir("msa3");
    let vcf = write_fixture(
        &dir,
        "in.vcf",
        &std::fs::read_to_string(
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../gold/fixtures/convert_msa.vcf"),
        )
        .expect("invariant: shared fixture"),
    );
    let r#ref = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../gold/fixtures/convert_msa.fa");
    let request = {
        let mut __f06_131: ConvertRequest = ConvertRequest::default();
        __f06_131.targets = vec![ConvertTarget::Msa {
            reference: r#ref,
            regions: Vec::new(),
            flank: 0,
            collapse_suffix: None,
        }];
        __f06_131.prefix = dir.join("out");
        __f06_131
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let fasta = read(&dir.join("out_chr1.fasta"));
    assert_eq!(
        fasta,
        ">chr1:1-10_s0\nARCCGGTCAA\n>chr1:1-10_s1\nAACCKGTYAA\n>chr1:1-10_s2\nAGCCGGTTAA\n"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 D29-01 B: a deletion's REF span consumes its reference columns, so
/// the following SNP keeps its reference coordinate (the old contract
/// emitted one column per remaining position).
#[test]
fn v29_01_msa_reference_coordinates_for_deletions() {
    let dir = fixture_dir("v29-msa-del");
    let reference = write_fixture(&dir, "ref.fa", ">chr1\nAAAAAAAAAA\n");
    let vcf = write_fixture(
        &dir,
        "in.vcf",
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
chr1\t2\t.\tAA\tA\t50\tPASS\t.\tGT\t1/1\t0/0
chr1\t6\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\t0/0
",
    );
    let request = {
        let mut __f06_132: ConvertRequest = ConvertRequest::default();
        __f06_132.targets = vec![ConvertTarget::Msa {
            reference,
            regions: Vec::new(),
            flank: 0,
            collapse_suffix: None,
        }];
        __f06_132.prefix = dir.join("out");
        __f06_132
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert --msa");
    let fasta = read(&dir.join("out_chr1.fasta"));
    assert_eq!(
        fasta, ">chr1:1-10_s0\nAA-AAGAAAA\n>chr1:1-10_s1\nAAAAAAAAAA\n",
        "the deletion consumes two reference columns"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 D29-01 B: an insertion adds `len(ALT) - len(REF)` columns but only
/// consumes `len(REF)` reference bases; the following site is not shifted.
#[test]
fn v29_01_msa_insertion_adds_columns_without_advancing_the_cursor() {
    let dir = fixture_dir("v29-msa-ins");
    let reference = write_fixture(&dir, "ref.fa", ">chr1\nACGTACGT\n");
    let vcf = write_fixture(
        &dir,
        "in.vcf",
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=8>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
chr1\t2\t.\tC\tCT\t50\tPASS\t.\tGT\t1/1\t0/0
chr1\t4\t.\tT\tA\t50\tPASS\t.\tGT\t1/1\t1/1
",
    );
    let request = {
        let mut __f06_133: ConvertRequest = ConvertRequest::default();
        __f06_133.targets = vec![ConvertTarget::Msa {
            reference,
            regions: Vec::new(),
            flank: 0,
            collapse_suffix: None,
        }];
        __f06_133.prefix = dir.join("out");
        __f06_133
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert --msa");
    let fasta = read(&dir.join("out_chr1.fasta"));
    assert_eq!(
        fasta, ">chr1:1-8_s0\nACTGAACGT\n>chr1:1-8_s1\nAC-GAACGT\n",
        "one insertion column; the 9th column is the extra insertion base"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 D29-01 B rule 4: an exact duplicate (same POS and REF span) keeps
/// last-wins; any other overlap is refused.
#[test]
fn v29_01_msa_overlap_rules() {
    let dir = fixture_dir("v29-msa-overlap");
    let reference = write_fixture(&dir, "ref.fa", ">chr1\nAAAAAAAAAA\n");
    let run = |tag: &str, body: &str| {
        let vcf = write_fixture(
            &dir,
            &format!("{tag}.vcf"),
            &format!(
                "##fileformat=VCFv4.2\n\
             ##contig=<ID=chr1,length=10>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n{body}"
            ),
        );
        let request = {
            let mut __f06_134: ConvertRequest = ConvertRequest::default();
            __f06_134.targets = vec![ConvertTarget::Msa {
                reference: reference.clone(),
                regions: Vec::new(),
                flank: 0,
                collapse_suffix: None,
            }];
            __f06_134.prefix = dir.join(tag);
            __f06_134
        };
        run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget()))
    };
    let duplicate = run(
        "dup",
        "chr1\t2\t.\tAAA\tA\t50\tPASS\t.\tGT\t0/0\n\
         chr1\t2\t.\tAAA\tA\t50\tPASS\t.\tGT\t1/1\n",
    )
    .expect("an exact duplicate is last-wins");
    assert_eq!(duplicate.files.len(), 1);
    let fasta = read(&dir.join("dup_chr1.fasta"));
    assert_eq!(
        fasta, ">chr1:1-10_s0\nAA--AAAAAA\n",
        "the second record's ALT replaces the first"
    );
    let overlap = run(
        "overlap",
        "chr1\t2\t.\tAAA\tA\t50\tPASS\t.\tGT\t1/1\n\
         chr1\t3\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n",
    )
    .expect_err("a record starting inside the previous REF span must be refused");
    assert!(
        overlap.to_string().contains("unsupported overlap"),
        "{overlap}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 D29-01 B rule 5 / V29-08: the record REF must match the reference
/// span, stay inside the contig, and the FASTA must not repeat a contig.
#[test]
fn v29_01_msa_reference_mismatch_bounds_and_duplicates() {
    let dir = fixture_dir("v29-msa-ref");
    let reference = write_fixture(&dir, "ref.fa", ">chr1\nACGTACGTAC\n");
    let run = |tag: &str, ref_text: &str, pos: u32| {
        let vcf = write_fixture(
            &dir,
            &format!("{tag}.vcf"),
            &format!(
                "##fileformat=VCFv4.2\n\
                 ##contig=<ID=chr1,length=10>\n\
                 ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\n\
                 chr1\t{pos}\t.\t{ref_text}\tA\t50\tPASS\t.\tGT\t1/1\n"
            ),
        );
        let request = {
            let mut __f06_135: ConvertRequest = ConvertRequest::default();
            __f06_135.targets = vec![ConvertTarget::Msa {
                reference: reference.clone(),
                regions: Vec::new(),
                flank: 0,
                collapse_suffix: None,
            }];
            __f06_135.prefix = dir.join(tag);
            __f06_135
        };
        run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget()))
    };
    let mismatch = run("mismatch", "T", 2).expect_err("REF must match the reference");
    assert!(
        mismatch
            .to_string()
            .contains("does not match the reference"),
        "{mismatch}"
    );
    let out_of_bounds =
        run("bounds", "AAA", 10).expect_err("a REF span past the contig end must be refused");
    assert!(
        out_of_bounds
            .to_string()
            .contains("exceeds the reference contig length"),
        "{out_of_bounds}"
    );

    let duplicate_ref = write_fixture(&dir, "dup-ref.fa", ">chr1\nACGTACGTAC\n>chr1\nACGTACGTAC\n");
    let vcf = write_fixture(
        &dir,
        "ok.vcf",
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t1/1
",
    );
    let err = run_convert(
        Some(&vcf),
        &{
            let mut __f06_136: ConvertRequest = ConvertRequest::default();
            __f06_136.targets = vec![ConvertTarget::Msa {
                reference: duplicate_ref,
                regions: Vec::new(),
                flank: 0,
                collapse_suffix: None,
            }];
            __f06_136.prefix = dir.join("dup-ref");
            __f06_136
        },
        &reed::RunContext::idle(&budget()),
    )
    .expect_err("a duplicate FASTA contig name must be refused");
    assert_eq!(err.kind(), reed::ErrorKind::Usage, "{err}");
    assert!(
        err.to_string().contains("duplicate FASTA record name"),
        "{err}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// v29 V29-07: a contig name containing `/` becomes one percent-encoded
/// filename component instead of a subdirectory.
#[test]
fn v29_07_msa_contig_slash_is_percent_encoded() {
    let dir = fixture_dir("v29-msa-slash");
    let reference = write_fixture(&dir, "ref.fa", ">a/b\nACGT\n>chr1\nACGT\n");
    let vcf = write_fixture(
        &dir,
        "in.vcf",
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=4>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t1/1
",
    );
    let request = {
        let mut __f06_137: ConvertRequest = ConvertRequest::default();
        __f06_137.targets = vec![ConvertTarget::Msa {
            reference,
            regions: Vec::new(),
            flank: 0,
            collapse_suffix: None,
        }];
        __f06_137.prefix = dir.join("out");
        __f06_137
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert --msa");
    assert!(
        dir.join("out_a%2Fb.fasta").exists(),
        "the slash must be encoded into the filename"
    );
    assert!(
        !dir.join("out_a").exists(),
        "no subdirectory may be created"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// A 300 bp REF value must survive the MSA (the per-sample lengths used to
/// wrap at 255, truncating the alignment). v29 D29-01 B replaces the old
/// D15-26 width: the REF span consumes its reference columns instead of
/// adding one column per remaining position.
#[test]
fn msa_long_deletion_is_not_truncated() {
    let dir = fixture_dir("msa-long");
    let reference_seq = "ACGT".repeat(250); // 1000 bp
    let reference = format!(">chr1\n{reference_seq}\n");
    let deletion_ref = &reference_seq[..300]; // positions 1..=300
    let vcf_text = format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=1000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\n\
         chr1\t1\t.\t{deletion_ref}\tA\t50\tPASS\t.\tGT\t0/1\t0/0\n\
         chr1\t601\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n"
    );
    let vcf = write_fixture(&dir, "in.vcf", &vcf_text);
    let r#ref = write_fixture(&dir, "ref.fa", &reference);
    let request = {
        let mut __f06_138: ConvertRequest = ConvertRequest::default();
        __f06_138.targets = vec![ConvertTarget::Msa {
            reference: r#ref,
            regions: vec!["chr1:1-1000".into()],
            flank: 0,
            collapse_suffix: None,
        }];
        __f06_138.prefix = dir.join("out");
        __f06_138
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let fasta = read(&dir.join("out_chr1_1-1000.fasta"));
    let mut seqs: Vec<(String, String)> = Vec::new();
    for line in fasta.lines() {
        if let Some(name) = line.strip_prefix('>') {
            seqs.push((name.to_string(), String::new()));
        } else if let Some(last) = seqs.last_mut() {
            last.1.push_str(line);
        }
    }
    assert_eq!(seqs.len(), 2, "{fasta}");
    let (s0_name, s0) = &seqs[0];
    let (s1_name, s1) = &seqs[1];
    assert_eq!(s0_name, "chr1:1-1000_s0");
    assert_eq!(s1_name, "chr1:1-1000_s1");
    // v29 D29-01 B: the 300 bp REF consumes its 300 reference columns, and
    // the SNP at POS 601 is its own column — width 1000, not 1299.
    assert_eq!(s0.len(), 1000, "alignment width equals the region length");
    assert_eq!(s1.len(), 1000);
    // s0 carries the 1-base ALT plus 299 gaps; s1 the full 300 bp REF.
    assert!(
        s0.starts_with(&format!("A{}", "-".repeat(299))),
        "{}",
        &s0[..320]
    );
    assert_eq!(&s1[..300], &reference_seq[..300]);
    // The POS 601 block lands at column 601 (0-based 600): s0 is A/G (R),
    // s1 is the REF A.
    assert_eq!(&s0[600..601], "R");
    assert_eq!(&s1[600..601], "A");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v15 D15-7 (bounded form): a hapmap whose rows exceed the 4 MiB spill
/// threshold is written to a temp file at the sink and streamed back at
/// render time. The output must be byte-identical to the in-memory path;
/// the fixture is sized to cross the threshold by construction.
#[test]
fn hapmap_spills_past_the_threshold() {
    use std::fmt::Write as _;

    let dir = fixture_dir("hmp-spill");
    let n = 120_000_u32;
    let mut text = String::with_capacity(n as usize * 64);
    text.push_str(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3\n",
    );
    for pos in 1..=n {
        writeln!(
            text,
            "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\t./."
        )
        .expect("invariant: write");
    }
    // Plain (uncompressed) input keeps the fixture cheap to build.
    let vcf = dir.join("in.vcf");
    std::fs::write(&vcf, &text).expect("invariant: write");
    let request = {
        let mut __f06_139: ConvertRequest = ConvertRequest::default();
        __f06_139.targets = vec![ConvertTarget::Hapmap];
        __f06_139.prefix = dir.join("out");
        __f06_139
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");

    let mut expected = String::from(
        "rs#\talleles\tchrom\tpos\tstrand\tassembly#\tcenter\tprotLSID\tassayLSID\tpanelLSID\tQCcode\ts0\ts1\ts2\ts3\n",
    );
    expected.reserve(n as usize * 64);
    for pos in 1..=n {
        writeln!(
            expected,
            "chr1:{pos}\tA/G\tchr1\t{pos}\t+\tNA\tNA\tNA\tNA\tNA\tNA\tA\tR\tG\tN"
        )
        .expect("invariant: write");
    }
    assert!(
        expected.len() > 4 << 20,
        "fixture must cross the 4 MiB spill threshold: {}",
        expected.len()
    );
    let hmp = read(&dir.join("out.hmp.txt"));
    assert_eq!(hmp, expected, "spilled hapmap must match byte for byte");
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v15 D15-7 (bounded form, targets 2+3): the `--012` cells and the
/// phylogenetic columns exceed the 4 MiB spill threshold and are streamed
/// back at render time. Byte-identical output is asserted against the
/// in-memory expectation; the fixture is sized to cross the threshold.
#[test]
fn count_matrix_and_phylo_spill_past_the_threshold() {
    use std::fmt::Write as _;

    let dir = fixture_dir("spill-012");
    let n_samples = 200_usize;
    let n_sites = 25_000_usize;
    assert!(
        n_samples * n_sites > 4 << 20,
        "fixture must cross the 4 MiB spill threshold"
    );
    let gt = ["0/0", "0/1", "1/1", "./."];
    // One constant GT per sample keeps the fixture cheap: every sample
    // column is a repeat of one token.
    let mut suffix = String::with_capacity(n_samples * 4);
    for j in 0..n_samples {
        write!(suffix, "\t{}", gt[j % 4]).expect("invariant: write");
    }
    let mut text = String::with_capacity(n_sites * (32 + n_samples * 4));
    text.push_str(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for j in 0..n_samples {
        write!(text, "\ts{j}").expect("invariant: write");
    }
    text.push('\n');
    for pos in 1..=n_sites {
        write!(text, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT").expect("invariant: write");
        text.push_str(&suffix);
        text.push('\n');
    }
    let vcf = dir.join("in.vcf");
    std::fs::write(&vcf, &text).expect("invariant: write");
    let request = {
        let mut __f06_140: ConvertRequest = ConvertRequest::default();
        __f06_140.targets = vec![
            ConvertTarget::CountMatrix,
            ConvertTarget::Phylo {
                formats: PhyloFormats {
                    phylip: true,
                    ..PhyloFormats::default()
                },
                options: {
                    let mut __f06_141: PhyloOptions = PhyloOptions::default();
                    __f06_141.outgroup = None;
                    __f06_141.resolve_iupac = false;
                    __f06_141.write_used_sites = false;
                    __f06_141
                },
            },
        ];
        __f06_140.prefix = dir.join("out");
        __f06_140
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");

    // `--012`: one row per sample, the same token repeated.
    let tokens = ["0", "1", "2", "-1"];
    let suffixes: Vec<String> = tokens
        .iter()
        .map(|t| {
            let mut s = String::with_capacity(n_sites * 3);
            for _ in 0..n_sites {
                s.push('\t');
                s.push_str(t);
            }
            s
        })
        .collect();
    let mut expected_012 = String::with_capacity(n_samples * (4 + n_sites * 3));
    for j in 0..n_samples {
        write!(expected_012, "{j}").expect("invariant: write");
        expected_012.push_str(&suffixes[j % 4]);
        expected_012.push('\n');
    }
    assert_eq!(read(&dir.join("out.012")), expected_012);

    // `.012.pos` and `.012.indv`.
    let mut expected_pos = String::with_capacity(n_sites * 10);
    for pos in 1..=n_sites {
        writeln!(expected_pos, "chr1\t{pos}").expect("invariant: write");
    }
    assert_eq!(read(&dir.join("out.012.pos")), expected_pos);
    let mut expected_indv = String::new();
    for j in 0..n_samples {
        writeln!(expected_indv, "s{j}").expect("invariant: write");
    }
    assert_eq!(read(&dir.join("out.012.indv")), expected_indv);

    // PHYLIP: header + padded rows of one repeated letter.
    let runs: Vec<String> = ["A", "R", "G", "N"]
        .iter()
        .map(|letter| letter.repeat(n_sites))
        .collect();
    let width = "s199".len() + 3;
    let mut expected_phy = format!("{n_samples} {n_sites}\n");
    for j in 0..n_samples {
        let name = format!("s{j}");
        expected_phy.push_str(&name);
        expected_phy.push_str(&" ".repeat(width - name.len()));
        expected_phy.push_str(&runs[j % 4]);
        expected_phy.push('\n');
    }
    assert_eq!(read(&dir.join("out.phy")), expected_phy);
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v15 D15-7 (MSA): the per-contig frame streams exceed the 4 MiB spill
/// threshold and the render walks them once per sample, so no region-sized
/// buffer is materialized. Byte-identical output is asserted against a
/// formula-built expectation; the fixture is sized to cross the threshold.
#[test]
fn msa_frames_spill_past_the_threshold() {
    use std::fmt::Write as _;

    let dir = fixture_dir("msa-spill");
    let n_samples = 80_usize;
    let n_sites = 60_000_usize;
    assert!(
        n_sites * (12 + n_samples) > 4 << 20,
        "fixture must cross the 4 MiB spill threshold"
    );
    // Constant GT per sample keeps the expected rows a repeated letter.
    let gt = ["0/0", "0/1", "1/1", "./."];
    let mut suffix = String::with_capacity(n_samples * 4);
    for j in 0..n_samples {
        write!(suffix, "\t{}", gt[j % 4]).expect("invariant: write");
    }
    let mut text = String::with_capacity(n_sites * (32 + n_samples * 4));
    text.push_str(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=60000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for j in 0..n_samples {
        write!(text, "\ts{j}").expect("invariant: write");
    }
    text.push('\n');
    for pos in 1..=n_sites {
        // REF = A, ALT = G at every position (the FASTA is not consulted on
        // record positions; A/G het is IUPAC R).
        write!(text, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT").expect("invariant: write");
        text.push_str(&suffix);
        text.push('\n');
    }
    let vcf = dir.join("in.vcf");
    std::fs::write(&vcf, &text).expect("invariant: write");
    let reference = dir.join("ref.fa");
    std::fs::write(&reference, format!(">chr1\n{}\n", "A".repeat(n_sites)))
        .expect("invariant: write reference");
    let request = {
        let mut __f06_142: ConvertRequest = ConvertRequest::default();
        __f06_142.targets = vec![ConvertTarget::Msa {
            reference: reference.clone(),
            regions: Vec::new(),
            flank: 0,
            collapse_suffix: None,
        }];
        __f06_142.prefix = dir.join("out");
        __f06_142
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");

    let letters = ["A", "R", "G", "A"]; // 0/0, 0/1, 1/1, ./.
    let mut expected = String::with_capacity(n_samples * (n_sites + 32));
    for j in 0..n_samples {
        writeln!(expected, ">chr1:1-{n_sites}_s{j}").expect("invariant: write");
        expected.push_str(&letters[j % 4].repeat(n_sites));
        expected.push('\n');
    }
    assert_eq!(read(&dir.join("out_chr1.fasta")), expected);
    let _ = std::fs::remove_dir_all(&dir);
}

/// doc_v23 V23-11: `--reference` is read as a stream now. The parse must be
/// unchanged: CRLF line endings, blank lines, a header carrying a
/// description, and several records all have to produce the same MSA as the
/// single-line-per-record reference used above.
#[test]
fn msa_reference_parses_crlf_blanks_and_multi_record_fastas() {
    let dir = fixture_dir("msa-crlf");
    // CRLF endings, a blank line, a description after the name, and a
    // second contig (unused by the region) to exercise the record switch.
    let reference = ">chr1 description here\r\nAACCGGT\r\n\r\nTAA\r\n>chr2\r\nGGGG\r\n";
    let vcf_text = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0
chr1\t5\t.\tG\tT\t50\tPASS\t.\tGT\t0/0\t0/1
";
    let vcf = write_fixture(&dir, "in.vcf", vcf_text);
    let r#ref = write_fixture(&dir, "ref.fa", reference);
    let request = {
        let mut __f06_143: ConvertRequest = ConvertRequest::default();
        __f06_143.targets = vec![ConvertTarget::Msa {
            reference: r#ref,
            regions: vec!["chr1:1-10".into()],
            flank: 0,
            collapse_suffix: None,
        }];
        __f06_143.prefix = dir.join("out");
        __f06_143
    };
    run_convert(Some(&vcf), &request, &reed::RunContext::idle(&budget())).expect("convert");
    let fasta = read(&dir.join("out_chr1_1-10.fasta"));
    // The CRLF/blank handling is the point: the reference is 10 bases
    // (AACCGGT + TAA, with the blank CRLF line dropped) and the two SNPs
    // rewrite positions 2 and 5. s0 is 0/1 at both; s1 is 0/0 then 0/1.
    assert_eq!(
        fasta, ">chr1:1-10_s0\nARCCGGTTAA\n>chr1:1-10_s1\nAACCKGTTAA\n",
        "CRLF and blank lines must parse like the LF fixture"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
