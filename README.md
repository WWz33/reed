# reed

[English](README.md) | [简体中文](README.zh-CN.md)

reed is a population-genetics toolkit written in Rust. It reads VCF/BCF and computes π, dxy, Fst, θ, Tajima's D, PBS, SFS, f-statistics and LD decay by window or genome-wide. It also does hard filtering, LD pruning, QC reports, PCA/DAPC, between-individual matrices, format conversion and indexing.

reed has two entry points:

- **Library**: the `reed` facade crate (`cargo add reed`) exposes typed requests, `run_*` drivers, reports and one error type. The published API and its stability promise are in [`docs/spec/api-contract.md`](docs/spec/api-contract.md).
- **Command line**: `reed-cli` installs the `reed` binary; the examples below use it.

## Installation

Requires Rust 1.91 or newer. The `--threads` option accepts 1–1024 workers;
zero and values above 1024 are rejected as usage errors.

### Command line

```bash
git clone https://github.com/WWz33/reed.git
cd reed
cargo install --locked --path crates/reed-cli
~/.cargo/bin/reed --version
```

The default installation path is `~/.cargo/bin/reed`. Add `~/.cargo/bin` to your
PATH to run `reed` directly. The CLI build enables the pure-Rust `faer` backend
by default.

### Library

```bash
cargo add reed
```

The facade re-exports the request types, `run_*` entry points, reports and
`reed::Error`; `use reed::prelude::*;` brings them into scope. The
[library guide](docsite/src/content/docs/library.md) lists every entry point,
its request and report type, and runnable examples.

### Minimal-dependency builds

`reed` and `reed-reduce` default to the dependency-free backends. Without the
`faer-backend` feature, `reed-reduce` uses the fallback eigensolver and `reed`
stays at its minimal dependency set:

```bash
# minimal library build: no faer
cargo add reed

# opt in to the pure-Rust faer eigensolver
cargo add reed --features faer-backend
```

The feature switches only the internal linear-algebra path and affects
performance and binary size; output formats and statistic definitions stay
unchanged. The two backends are checked against each other at a `1e-12`
relative tolerance (`crates/reed-reduce/src/pca.rs:278-287`), so last-digit
differences are possible. The CLI always enables `faer-backend`, so the
CLI/golden byte contract is unaffected by feature selection. See
[`docs/spec/api-contract.md`](docs/spec/api-contract.md) §4 and §11 for the
full feature policy.

## Quick start

```bash
# index the input
reed index raw.vcf.gz

# hard filter: mask shallow genotypes, then site thresholds
reed filter raw.vcf.gz -o clean.vcf.gz -Oz6 --min-dp 5 --min-gq 20 --geno 0.1 --maf 0.05 -W

# windowed statistics on a variant-only file
reed popg clean.vcf.gz --pop pops.txt --variant-only --pi --fst --window 100k -o out

# QC report and histograms
mkdir -p qc
reed stats raw.vcf.gz --freq --missing --depth --hist qual,dp-site,gq -o qc/raw

# LD pruning, then PCA
reed filter clean.vcf.gz --indep-pairwise 50 5 0.2 -Oz6 -o pruned.vcf.gz
reed pca pruned.vcf.gz --pcs 20 -o pcs

# between-individual matrices and a tree
reed distance clean.vcf.gz --type grm -o rel
reed distance clean.vcf.gz --type 1-ibs --tree nj --bootstrap 100 -o tree
```

## Documentation

The full manual is in [`docsite/`](docsite/): installation, one page per command with every option, a step-by-step quick start, filter expressions, output conventions and the Rust API. It is built with Astro Starlight and published at <https://wwz33.github.io/reed/>. Preview it locally with:

```bash
cd docsite && npm install && npm run dev
```

The public API contract, including the lockstep support packages, feature
defaults, error and panic policies, is in
[`docs/spec/api-contract.md`](docs/spec/api-contract.md). The 0.7 decision record
is in [`docs/spec/v0.7-decisions.md`](docs/spec/v0.7-decisions.md).

## Citation

Cite the papers behind the statistics in use; the full list is in [`docsite/src/content/docs/citation.md`](docsite/src/content/docs/citation.md).

## License

MIT OR Apache-2.0. See [LICENSE-MIT](LICENSE-MIT) and [LICENSE-APACHE](LICENSE-APACHE).
