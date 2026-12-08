---
title: Library use
---

The `reed` facade is the library entry; `reed-cli` installs the command-line
binary. Both use the same typed request model. The repository
[README](https://github.com/WWz33/reed#readme) gives the CLI and library
overview and the installation steps.

```toml
[dependencies]
reed = "0.7"
```

The published surface covers the `reed` crate root and `prelude`, together with
the public APIs of the eight support packages. All nine release crates share the
`0.7.x` lockstep and follow semver. `#[doc(hidden)] reed::frontend` is the
front-end escape hatch and stays outside the promise. Errors are `reed::Error`,
classified by `is_usage()`/`is_runtime()`/`is_io()`, with the message read
through `Display`/`source()`.

## Stability

The root items, `run_*` entry points, the `prelude` and the support-package APIs
follow semver (`0.x`: breaking changes need a minor bump). `#[doc(hidden)]
reed::frontend` is the only module outside the promise. See
`docs/spec/api-contract.md` §2, §8–§20.

## Minimal-dependency builds

`reed` and `reed-reduce` default to the dependency-free fallback. A minimal
library build needs no faer:

```bash
cargo add reed
```

Enable the pure-Rust faer eigensolver when performance matters:

```bash
cargo add reed --features faer-backend
```

`reed-cli` enables `faer-backend` by default. The feature switches only the
internal linear-algebra path and changes performance and binary size; output
formats and statistic definitions are unchanged. Backend parity is checked at a
`1e-12` relative tolerance (`crates/reed-reduce/src/pca.rs:278-287`), so
last-digit differences are possible. The CLI always enables `faer-backend`, so
the CLI/golden byte contract is unaffected by feature selection.

## Entry points

The crate root exports one `run_*` per subcommand (`_opened` variants take an
already-opened `OpenedInput` and are listed in `ci/api/reed.txt`):

| Entry point | Request | Report |
|---|---|---|
| `run_filter` | `FilterSpec` | `FilterReport` |
| `run_popgen` | `PopgenRequest` | `PopgenReport` |
| `run_stats` | `StatsReportRequest` | `StatsOutcome` |
| `run_rename` | `RenameSpec` | `RenameReport` |
| `run_index` | `WriteIndex` (argument) | `IndexOutcome` |
| `run_convert` | `ConvertRequest` | `ConvertReport` |
| `run_pca` | `PcaRequest` | `PcaReport` |
| `run_dapc` | `DapcRequest` | `DapcReport` |
| `run_distance` | `DistanceRequest` | `DistanceReport` |

The signature pattern is uniform: `fn run_*(input: Option<&Path>, request: &XxxRequest, ctx: &RunContext<'_>) -> Result<XxxReport>`. `RunContext` (`reed::RunContext`) borrows the run's `ThreadBudget` and `AbortSignal`; build one with `RunContext::new(&budget, &abort.signal)` from an `Abort` (`reed::abort_for(&budget)`), or `RunContext::idle(&budget)` when the caller has no cancellation source. `ThreadBudget::default()` means "all cores + half of physical memory", the same as the CLI defaults. The same names are available as `use reed::prelude::*;`; the prelude only re-exports root items (the `run_*` entry points, requests, reports, errors, budgets and `RunContext`).

## Population statistics

```rust
use reed::{PopgenRequest, Populations, StatKind};

let mut request = PopgenRequest::default();
request.kinds = vec![StatKind::Pi { group: 0, per_bp: false }];
request.populations = Populations::File("pops.txt".into());
let budget = reed::ThreadBudget::default();
let ctx = reed::RunContext::idle(&budget);
let report = reed::run_popgen(Some("in.vcf.gz".as_ref()), &request, &ctx)?;
let tsv = reed::render_tsv(&report.windows, &request.kinds, false);
```

The population mapping does not have to touch disk:

```rust
let mut request = PopgenRequest::default();
request.kinds = vec![StatKind::Pi { group: 0, per_bp: false }];
request.populations = Populations::Assignment(vec![
    ("sample1".into(), "popA".into()),
    ("sample2".into(), "popB".into()),
]);
```

`StatKind` variants cover every CLI statistic (`Pi`, `Dxy`, `Fst`, `WattersonTheta`, `TajimaD`, `Pbs`, the f-statistic family, `Sfs`, the LD family); requests the CLI cannot spell (per-bp statistics, a `Regions` grid) fail in `to_args()` rendering but work when called directly.

## Format conversion

```rust
use reed::{ConvertRequest, ConvertTarget, PhyloFormats, PhyloOptions};

let mut request = ConvertRequest::default();
request.targets = vec![ConvertTarget::Phylo {
    formats: PhyloFormats { phylip: true, fasta: true, nexus: false },
    options: PhyloOptions::default(),
}];
request.prefix = "matrices".into();
let budget = reed::ThreadBudget::default();
let ctx = reed::RunContext::idle(&budget);
let report = reed::run_convert(Some("in.vcf.gz".as_ref()), &request, &ctx)?;
```

## Requests and reports

| Request type | Report type |
|---|---|
| `PopgenRequest` | `PopgenReport` |
| `FilterSpec` | `FilterReport` |
| `StatsReportRequest` | `StatsOutcome` |
| `RenameSpec` | `RenameReport` |
| `ConvertRequest` | `ConvertReport` |
| (no request structure for index) | `IndexOutcome` |

`render_tsv` renders a windowed-statistics report; the remaining writer modules are front-end-only (behind `#[doc(hidden)] reed::frontend`, not part of the stability promise).

## Round-trip rendering

`PopgenRequest::to_args(&group_names)` and `FilterSpec::to_args()` render a request back to CLI spelling, and `parse(render(x)) == x` (locked by tests). Uses: recording a library-built request in a log, or building it in code and handing it to a CLI process.
