---
title: 库调用
---

`reed` 门面是库入口；`reed-cli` 安装命令行二进制。两者使用同一套类型化请求模型。
仓库 [README](https://github.com/WWz33/reed#readme) 给出 CLI 与库的总览及安装步骤。

```toml
[dependencies]
reed = "0.7"
```

发布面覆盖 `reed` crate 根与 `prelude`，以及 8 个支持包的公开 API。9 个发布 crate
统一使用 `0.7.x` lockstep，并遵循 semver。`#[doc(hidden)] reed::frontend` 是前端
逃生门，位于稳定承诺之外。错误用 `reed::Error` 表示，通过
`is_usage()`/`is_runtime()`/`is_io()` 分类，`Display`/`source()` 读消息。

## 稳定性

根模块条目、`run_*` 入口、`prelude` 与支持包 API 遵循 semver（0.x：破坏性变更走
minor）。`#[doc(hidden)] reed::frontend` 是唯一位于承诺之外的模块。见
`docs/spec/api-contract.md` §2、§8–§20。

## 最小依赖构建

`reed` 与 `reed-reduce` 默认使用无第三方数值依赖的回退后端。最小库构建不需要 faer：

```bash
cargo add reed
```

需要纯 Rust 的 faer 特征值求解器时显式开启：

```bash
cargo add reed --features faer-backend
```

`reed-cli` 默认启用 `faer-backend`。feature 只切换内部线性代数路径，影响性能与二进制体积；输出格式与统计定义不变。两套后端在 `1e-12` 相对容差内对拍（`crates/reed-reduce/src/pca.rs:278-287`），末位可能不同。CLI 固定启用 `faer-backend`，CLI/golden 字节契约不受 feature 切换影响。

## 入口函数

crate 根每个子命令导出一个 `run_*`（`_opened` 变体接收已打开的 `OpenedInput`，
完整清单见 `ci/api/reed.txt`）：

| 入口 | 请求 | 报告 |
|---|---|---|
| `run_filter` | `FilterSpec` | `FilterReport` |
| `run_popgen` | `PopgenRequest` | `PopgenReport` |
| `run_stats` | `StatsReportRequest` | `StatsOutcome` |
| `run_rename` | `RenameSpec` | `RenameReport` |
| `run_index` | `WriteIndex`（参数） | `IndexOutcome` |
| `run_convert` | `ConvertRequest` | `ConvertReport` |
| `run_pca` | `PcaRequest` | `PcaReport` |
| `run_dapc` | `DapcRequest` | `DapcReport` |
| `run_distance` | `DistanceRequest` | `DistanceReport` |

签名模式统一：`fn run_*(input: Option<&Path>, request: &XxxRequest, ctx: &RunContext<'_>) -> Result<XxxReport>`。`RunContext`（`reed::RunContext`）借用本次运行的 `ThreadBudget` 与 `AbortSignal`：有取消源时用 `RunContext::new(&budget, &abort.signal)`（`Abort` 来自 `reed::abort_for(&budget)`），没有时用 `RunContext::idle(&budget)`。`ThreadBudget::default()` 即"全部核 + 物理内存一半"，与 CLI 缺省一致。这些名字也可用 `use reed::prelude::*;` 一次导入；prelude 只再导出根项（`run_*` 入口、请求、报告、错误、预算与 `RunContext`）。

## 群体统计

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

群体映射可以不落盘：

```rust
let mut request = PopgenRequest::default();
request.kinds = vec![StatKind::Pi { group: 0, per_bp: false }];
request.populations = Populations::Assignment(vec![
    ("sample1".into(), "popA".into()),
    ("sample2".into(), "popB".into()),
]);
```

`StatKind` 的变体覆盖 CLI 的全部统计量（`Pi`、`Dxy`、`Fst`、`WattersonTheta`、`TajimaD`、`Pbs`、f 统计量族、`Sfs`、LD 族）；CLI 拼不出来的请求（per-bp 统计、`Regions` 网格）在 `to_args()` 渲染时报错，不影响直接调用。

## 格式转换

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

## 请求与报告

| 请求类型 | 报告类型 |
|---|---|
| `PopgenRequest` | `PopgenReport` |
| `FilterSpec` | `FilterReport` |
| `StatsReportRequest` | `StatsOutcome` |
| `RenameSpec` | `RenameReport` |
| `ConvertRequest` | `ConvertReport` |
| （index 无请求结构） | `IndexOutcome` |

`render_tsv` 渲染窗口统计报告；其余写出模块只属于前端（位于 `#[doc(hidden)] reed::frontend`，不在稳定性承诺内）。

## 往返渲染

`PopgenRequest::to_args(&group_names)` 与 `FilterSpec::to_args()` 把请求渲染回 CLI 拼写，且 `parse(render(x)) == x`（有测试锁定）。用处：把库层构造的请求记进日志、或在库里拼好请求后交给 CLI 进程执行。
