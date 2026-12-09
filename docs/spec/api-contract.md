# ADR: reed 公共 API 契约（P0）

> 状态：**接受并冻结（2026-11-12）**。依据 `docs/rounds/v30/03-synthesis.md` §4 P0。
> 发布包边界于 2026-11-19 按 [api-release-amendment.md](api-release-amendment.md) 修订；
> 门面稳定 API、MSRV、feature 与兼容承诺仍保持本 ADR 冻结内容。
> **0.7 修订（2026-12-09）**：版本语义从 0.5.x 推进到 0.7.x，并按
> [v0.7-decisions.md](v0.7-decisions.md) 的 D1–D12 增补政策段（§8–§20）。
> 本文件回答"发布什么、承诺什么、依赖什么、怎么验证"。变更必须另立 ADR，
> 不得在同一轮内悄悄改变；冻结期 6 个月（至 2027-05-12），0.7 修订以 §8–§20 为准。

## 1. 发布面

| 对象 | 决定 | 理由 |
|---|---|---|
| `reed`（门面，L4） | **发布**，crates.io | 唯一"设计出来的 API"；`run_*` + 请求/报告/错误 + `prelude` |
| `reed-core/io/engine/stats/filter/graph/distance/reduce` | **发布，0.7.0 lockstep** | `reed` 的正常依赖；必须先于门面按依赖顺序上架，作为实现支撑包；公开 API 同为 lockstep 稳定面 |
| `reed-cli` | `publish = false` | 二进制；CLI 输出另有 byte-identical 承诺 |
| `oracle` | `publish = false` | 测试/对拍工具 |

`reed` 的发布包由 Cargo 根据 crate 清单生成；测试和开发文档不是 facade 的发布契约。
发布前必须先按 `ci/check-package.sh` 输出的顺序上架全部正常 library 依赖，最后再上架
`reed` facade。`reed-cli` 与 `reed-oracle` 始终不发布。

## 2. 稳定面

- **承诺**：`reed` 根模块的公开项 + `reed::prelude` 是门面层面的 semver 对象；
  支持包的公开 API 按下一项的 lockstep 承诺管理。
- **`prelude` 的边界**：`reed::prelude` 只是根导出的便捷集合（`use reed::prelude::*;`），
  内容必须全部来自根导出；它不引入新的类型或额外承诺。
- **支持包**：8 个支持包与 `reed` 组成 9 个发布 crate，统一使用 `0.7.x` lockstep 发布，
  满足 Cargo registry 依赖解析；它们的**公开 API 也是 lockstep 稳定面**（doc_v30 P1-7
  第 2 选项）：支持包的删除/改签名必须按 semver bump，并由独立 API 快照与 semver 门验证。
  这样 `reed` 公开签名中的支持包类型不会在未 bump 的情况下改变。公开 trait 的开放/sealed
  身份见 §12，`#[doc(hidden)] reed::frontend` 仍是不承担稳定承诺的前端逃生门。
- **不发布**：`reed-cli` 与 `reed-oracle`；前者是二进制，后者是测试/对拍工具。
- **可命名性**：出现在 `reed` 公开签名里的每个类型，必须能从 `reed::*` 命名；
  不能命名的类型要么导出，要么改成 opaque（V30-Q02/T02）。
- **内部依赖**：`reed` 的公开签名不得直接使用 `reed-core` 等下层 crate 的类型名，
  除已在 `reed` 根显式 re-export 的项。

## 3. 外部依赖政策

默认 **opaque**：`noodles`、`serde`、`memmap2`、`rayon` 等第三方类型**不进入**
`reed` 的公开签名。确需暴露时只有两条路：

1. 在 `reed` 根显式 re-export，并登记到 `ci/external-types-allowlist.toml`；
2. 用 reed 自有类型包一层（推荐）。

现状（V30-T05：noodles 10 项、serde 37 个类型）属于待清偿债务，由 P3 的
`cargo-check-external-types` 门逐步收紧到 allowlist 之外为零。`serde` derive 产生的
`Serialize/Deserialize` 实现不视为签名暴露，但 `serde_json::Value` 之类的字段类型算。

## 4. MSRV / edition / feature

- **MSRV = 1.91**（`rust-version`，全 workspace 一致）；`edition = 2024`，`resolver = 3`。
- feature 只用于**可选后端**，不得改变默认语义：
  - `reed-reduce` 的 `default = []`：默认构建只含零依赖回退后端，必须能编译
    （V30-Q31）；`faer-backend = ["dep:faer"]` 由调用方显式开启。
  - `reed` 转发 `faer-backend = ["reed-reduce/faer-backend"]`，默认 feature 集保持最小；
    `reed-cli` 在自身清单显式启用 `reed/faer-backend`，让 CLI 默认构建包含 faer 后端。
  - 新增 feature 必须有 `cargo hack --feature-powerset` 计划与 `--no-default-features` 门。
- 同一输入下，feature 开关只切换内部线性代数路径，只影响性能与二进制体积；
  输出格式与统计定义不变，后端对拍在 `1e-12` 相对容差内，末位可能不同。
  CLI 固定启用 `faer-backend`，CLI/golden 字节契约不受 feature 切换影响。
- 最小构建入口：`cargo add reed` 得到无 faer 的门面；需要 faer 时
  `cargo add reed --features faer-backend`；`cargo install --path crates/reed-cli` 默认包含
  faer 后端（D2、D11）。

## 5. 兼容承诺

| 面 | 承诺 | 门 |
|---|---|---|
| 库 API（`reed` 根 + `prelude`） | semver；删除/改签名按 major（0.x 按 minor） | `cargo semver-checks -p reed` |
| CLI stdout/stderr/输出文件 | 同一 0.x 系列内 **byte-identical**（除 `--version`/时间戳） | 黄金夹具 + 契约测试 |
| 公开文件格式（VCF/BCF/PHYLIP/012/…） | 只增不改；字段顺序与数值舍入视为契约 | 各命令的 parity/golden 测试 |
| 支持包 API（8 个支持包，与 `reed` 共 9 个发布 crate） | 0.7.x lockstep；同样按 semver 管理 | 每个 crate 的 `cargo semver-checks` + `ci/api/<crate>.txt` 快照 |
| `docs/rounds/` | 历史记录，不是契约 | — |

## 6. 机器门

**本批已接入 CI（2026-11-12）**：

1. `cargo public-api -p <crate> -s > ci/api/<crate>.txt` 对 9 个发布 crate 入库，
   `ci/check-api.sh` 逐个做 diff；
2. `cargo check -p reed-reduce --no-default-features`（feature 空集必须能编译）；
3. dev/非 main 分支执行 fmt / release build / debug+release test / doctest /
   clippy `-D warnings` / `ci/check-doc-drift.sh` / `ci/check-structure.sh` 等完整门；
   main 和 PR→main 只验证公开树的 release build 与 MSRV source check，避免公开树
   缺少 dev-only docs/tests 时误报。具体分支边界以 `.github/workflows/ci.yml` 为准。

**P3 接入（2026-11-12）**：

4. **可命名性**：`ci/check-nameable.sh` 从快照提取下层 crate 的类型路径，
   要求每个类型都出现在 `crates/reed/tests/nameability.rs` 的 `reed::*` 导入里；
   编译失败即契约失败。`#[doc(hidden)] pub mod frontend` 是唯一的前端逃生门。
5. **外部类型**：`ci/check-external-types.sh`（固定 `nightly-2026-03-20`）+
   `ci/external-types-allowlist.toml`；只允许本 workspace 的模型 crate，
   `noodles`/`serde`/`rayon`/`memmap2` 进入签名即失败。
6. **feature**：`ci/check-features.sh`（`cargo hack --each-feature --workspace` +
   workspace 空 feature 集；包集合由 workspace 自动发现，新增 feature 不会漏门）。
7. **semver**：`ci/check-semver.sh` 对最新可达 tag 逐个跑 9 个发布 crate 的
   `cargo semver-checks -p <crate>`，**已设为 CI 必过**。workspace 已 bump 到
   `0.7.0`（0.x 的破坏版本），覆盖错误 source 链与表示变化、公开错误类型
   `#[non_exhaustive]` 与 `Display`/`Error`、`ErrorKind` 私有化、公开错误相等性删除、
   坐标/区间/`Mat` 私有字段、`LayoutId` 失效返回 `Option`、`ExecStrategy` 弃用窗口等；
   破坏性改动若不再 bump，该步会失败。
8. **文档派生**：`ci/check-docs.sh`（rustdoc `-D warnings`、每 crate doctest、
   `cargo modules orphans`、library.md 入口表对 `pub use … run_*` 的一致性）。
9. **package**：`reed` 及其全部正常 library 依赖均为 `0.7.0`、带 registry
   版本约束和可发布元数据；`reed-cli` 与 `reed-oracle` 保持 `publish = false`。
   `ci/check-package.sh` 验证 package 文件清单、正常 path 依赖的可发布性、版本约束
   和拓扑发布顺序。`cargo package -p reed --no-verify` 只有在这些前置 crate 已经发布
   到所选 registry 后才会通过；本地 gate 不把 registry 尚未包含它们误报为成功。

任何一条**已接入**的门在 CI 上失败，视为契约破坏，不得合并。

## 7. 功能边界（不是 semver 面）

以下能力**没有**完整实现，发布说明与文档不得写成已兼容：

- `.genome` 只保证 `Z0/Z1/Z2/PI_HAT/DST` 与 plink 1.9 对齐；`PPC/RATIO` 输出 `NA`，
  `RT/EZ/PHE` 是占位值（plink 的窗口计数与系谱推断不可从全位点统计复现）。
- `stats --summary` 不输出 `PSI` 与 `HWE` 两节；`--hardy`/`--het` 是替代路径。
- site-count (`WindowGrid::Sites`) 窗口仍返回 usage error，未实现。
- `--hwe P midp` 已实现 mid-p 调整（2026-11-23）；此前“可解析但拒绝”的边界解除。

## 8. 错误表示与因果链（D1、D7）

- `IoError::Io` 承载真实的 `std::io::Error`，`source()` 返回该错误；`#[from]` 生成的
  `From<std::io::Error>` 属于公开 API，后续修改按 semver 处理。
- 没有底层错误的纯消息条件使用无 source 的 `Message` 变体；该变体不伪造 I/O 因果链。
- `EngineError::Job`、`XvalError::Lda`、`CoreError::GroupFile` 等包装变体同样保留真实
  source；F-01 列出的 `IoError`、`FilterError::Io`、`EngineError::Job`、
  `XvalError::Lda`、`CoreError::GroupFile` 路径均保留 `source()`，调用方可以从
  `reed::Error` 到达底层错误。门面 usage 分类的 LDA 路径
  （`crates/reed/src/dapc/mod.rs:374-391` 的 `map_lda_err`/`map_xval_err`）仍将
  部分 `LdaError` 变体折成 usage 字符串；这是既有行为，不在 F-01 六条验收内，
  此处不声称所有门面重包装点都逐层转发 `source()`。0.8 评估 typed usage 载荷。
- `IoError::MalformedRecord` 已提供可选 `byte_offset`/`line_no` 字段与 `Display`；
  `Locus` 字段保持 `contig_name`/`pos1` 不变，新增位置是 additive 诊断信息。
- 0.7 的现有解析入口（`LineRef`/chunk 层）不携带流位置，生产构造点为 `None`，因此
  当前诊断以 `Locus { contig_name, pos1 }` 的语义定位为准；流位置接线列入 0.8，
  不得声称 0.7 已提供。
- 错误 `Display` 在位置存在时同时给出 `contig:pos` 与字节/行位置；只有语义位置时给出
  `contig:pos`。

## 9. 错误分类与相等性（D9、F-17）

- `reed::ErrorKind` 为私有实现细节；公开分类面是 `reed::Error` 的
  `is_usage()`、`is_runtime()`、`is_io()` 谓词。
- `is_usage()` 覆盖 CLI 退出码 2 的分类：请求构造、参数组合、能力声明与
  `FilterError::{Spec, Format, Usage}`；`is_runtime()` 覆盖数据、解码、引擎与外来后端
  失败（退出码 1）；`is_io()` 判断错误链中是否存在 I/O 失败。
- 公开错误类型保留 `Display`/`Error`，统一 `#[non_exhaustive]`；载荷变体可以增加。
- 公开错误类型提供 `source()` 因果链；`PartialEq`/`Eq` 从公开面退出。测试与调用方使用
  `matches!` 或谓词判断。该删除属于 0.7 breaking，记录在 `CHANGELOG.md`。

## 10. `thiserror` 层位政策（D3、F-10）

- `reed-core`、`reed-io`、`reed-engine` 使用 `thiserror` derive，范围限于 `Display`、
  `source` 与 `#[from]`；库层不使用 `anyhow`。
- `#[from]` 生成的 `From` 实现是公开 API，按 semver 管理；新增或移除转换必须更新
  API 快照。
- `reed-graph`、`reed-stats` 的未使用 `thiserror` 依赖在 0.7 删除；工作区依赖清单与
  实际使用保持一致。
- 其他错误类型的手写 `Display`/`Error` 遵循同一文案与 source 规则；新错误类型默认
  沿用本政策。

## 11. feature 默认与最小构建（D2、D11）

- `reed-reduce` 的 `default = []`；`faer-backend` 由直接调用方显式开启。
- `reed` 的 `faer-backend = ["reed-reduce/faer-backend"]` 是转发 feature，门面默认
  feature 集保持最小。
- `reed-cli` 显式启用 `reed/faer-backend`，CLI 默认构建包含 faer 后端。
- 最小构建示例：`cargo add reed`（无 faer）与 `cargo add reed --features faer-backend`
  （含 faer）；CLI 安装命令无需额外 feature。
- `--no-default-features`、feature powerset 与门面 feature 测试是必过门；同一输入下
  feature 只切换内部线性代数路径，只影响性能与二进制体积；输出格式与统计定义不变，
  后端对拍在 `1e-12` 相对容差内，末位可能不同。CLI 固定启用 `faer-backend`，
  CLI/golden 字节契约不受 feature 切换影响。

## 12. 公开 trait 扩展契约（D5、F-08）

- **开放 trait**：`ChunkJob`、`OrderedSink`、`ChunkSource` 文档承诺下游可以实现；
  签名、必需方法、`Send`/`Sync` 约束与 panic 行为属于稳定面，新增必需方法按 semver
  处理。
- **sealed trait**：`LocusSource`、`IndexQuery` 由 sealed 模式限制外部实现；下游通过
  门面类型使用其能力。
- 每个公开 trait 的 rustdoc 写明扩展身份与 `Send`/`Sync` 约束；`ChunkSource` 在门面
  继续 re-export，其 seal 评估与再导出策略同步。
- 目前 Rust 的 trait 扩展身份由 rustdoc 与源码级守卫共同表达；后续 major 可以收紧
  开放 trait 的必需方法集合，按 semver 记录。

## 13. panic 契约（F-02）

- 发布 crate 的公开入口在 panic 时使用 `#[track_caller]`，并在 `# Panics` 段准确描述
  触发条件；已有入口复核后补齐，例外逐条登记。
- `run_auxiliary` 传播工作线程的 panic（引擎的 panic 捕获点不上吞），调用方看到与
  串行路径一致的 panic。
- LLE 便捷轨的 panic 文案固定为
  `invariant: LLE is documented for n <= LLE_MAX_SAMPLES`，测试断言该文案。
- `Mat` 形状不匹配、`sym_eig*` 前置条件与 `Pos1::to_pos0` 的 checked 替代路径在 rustdoc
  中写明；`to_pos0_checked` 提供无 panic 的转换。

## 14. `ExecStrategy` 弃用窗口（D4、F-04）

- `ExecStrategy`、`choose_for_mind`、`FilterPlan.strategy`、`FilterOptions.strategy`
  作为已外泄存量保留，统一标记 `#[deprecated]`，目标移除版本 0.8。
- 0.7 期间禁止新增对这些名称的依赖；内部策略选择使用私有实现。
- `#[doc(hidden)] reed::frontend` 移除 `ExecStrategy` 与 `write_atomic` 的 re-export；
  内部路径改由 `reed-io` 的原子写入口承担。
- API 快照与源码 hidden 门检查弃用标记与 re-export 删除。

## 15. 坐标、区间与哨兵（D10、F-16）

- `Pos0`、`Pos1`、`Interval0`、`Interval1` 字段私有；构造通过
  `Pos0::new(u64)`、`Pos1::new(u64)`、`Interval0::new(start, end)` 与
  `Interval1::new(start, end)`，后者拒绝逆序区间（`start > end`）。
- `Pos1(0)` 是合法的 htslib 端粒哨兵（`POS 0`），可以构造并有文档说明；
  `Pos1::to_pos0_checked()` 对 `Pos1(0)` 返回 `None`。反向的 `Pos0 -> Pos1` 由
  `From<Pos0> for Pos1`/`Pos0::to_pos1` 承担，在 `u64::MAX` 时 panic，已有
  `#[track_caller]` 与 `# Panics` 契约。0.7 不另设 `from_pos1_checked` 别名，
  checked 语义由 `Pos1::to_pos0_checked` 承担。
- 内部已证明不变量成立的路径使用显式哨兵构造器；公开路径使用 checked 构造器。
- `Mat` 字段私有，形状由类型自身校验；长度不匹配返回错误，构造器与访问器文档化。
- F-05 与 F-16 的受检构造器返回的公开错误类型为 `reed::MatShapeError` 与
  `reed::IntervalError`：两者均为 `#[non_exhaustive]`、无 `PartialEq`/`Eq`、已从
  `reed` 根导出，满足 nameability。

## 16. `LayoutId` 失效与 `CACHE_LIMIT` 轮换（F-18）

- `CACHE_LIMIT` 为 256；缓存满时轮换 generation，最多保留两代，共
  `2 * CACHE_LIMIT` 个 FORMAT 布局。
- `LayoutId` 的 `get` 返回 `Option<&Layout>`；旧 generation 句柄失效时返回 `None`，
  公开路径不使用 `unreachable!`。`LayoutId::is_current()` 提供显式检查。
- `unreachable!` 仅保留在内部已证明不变量成立的位置；新增调用点必须同时更新测试与
  文档。
- stale-handle 回归测试断言 `None`；缓存轮换语义进入本节。

## 17. BGZF 解压上限（D8）

- `inflate_block` 保持现有签名；BGZF 的 ISIZE 字段即单块解压上限（64 KiB）。
- 实现先校验 `ISIZE <= 65536`，再按声明值准备输出；空成员用零长窗口证明并校验 CRC。
- 本契约明确"无显式 `max_output` 参数，格式即上限"；三个输入源共享同一块入口与上限。
- 超过 ISIZE 的请求按 `MalformedBgzf` 拒绝，不做超限分配。

## 18. 迭代收敛与发散语义（D6、F-13）

- 0.7 采用固定迭代语义：`tsne`/`tsne_from_sq_distances`、`umap`/`umap_from_distances`、
  `nmf`、`ppca`、`Pca`、`Embedding` 保持现有返回形状，按固定迭代次数运行；发散或
  未收敛时按最终权重降级返回 `Ok`。
- `# Errors` 只列出参数、形状与 I/O 错误；固定迭代、降级返回与"不携带 `converged`
  字段"写在方法文档与本段。
- 这是对 B1 配方 3「迭代算法携带 iterations / residual / converged，发散返回 `Err`」的
  有意偏离；0.8 再评估 `TsneResult`/`UmapResult`/`NmfResult`/`PpcaResult` 结果结构。
- `StreamEig { cycles, max_residual, .. }` 可作为 0.8 的复用形态；0.7 不改其签名。

## 19. 解析上限与 `ParseLimits` 偏离（D12、R16）

- 0.7 的上限为私有 `const`：表达式嵌套 128、链式 2,000、Newick 深度 10,000、
  header 256 MiB、seam `1 << 30`。
- 0.7 不新增公开 `ParseLimits`；当前满足 R16「有上限」，未满足「可配置」。
- 本段承认该偏离；超限按稳定的 usage 或 malformed 错误拒绝，文案与测试锁定。
- 0.8 评估 `ParseLimits { max_nesting, max_chain, max_depth }` 与配置入口；届时按
  additive 或 breaking 决定记录。

## 20. 并发契约（F-15、F-19）

**`reed-distance` 的 ambient rayon 契约（F-15）**

- 直接调用已发布的距离估计器时，rayon 使用调用环境的池：默认是全局池；在
  `rayon::ThreadPool::install` 内调用时使用该 scoped 池。
- 门面 `reed` 在预算池内调用估计器；直接消费者负责自己的池约束，文档给出串行与
  池注入示例。
- 估计器按行 fan-out、按索引顺序收集、标量串行 scatter；不同池大小下结果逐位一致
  （由 `r13_estimator_results_thread_invariant` 锁定）。

**进程级 static Mutex 豁免（F-19）**

- `reed-io` 的 `LIVE_TEMPORARIES`（原子写活跃临时文件登记）与 `reed` 的 `SWEPT_DIRS`
  （spill 目录清扫）是两处进程级 `static Mutex`，作为全局锁豁免记录在案。
- 锁 poisoning 时用 `PoisonError::into_inner` 恢复，保留表内容，不静默返回空表；
  清扫路径保留可用的登记信息。
- 豁免范围是进程级临时文件生命周期；新增同类全局锁必须在本文登记并说明 poison 处理。
- 并发写多个输出仍保持逐文件原子；多文件组只承诺逐文件原子（`docs/spec/cli.md` §12）。
