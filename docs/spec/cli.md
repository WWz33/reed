# 02 CLI 规范（v14：当前有效的全部参数）

> **v14（2026-10-17）**：命令面重组——`reed stats` 拆为 QC 命令（本文件的
> §7，`--freq/--hardy/--het/--missing/--depth/--summary/--hist`）与窗口统计
> 命令 **`reed popg`**（别名 `popgen`）；新增 **`reed rename`**（§12）；
> `reed --help` 按组列出命令。窗口族 flag 从 `reed stats` 移走后在旧命令上
> 是**解析期报错 + 改写提示**（§12.3，`--max-missing` 家族同款）。0.3.x 的
> 输出逐字节不变（`gold/popgen/run_split_parity.sh` 22 case）。完整规范见
> `docs/rounds/v14/`。

> 本文把 `docs/rounds/v2/02-cli.md`（命令结构与原则）、`docs/rounds/v4/02-cli-semantics.md` 回退版（缺失阈值的精确语义与整数判定）和 2026-10-09 的三条裁决（`--geno/--mind` 保留原样；`--fst-global` 布尔开关；`--fst-pops` 作废）合成**一份当前有效的规范**，并逐条与 2026-10-09 实测的 `reed --help` 核对。
> 标 **【待实现】** 的条目是规范已定、代码未到；其余全部已实现且有测试。目录搬迁后本文即 `docs/spec/cli.md`（06-layout.md）。

---

## 0. 总原则【规】

1. **一条命令就是全部规范**。没有 `--spec`、`--conf`、TOML、JSON 输入。
2. **参数名 = 参考工具的参数名，语义也相同**。来源优先级：bcftools（I/O、区域、样本、表达式）→ plink2（群体 QC 阈值、基因型阈值、报告）→ vcftools / pixy（窗口统计）。名字相同而语义不同的参数不借用（vcftools `--minDP` 会掩掉 DP 缺失的基因型，不提供）。
3. **统计参数按科学方法命名**，帮助与日志给出发明者与文献，软件名只出现在测试里；缺失数据统一采用 Korunes & Samuk 2021（pixy）的逐位点计数法。
4. **短参数只用 bcftools 中含义相同的字母**。
5. **每个阈值参数都是一条"保留条件"**：要保证的量写下限 `≥`（`--maf/--mac/--hwe`），要抑制的量写上限 `≤`（`--max-maf/--max-mac/-Q/--geno/--mind`）。不存在"量 > X 则丢弃"的表述；CLI 路径上不做 `1−x` 换算（§4）。
6. **不为语义统一而改短名字**（2026-10-09 裁决）：`--geno/--mind` 是 plink2 的拼写，值 = 允许的缺失比例，保留；语义缺口用规范条文补（§4），不用改名补。
7. **参数在处理第一条记录之前全部校验**：标签是否声明、类型是否为数值、统计量所需群体是否存在；出错退出码 2。
8. **库 API 是类型化结构**（`FilterSpec` 等请求类型，如 `PopgenRequest`、`StatsReportRequest`），CLI 是它的文本表示，`to_args()` 可反向渲染，往返测试锁定。
9. **稳定性承诺分两层**（`docs/spec/api-contract.md`）：参数语法与输出文件格式是 CLI 契约，同一 0.x 系列内保持 byte-identical（`--version` 与时间戳单独处理）；`reed` 门面与 8 个支持包按 0.7.x lockstep 发布并遵循 semver（见 api-contract §2、§5、§8–§20）。前端（`reed-cli`）只依赖门面 `reed`，后端不打 stderr、不认识 clap、不定退出码。

---

## 1. 命令

| 命令 | 对标 | 作用 |
|---|---|---|
| `reed filter` | bcftools `view` + `filter -S .` + `+fill-tags` + `annotate -x`；plink2 的 QC 阈值 | 过滤、基因型掩码、INFO 重算，输出保真的 VCF/BCF |
| `reed stats` | plink2 `--freq/--hardy/--het/--missing`、`bcftools stats`、vcftools 报告 | **QC 报告**：逐位点/逐样本行 + 汇总 + 直方图（§7） |
| `reed popg`（别名 `popgen`） | vcftools 窗口统计、pixy、easySFS、scikit-allel | **窗口群体统计**：π/dxy/Fst/θ/Tajima/PBS/SFS/f 统计/LD 衰减（原 `reed stats` 的统计族） |
| `reed rename`（别名 `reheader`） | bcftools `reheader`、`annotate --rename-chrs/--set-id`；plink2 `--set-*-var-ids/--update-name` | **标识符编辑**：样本名/染色体名/变异 ID/header 行（§12） |
| `reed index` | `bcftools index` | CSI（默认）/ TBI |
| `reed convert` | vcf2phylip 2.9（Ortiz 2019）、vcftools `--012`、TASSEL hapmap（双向）、vcf2msa、easySFS | 转换：系统发育矩阵 / 0-1-2 矩阵 / hapmap / 参考 MSA / 投影 SFS；hapmap → VCF 反向 |
| `reed pca` | plink2 `--pca`、GCTA `--pca`、flashpca（doc_v16） | **主成分**：样本关系矩阵（GRM）的前 k 个特征对；输出 plink 兼容的 `.eigenvec`/`.eigenval`/`.pve`（§11b） |
| `reed distance` | plink `--distance`/`--make-rel`/`--genome`、plink2 `--make-king`、vcftools `--relatedness2`/`--relatedness`、bcftools `gtcheck`（doc_v17） | **个体×个体矩阵**：等位基因计数距离、IBS、GRM/协方差、KING、PI_HAT、Manichaikul φ、Yang Ajk、不一致度（§11c） |

**分组 help（v14 §1）**：`reed --help` 按 Filtering / Statistics / Transform /
File Operations / Miscellaneous 五组列出命令；命令路径本身不变（扁平）。
分组清单是 `cli/mod.rs` 的 `GROUPS` 常量，唯一事实源，守卫测试断言每个
`Command` 变体恰好入一组。

`reed qc` 是 doc_v3 C4 留下的**隐藏且已弃用**的子命令（`cli.rs:49`），`--help` 不列出；v5 路线 X1 删除（03 §4 C-2）。

---

## 2. 通用参数（实测 `--help` 核对）

| 参数 | 含义 | 命令 |
|---|---|---|
| `<INPUT>` / `-` | 输入 VCF / VCF.gz / BCF；`-` = stdin（`index` 只接受文件，索引需要可定位输入）。**sites-only（8 列，`bcftools view -G` 形态）合法**：filter/index/stats/rename 照常工作，输出保持 8 列；**行尾多余的空样本列**按 htslib 语义忽略（非空额外列仍是 malformed） | 三者 |
| `-o, --output FILE\|PREFIX` | filter：输出文件（缺省 stdout），格式来自 `-O` 或扩展名；stats：输出前缀；index：索引路径。别名 `--out` | 三者 |
| `-O, --output-type v\|z\|b\|u[0-9]` | 输出类型与压缩级别（`-Oz6`、`-Ob1`） | filter |
| `-W, --write-index[=csi\|tbi]` | 边写边建索引；**不给则不写**（bcftools 语义；W1 修正了"默认写"的缺陷）。索引只在 BGZF 输出且给了 `-o FILE` 时才有意义：其余形态是用法错（doc_v21 D2） | filter、rename |
| `--threads INT` | worker 线程数，默认全部核。**上限 1024**（doc_v26 V26-03）：0 与超过 1024 的值都是用法错（exit 2），错误信息给出上限。上限存在的理由是派生容量（ticket 窗口 `2×workers`、abort 通道 `threads+4`、reorder ring）随线程数增长，无界值会请求不现实的资源；1024 远高于任何受支持的部署（参照机 56 核 / 348 样本） | 三者（全部子命令同一域） |
| `--memory MB` | 在途内存预算（MiB），默认物理内存一半 | filter / stats |
| `--tmp-dir DIR` | 临时目录（多遍运行的 stdin 溢写）；**filter 使用**，stats 保留接受但不使用（报告单遍读取；doc_v15 D15-23） | filter；stats（接受不使用） |
| `--verbosity 0..3` | 0 静默；1 摘要（默认）；2 阶段计时；3 调试（`RUST_LOG`，默认 debug）；>3 报错 | 三者 |
| `--no-version` | 不写任何 `##reed_*` provenance 行 | filter |
| `--no-command` | 只省略 `##reed_command`（argv 含机器路径）；正文不受影响 | filter |
| `--report FILE` | JSON 报告（漏斗、样本规则、计数器） | filter |
| `--timing FILE` | 分阶段计时（open/pass0/mid/pass1、reader/reduce/chain_wait/worker_busy、在途峰值） | filter |
| `-h/--help`、`-V/--version` | — | — |

长度参数接受 `100000`、`100k`、`100kb`、`1M`、`1Mb`。

**与 `--help` 的差异登记**：stats 的 `--tmp-dir` 帮助仍写 "report runs that read twice"，W2 之后报告只读一遍，文本过期（01 F5-6）。

---

## 3. 过滤参数（`reed filter` 全部；`reed stats` 除 INFO 更新与 `--mind` 外全部，用于边过滤边统计）

### 3.1 样本级

| 参数 | 语义 | 来源 |
|---|---|---|
| `-s/--samples [^]LIST`、`-S/--samples-file FILE`、`--keep FILE`、`--remove FILE` | 静态子集；`^` 排除；`--force-samples` 时名单里不存在的样本只警告 | bcftools / plink2 |
| `--mind X`（仅 filter） | 保留样本缺失率 ≤ X 的样本；缺失率 = 缺失等位 / 2L，L = 通过掩码前位点规则的记录数，在掩码之后统计（§4.2） | plink2 |

静态子集与 `--mind` 的关系按 plink2：先静态子集，再动态规则。`reed stats` 不提供 `--mind`（需要多遍），给了就报错并提示先 `reed filter --mind X`。

### 3.2 位点级（掩码前）

| 参数 | 语义 | 来源 |
|---|---|---|
| `-v/--types LIST`、`-V/--exclude-types LIST` | `snps,mnps,indels,other,ref` | bcftools |
| `--snps-only[=just-acgt]` | 只保留 SNP；`just-acgt` 限制 ALT ∈ {A,C,G,T} | plink2 |
| `-m/--min-alleles INT`、`-M/--max-alleles INT` | REF+ALT 等位数上下限；`ALT='.'` 计 0 个 ALT（`-M 1` = 只留不变位点，与 bcftools 一致；doc_v12 N9） | bcftools |
| `-f/--apply-filters LIST` | FILTER 属于列表 | bcftools |
| `-i/--include EXPR`、`-e/--exclude EXPR` | bcftools 表达式子集（§5），可重复，按命令行顺序 | bcftools |
| `-q/--min-af FLOAT`、`-Q/--max-af FLOAT` | 非参考等位频率下限/上限；**INFO 有 AC 与 AN 且样本集未变时取 INFO 值**（bcftools 语义，取到时打印"陈旧 INFO"警告），一旦静态子集/掩码/`--mind`/`--set-gts .` 改变了 cohort，改按（子集/掩码后的）基因型重算——bcftools 同款门（`vcfview.c:341-350`、`filter.c:1471`；doc_v12 N5）；阈值按 bcftools 量化为 f32。求值顺序：`-i/-e` 先于 `-q/-Q`（bcftools `vcfview.c:322` 的 `filter_test` 先于 `:418` 的频率块），被表达式排除的记录不参与 `-q/-Q`，其畸形 AC/AN 也不会终止整轮 | bcftools |

`-q/-Q` 的 `:nref/:alt1/:minor/:major/:nonmajor` 后缀 **【待实现】**（现只有 nref 一种，07 路线 X6）。

### 3.3 基因型掩码

| 参数 | 语义 | 来源 |
|---|---|---|
| `--min-dp A` / `--max-dp B` | 深度 `∉ [A, B]` 的基因型置 `./.`；**深度缺失不掩码**。深度 = 该记录的 `FMT/DP`；记录 FORMAT 没有 DP 键时取该样本 `FMT/AD` 之和（bcftools `calc_sample_depth` 口径，兼容 `GT:PL:AD` 的 BSA-seq/GATK-lite callset；DP 键存在但该样本值为 `.` 时不回退）。别名 `--vcf-min-dp/--vcf-max-dp` | plink2（AD 回退为 reed 扩展） |
| `--min-gq G` | `FMT/GQ < G` 置缺失；GQ 缺失不掩码。别名 `--vcf-min-gq` | plink2 |
| `--set-gts .` + `-i/-e 'FMT/…'` | 与 `bcftools filter -S . -e EXPR` 相同；只接受 `.` | bcftools |
| `--ploidy require-diploid\|allow-haploid` | 基因型倍性策略：默认 `require-diploid` 拒绝单倍体/多倍体调用；`allow-haploid` 把单倍体记为半调用（mtDNA、雄性 X、单倍体生物）。这是 spec `policy.ploidy` 的 CLI 入口（doc_v22） | reed 扩展 |

整数字段（`DP`/`AD`/`GQ` 与通用 `FMT/<Integer>`）按 VCF Integer 语法解析
（可选 `+`/`-`，doc_v22 V22-R2-5）。列以 `u32` 存储，htslib 的 `int32`
域之外的值按 missing 处理；负数受限于无符号列，同样记为 missing（有符号
列留后续轮）。`AD` 求和用 `u64` 累加并钳到 missing 哨兵前一位，不会溢出成
缺失（V22-R2-2）。

### 3.4 位点级（掩码后，按基因型重算）

| 参数 | 保留条件 | 分子 / 分母 |
|---|---|---|
| `--geno X` | 位点缺失率 ≤ X（§4.1 精确式） | 缺失等位 / 2N |
| `--maf X` / `--max-maf X` | `min(ac, an−ac)/an ≥ X` / `≤ X` | 次等位 / 已调用等位 |
| `--mac C` / `--max-mac C` | `min(ac, an−ac) ≥ C` / `≤ C` | 次等位计数 |
| `--hwe P [midp]` | HWE 检验 `p ≥ P`。默认是 Wigginton 精确检验；第二个 token `midp` 使用 mid-p 值（精确 p 减去观测构型概率的一半）。第二个 token 若不是 `midp` 报用法错 | 双等位位点 |
| **`--indep-pairwise W[kb] [S] R2`**（裁决 2026-10-10） | LD 剪枝：按 plink2 的算法选出保留位点，**本命令直接输出剪枝后的 VCF/BCF**（位点清单形式的产物不在本轮范围内）。`W` 裸数字=位点个数、`S` 也是位点个数；`W` 带长度后缀=区间（此时 `S` 必须为 1，`50kb 5 0.2` 报用法错） | 掩码后的基因型；r² 只取两位点都已调用的样本（05 §3.4） |

`-q/-Q` 与 `--maf` 的区别写在 `--help`：前者"非参考等位频率、优先用 INFO"，后者"次等位频率、总是按基因型重算"。

**LD 剪枝不照搬 plink 的两段式**（用户裁决 2026-10-10："不喜欢 prune.in / prune.out 两段式命令，但第一步选位点我需要"）：

- `reed filter in.vcf.gz --indep-pairwise 50 5 0.2 -Oz -o pruned.vcf.gz` 一条命令完成"选位点 + 提取"；plink2 要 `--indep-pairwise` 再 `--extract plink.prune.in` 两次运行。
- 单独的位点清单（plink 的 `.prune.in`/`.prune.out` 两段式）**不在本轮范围**：要喂给 plink2 时从剪枝后的 VCF 取 ID（`bcftools query -f '%ID\n'`）。
- `--indep-pairwise` 是 `filter` 的位点规则；统计侧只在剪枝后的输出上做（`reed filter … | reed popg …`）。
- 反向（拿别处产出的 ID 清单筛位点）是 `--extract FILE`（plink2 拼写），与 `--sites-file`（位置清单）一起归 X6。
- 它是**有顺序依赖的全局位点规则**，走两遍 / sketch 策略（pass0 按 contig 算保留位图，pass1 发射）；漏斗 id `after_mask.ld_prune`。算法、窗口语义、缺失处理、对拍门见 05 §3.4。

### 3.5 INFO 更新（仅 `reed filter`）

| 参数 | 语义 |
|---|---|
| 默认 | 样本被静态子集或 `--mind` 剔除时按 bcftools view 规则更新 `INFO/AC`、`INFO/AN`；只做掩码时不更新（与 `bcftools filter -S .` 一致） |
| `-I, --no-update` | 不更新 |
| `-x, --remove-info LIST` | 删除 INFO 标签；**默认清单**为 gold 管线的陈旧标签 `AC,AN,AF,MLEAC,MLEAF,ExcessHet,InbreedingCoeff,DP`（v2 02 §3.5），`-x ''` 保留全部 |
| `--fill-tags LIST` | 重算并写入 **AC、AN、NS、MAF、HWE**（大小写不敏感，定义同 `bcftools +fill-tags`）；未知标签报 usage 错误并列出支持集（bcftools 同款，`plugins/fill-tags.c:530-535`；doc_v12 N10）。AF/F_MISSING **【待实现】**。**多等位不做**（裁决 2026-10-10）：默认门 `-M 2` 已剔除；显式放开多等位又要求重算时报错，不静默写错（05 §4 存档） |

---

## 4. 缺失阈值的精确定义与整数判定【规】

记 `N` = 保留的样本数；`L` = 参与样本缺失计算的位点数（头部存活记录）；`an` = 位点上已调用等位数（半调用计 1，全调用计 2）；`called_s` = 样本 s 在 L 个位点上的已调用等位数。阈值 `X` 解析后量化为有理数 `q/10^9`（`reed_filter::spec::MissingRate`），比较全程 u128 整数，**没有浮点，没有 `1−x`**。

### 4.1 位点级 `--geno X`
保留 iff `(2N − an) · 10^9 ≤ q · 2N`。等价写法 `an ≥ (1−X)·2N`。**按等位计**（vcftools `--max-missing` 的定义），半调用贡献 1；plink2 按基因型计，两者只在有半调用时不同（本数据 0 个半调用）。阶段：掩码之后、`--maf/--mac/--hwe` 之前。

### 4.2 样本级 `--mind X`
保留 iff `(2L − called_s) · 10^9 ≤ q · 2L`。静态子集之后、掩码之后统计；`L` = 通过 `-v/-V/-m/-M/-f/--snps-only` 与不依赖基因型的 `-i/-e` 的记录数；在位点级阈值之前生效。需要一遍全局归约（pass0 / sketch）。

### 4.3 与参照物的等价性
vcftools 保留 iff `an/(2N) ≥ 1−X`（浮点）；plink2 丢弃 iff `missing > ⌊X·N·(1+ε)⌋`。对整数 `N` 与实数 `a` 有 `N − ⌈a⌉ = ⌊N − a⌋`，所以三者在 `X·2N` 恰为整数时同时取等号。已锁定的门：`e2e_missing_boundary`（N=10/7、含/不含半调用、重复小数边界 0.1428572 等）与 plink2 `--geno X`、vcftools `--max-missing (1−X)` 逐位点一致；子集 `--min-dp 5 --min-gq 20 --geno 0.1` → 263,420、`--geno 0.2` → 381,672（三家相同）。

### 4.4 撤回的拼写
`--max-missing X`、`--max-missing-sample X` 解析期报错并给**精确十进制**换算（`0.9` → `--geno 0.1`）；`--max-missing-count C` 报错并说明本族只有两个参数（计数上限写作 `C/2N`）。退出码 2，无静默别名。

### 4.5 漏斗 id 与报告
`after_mask.missing`（`--geno`）、`sample.mind`（`--mind`）。样本级规则不是 `funnel` 元素，而是报告里的 `sample_rule: {rule: "sample.mind", threshold: "X", n_dropped}`（已登记的形态）。

---

## 5. 表达式（`-i/-e`）

语法语义同 bcftools 手册 EXPRESSIONS，reed 实现其子集，超出子集报 "not supported yet"，不用另一种语义执行：

- 支持：`QUAL FILTER ID CHROM POS TYPE`、`INFO/TAG` 与裸名 `TAG`（裸名先查 INFO）、`FMT/TAG`、`N_ALT N_SAMPLES AC AN AF MAC MAF N_MISSING F_MISSING`；比较 `== = != < <= > >=`、正则 `~ !~`；逻辑 `&& || & |`（对 FORMAT 的含义照 bcftools 区分）、`!`、括号；缺失值 `"."`；负数字面量（`-12.5`，对应 bcftools `filter.c:3902` 的一元负号，无前导 `+`——bcftools 将其词法化为加法运算符，`filter.c:332`；标识符内的 `-` 不受影响，reed 无算术故 `A - B` 仍是错误）。
- 未支持：`FMT/` 下标 `[0]/[*]`、通用正则、函数（`MAX/MIN/AVG/…`）。
- `AC/AN/AF/MAC/MAF`：INFO 中存在时取 INFO 值，否则按基因型。检测到表达式使用了 INFO 中已存在的 AC/AN 时打印"陈旧 INFO"警告，提示改用 `--maf/--mac` 或先 `-x INFO/AC,INFO/AN`。
- **两种拼写读不同的队列**（与 bcftools 的求值顺序一致）：`INFO/TAG` 是纯 INFO 读取，在**样本子集之前**求值（bcftools `vcfview.c:322` 的 `filter_test` 先于 `:341` 的 `bcf_subset`），所以 `-s S1 -i 'INFO/AC>1'` 看的是输入队列的 AC；裸名 `AC` 在 INFO 缺失时回退基因型计数，因此需要解码结果，在**掩码/子集之后**求值。两条路径的差异是 bcftools 本身的行为，不是 reed 的分歧（doc_v25 复核 2026-11-05）。
- **与缺失值比较按 bcftools 的算符表**（`filter.c:4449-4455` 的
  `missing_logic`）：

  | 算符 | 一侧缺失 | 两侧都缺失 |
  |---|---|---|
  | `==` | 假 | **真** |
  | `!=` | **真** | **真** |
  | `<` `<=` `>` `>=` | 假 | 假 |

  即 `-i 'DP!=3'` 保留 `DP` 为 `.` 或缺失的记录（bcftools 实测一致，
  doc_v23 V23-59）。field 规则（JSON `on_missing`）的 `pass` 表示同一张
  表；`fail` 是显式覆盖（一律丢弃）。
- **`AN = 0`（位点全部缺失）时 `AF`/`MAF` 为 NaN，按 IEEE 比较**：`AF!=0`/`MAF!=0`
  为真，`AF==0`/`AF<1`/`AF>0` 为假。这与 bcftools 在同一输入上的逐记录结果一致
  （doc_v23 V23-50 实测），因此不改成 missing：NaN 是**计算值**，走上面的算符
  表（`!=` 为真），不是字面量缺失。
- 引用基因型量的表达式（`N_MISSING`、`F_MISSING`，以及裸名 `AC/AN/…`）在掩码之后求值；显式 `INFO/` 读取不受此限（见上条）。
- **Flag 按存在性读写**：`DB=1`/`DB=0` 测 flag 的存在/缺失（`doc/bcftools.txt:4067`），`DB!=0` 等价 `DB=1`；`DB` 单独出现不是合法表达式（bcftools 对单个裸 token 恒假，reed 在编译期报错而不是静默丢弃所有记录；doc_v12 N6）。
- **多值 INFO 按任一元素比较**：`Number=A/R/G/.` 或 `Count(n>1)` 的标签逐对比较，任一对满足即真（bcftools `CMP_VECTORS`）；`Number=1` 却给了多个值时按 missing 处理（规范外输入，01-review §2.5-B5）。
- **数值解析**：按 header 声明类型选择文法（Integer 严格十进制含可选 `+`/`-`，Float 为规范正则文法）；解析失败即 missing，不做字节序比较（doc_v12 N13）。
- **区域与 contig 名**：解析时先整串匹配 header 的 contig 词表（`HLA-A*01:01` 是一个名字），否则按**最后一个**合法区间切分（`HLA-A*01:01:10-20`）；含 `:` 但既不是已声明 contig、也没有合法区间时报错。`-r/-R` 指向未声明 contig 是错误（索引无法 seek），`-t/-T` 保持静默空选择（与 bcftools targets 一致，便于跨文件复用区域列表）。doc_v24 V24-04。

**与 htslib 的有意分歧**（doc_v12 §2.5-B，永久保留，只登记不改）：

| 形态 | htslib | reed | 理由 |
|---|---|---|---|
| `-Ov`/`-Oz` 的 INFO 文本 | 归一化（`+5`→`5`） | 逐字节保真 | §6.7 的编辑原语设计；保真严格强于归一化 |
| `Σac > an`（AC/AN 自相矛盾） | `exit(1)` 退出（`bcf_calc_ac`：`[E::bcf_calc_ac] Incorrect AN/AC counts`） | 同 htslib：`-q/-Q` 读到该记录时报运行错误、`exit(1)`；它只对被 `-i/-e` 保留的记录生效（`-e 'QUAL<5'` 排除它时整轮照常） | 静默回退基因型会让同一文件给出与 oracle 不同的结果（doc_v25 复核 2026-11-05；旧行为是"丢该位点继续"） |
| `5.0`/`1e3`/`0x10`/`5abc`（Integer 标签） | 前缀解析（5 / 1 / 0 / 5） | missing | htslib 的前缀解析自身不自洽（`0x10` 在 Float 得 16）；严格拒绝更可预测 |
| ` 5`/`5 `（数值） | Integer 不容忍、Float 容忍 | 不 trim，missing | 数值文法（§1.3）无空白；htslib 两类型不一致 |
| `Number=1` 却给多值 | 标量读作 0（`vcf.c:4286` 的实现细节） | missing | 不把 htslib 的偶然行为固化成契约（02 §6.2b） |
| `-q/-Q` 阈值的 f32 量化 | C 的 `float` 存储（无意） | 刻意复现 `sscanf("%f")` | 已对齐，防止未来改成 f64 破坏边界案例 |
| 同族区域参数重复（`-r`+`-R`、多次 `-t`/`-T`） | 后写覆盖，且 `is_file` 不复位（`-R f -r chr1` 把 `chr1` 当文件名） | **并集**，与顺序无关 | bcftools 的单槽位是实现瑕疵，顺序相关的静默丢数据不固化成契约（doc_v23 V23-60） |
| `-r/-R` 与 `-t/-T` 同时给出 | 交集 | 交集（一致） | 两个独立谓词 AND（doc_v23 V23-61） |

---

## 6. `reed filter` 的求值顺序与 header

| 步 | 内容 |
|---|---|
| 1 | `-s/-S/--keep/--remove`、`-r/-R/-t/-T` |
| 2 | 载入期位点过滤：`-v/-V/--snps-only/-m/-M/-f` |
| 3 | 不依赖基因型的 `-i/-e` |
| 4 | 掩码：`--min-dp/--max-dp/--min-gq`、`--set-gts .` + `FMT/` 表达式 |
| 5 | `--mind` |
| 6 | `--geno`、`--hwe`、`--maf/--max-maf/--mac/--max-mac`、依赖基因型的 `-i/-e` |
| 6b | `--indep-pairwise`：有顺序依赖的全局位点规则，只看通过第 1–6 步的位点与掩码后的基因型（plink2 的顺序：`--mind/--geno/--maf` 之后）；pass0 算保留位图，pass1 发射 |
| 7 | INFO 更新：`-x` → AC/AN 自动更新 → `--fill-tags` |
| 8 | 输出 |

顺序只影响漏斗计数，不影响结果；唯一影响结果的是"`--mind` 在掩码之后"。

header：`##reed_version`、`##reed_filterCommand=<to_args() 规范化命令>; Date=…`、`##reed_command=<原样 argv>`（`--no-command` 省略；`--no-version` 省略全部）。正文确定，header 含环境信息。

三种策略（single_pass / two_pass_reparse / sketch_then_emit）输出逐字节相同；VCF 与 BCF 输入、`-Oz` 与 `-Ob` 输出正文相同（测试锁定）。

---

## 7. `reed stats`（QC 报告）

> v14：本节的窗口参数、群体族与统计族已搬到 `reed popg`（下一节）；`stats`
> 只保留 QC 报告族、共享选择参数与 `--hist`。

```
reed stats [通用] [选择参数] --freq/--hardy/--het/--missing/--depth/--summary/--hist -o PREFIX <INPUT|->
```

### 7.1 原则
统计参数只写方法；缺失数据按 pixy 逐位点计数；不变位点默认要求在文件里（pixy 的检查），只有变异位点时用 `--variant-only` 声明；窗口从 1 开始。无缺失数据时与 vcftools / scikit-allel / pixy 逐位一致。

### 7.2 统计参数

| 参数 | 统计量 | 方法 | 状态 |
|---|---|---|---|
| `--pi` | π | Nei & Li 1979；缺失：Korunes & Samuk 2021 | 已对拍 pixy（4.8e-14） |
| `--dxy` | dxy | Nei 1987；同上 | 已对拍 |
| `--theta` | Watterson θ | Watterson 1975；逐位点 n | 已对拍 |
| `--tajima-d` | Tajima's D | Tajima 1989；方差按窗口平均调用数算一次（pixy） | 已对拍 |
| `--fst [wc84\|hudson]` | 成对 Fst，所有群体对；默认 `wc84` | Weir & Cockerham 1984；Hudson 1992 / Bhatia 2013 | 已对拍 |
| **`--fst-global`** | 布尔开关：三个群体以上时算**合并**的 r 群体 WC84（一个值），而非成对；默认成对 | Weir & Cockerham 1984（r 群体） | 已实现（`e2e_fst_global.rs`；05 §3.2） |
| `--pbs A,B,C [--pbs-normed]` | PBS，A 为焦点群体；**可重复**。单三元组写 `PREFIX_pbs.txt`；多三元组时**每三元组一份文件** `PREFIX_pbs.<A>-<B>-<C>.txt`（组名中 `[A-Za-z0-9_.-]` 以外的字符记为 `_`，重名追加 `-2`/`-3`；doc_v15 D15-8），每份表头各指自己的三元组 | Yi et al. 2010；PBSn1：Malaspinas 2016 | 已对拍 allel |
| `--sfs [folded] --proj N[,N…]` | 投影 SFS：每群体一维；两群体起另写每对联合（二维）谱 | Marth 2004；Gutenkunst 2009 | 已对拍 easySFS（`run_easysfs.sh`，含二维联合谱） |
| `--freq` / `--hardy` / `--het` / `--missing` | 逐位点频率 / HWE 与杂合度 / 个体 F / 缺失率 | Wigginton 2005；Graffelman 2013 | 已对拍 plink2 |
| `--depth` | 逐样本、逐位点平均深度；深度列同 `--min-dp`（`FMT/DP`，记录无 DP 键时用 `FMT/AD` 之和） | — | 已对拍 vcftools（AD 回退为 reed 扩展） |
| `--summary` | bcftools stats 格式 QC 汇总；样本级 DP/PSC 深度用 `calc_sample_depth` 口径（`FMT/DP`，记录无 DP 键时用 `FMT/AD` 之和，且只计深度 > 0） | `vcfstats.c` | 已对拍（含只带 `GT:PL:AD` 的 callset） |
| **`--f2/--f3/--f4/--dstat/--f4-ratio`**、**`--ld-decay [MAX_BP]` / `--ld-pairs`** | f 统计（block jackknife）、LD 衰减 | Patterson 2012；Purcell 2007 | f 统计 X4.3 已落地；LD 衰减见 05 §3.4.2。`--indep-pairwise` **不是** stats 独有的统计量，它是 §3.4 的过滤规则，stats 里的含义是"只在剪枝后位点上统计" |

`--fst-global` 的规则：没有 `--fst` 时报错；与 `hudson` 组合报错（Hudson 没有 r 群体形式）；两个群体时值等于成对 wc84，只提示不报错；输出单独的 `PREFIX_fst_global.txt`。`--fst-pops` **作废**（doc_v2 02 §5.2 那一行由本表取代）。

### 7.3 群体、窗口与声明

| 参数 | 语义 | 状态 |
|---|---|---|
| `--pop FILE`（别名 `--populations`） | `sample<TAB>population`，无表头；缺失样本默认报错（pixy），`--force-samples` 改为跳过 | 已实现 |
| `--window SIZE`、`--step SIZE` | 窗口与步长（默认等于窗口）；网格 `[1,w]`、`[1+s,w+s]`… | 已实现 |
| `--levels window,contig,genome` | 输出层级，默认 window | 已实现 |
| `--skip-empty` | 不输出没有位点落入的窗口（默认输出并写 `NA`） | 已实现 |
| `--contig-lengths FILE` | header 缺 `##contig` 长度时补充（`.fai` 两列）；缺失即报错，不编造 | 已实现 |
| `--variant-only` | 声明只有变异位点：窗口内未出现的位置视为单态且全部调用，计入 π/dxy/θ 分母。`|S|` 按 pixy：π/θ 为该群体有调用的位点数，dxy 为两组均有调用的交集；全缺失与多等位记录不占 `|S|`。contig/genome 分母取声明长度或 BED 区间并集，不随 `--step` 改变（`denom_bp`） | 已实现（== vcftools `--window-pi`；doc_v27 V27-11/12/13） |
| `--bypass-invariant-check` | 不含不变位点也不声明时强行只统计出现的位点（高估 π/dxy，警告） | 已实现 |
| `--bed-file BED`、`--sites-file FILE` | BED3（0-based 半开）给定窗口，区间可重叠、各自成窗；`CHROM<TAB>POS`（1-based）只统计列出的位点；`--bed-file` 与 `--window/--step` 互斥 | 已实现（BED 与 pixy `--bed_file` 逐列对拍，`gold/popgen/run_pixy_bed.sh`） |
| `-M/--max-alleles`（popg） | 本项目不支持多等位：默认在统计前剔除并计数，`-M 2` 与默认等价；`-M > 2` 是 usage 错误（exit 2）。多等位不占 `|S|`，窗口 stderr 与 `.log` 报 `multiallelic skipped` | 已实现（doc_v27 V27-39；`stats` QC 的 collapsed-ALT 语义不变） |
| `-r/-R`、`-t/-T`、`--sites-file` 的组合 | **三族独立，记录级判定 = `(在 -r/-R 内) AND (在 -t/-T include 内) AND NOT exclude AND (在 --sites-file 内)`**；同一族内重复给出仍并集（V23-60），空族不加约束；只有一族时退化为该族自身语义 | 已实现（`reed_filter::spec::region::SiteSelector`；`popg` 窗口/裸路由与 `stats --freq` 共用）。doc_v27 V27-14/V27-15：三族曾共用同一列表而全部变成并集——`-r chr1:201-400 -t chr1:1-60` 曾统计 2 条，而 `reed filter`/`bcftools view` 是 0 条 |

### 7.4 输出（`-o PREFIX`；坐标 1-based 闭区间；缺失写 `NA`）

`no_sites` 与 `no_snps` 采用 pixy 口径：π/θ 的 `no_sites` 是该群体有调用的位点数，
dxy 是两群体交集；Fst/PBS 的 `no_snps` 只数变异位点。Hudson Fst 在任一群体 `n < 2`
时从分子分母同时剔除该位点（不是只剔除分子）。
`--variant-only` 的空窗口输出 0（absent 位置视为单态），而不是 NA；Require/Bypass 的空窗仍写 NA。
`.log` 的 `methods` 按实际请求写 π/dxy/θ/Tajima/Fst/PBS/SFS/f 统计/LD，不再固定写 π/dxy；
裸 SFS/LD 也写 `.log`，并记录 `sfs sites absorbed` 与 `sfs skipped (m < n)`（doc_v27 V27-26）。

未显式指定统计开关的裸 `popg` 路由写单个宽 TSV（`-o` 是文件路径），不是 PREFIX。
其 π/dxy 的 `.pair` 列是完整可比配对估计；`.bp` 列是 `Σ_i(diffs_i/comps_i) / L` 的物理 bp 量，
variant-only 未出现位置贡献 0 给分子、贡献 L 给分母，不额外补配对数。`theta_w.total` 是 `θ_raw`，
`theta_w.bp` 是 `θ_raw/L`；窗口文件的 `avg_watterson_theta` 仍是 `θ_raw/no_sites`。
裸 pair 列与窗口 avg 在 variant-only 下相等，裸 bp 与 pair 在部分无缺失夹具中可能恰好相等，
但不表示它们是同一个定义（doc_v27 V27-38）。

| 统计 | 文件 | 列（实测 writer） |
|---|---|---|
| π | `PREFIX_pi.txt` | `pop chromosome window_pos_1 window_pos_2 avg_pi no_sites count_diffs count_comparisons count_missing` |
| dxy | `PREFIX_dxy.txt` | `pop1 pop2 chromosome window_pos_1 window_pos_2 avg_dxy no_sites count_diffs count_comparisons count_missing` |
| Fst | `PREFIX_fst.txt` | `pop1 pop2 chromosome window_pos_1 window_pos_2 avg_wc_fst\|avg_hudson_fst no_snps`（列名取 pixy 的拼写 `avg_wc_fst`，使下游 pixy 脚本可直接用） |
| Fst global | `PREFIX_fst_global.txt` | `pops chromosome window_pos_1 window_pos_2 avg_wc_fst no_snps` |
| θ | `PREFIX_watterson_theta.txt` | `pop chromosome window_pos_1 window_pos_2 avg_watterson_theta no_sites raw_watterson_theta no_var_sites weighted_no_sites` |
| Tajima's D | `PREFIX_tajima_d.txt` | `pop chromosome window_pos_1 window_pos_2 tajima_d no_sites raw_pi raw_watterson_theta tajima_d_stdev` |
| PBS | `PREFIX_pbs.txt`（多 `--pbs` 时每三元组一份 `PREFIX_pbs.<A>-<B>-<C>.txt`） | `pop1 pop2 pop3 chromosome window_pos_1 window_pos_2 pbs no_snps fst_12 fst_13 fst_23` |
| SFS | `PREFIX_sfs/dadi/<pop>-<n>.sfs`、`PREFIX_sfs/fastsimcoal2/<pop>_MAFpop0.obs`；联合（二维，每对一份）：`PREFIX_sfs/dadi/<A>-<B>.sfs`、`PREFIX_sfs/fastsimcoal2/<prefix>_jointMAFpop<idxB>_<idxA>.obs` | dadi / fastsimcoal2 标准格式，含 mask 行（easySFS 实测布局） |
| freq / hardy / het / missing | `PREFIX.afreq .hardy .het .smiss .vmiss`；`--pop` 时另写 `.afreq.pop`/`.vmiss.pop`（每群体一行，§12.2） | plink2 列布局 |
| depth | `PREFIX.idepth`、`PREFIX.ldepth.mean` | vcftools 列布局 |
| summary | `PREFIX.stats` | bcftools stats 文本 |
| f 统计 / LD | `PREFIX.fstats`、`PREFIX.ld.decay`、`PREFIX.ld`（`--ld-pairs`，需与 `--ld-decay` 同给） | 05 §3.3–3.4。剪枝只输出剪枝后的 VCF/BCF（`filter --indep-pairwise`），单独的位点清单（plink 的 `.prune.in/.out`）不在本轮范围内 |
| 日志 | `popg` 的窗口模式写 `PREFIX.log`；`stats` 的 QC 报告不写日志（0.3.x 同） | 命令、版本、每个统计量的方法与文献、过滤漏斗、计数器 |

### 7.5 例子

```bash
reed popg allsites.vcf.gz --pop pops.txt --pi --dxy --fst --tajima-d --window 10k -o out --threads 56
reed popg clean.vcf.gz --pop pops.txt --variant-only --pi --fst --fst-global --window 100k --step 50k -o out
reed stats clean.vcf.gz --freq --hardy --het --missing --depth --summary -o qc
reed stats clean.vcf.gz --pop pops.txt --freq --missing --singletons -o qc   # 另写 .afreq.pop/.vmiss.pop，singletons 加 POP 列
reed popg clean.vcf.gz --pop pops.txt --variant-only --min-dp 5 --min-gq 20 --geno 0.1 --maf 0.05 --pi --window 100k -o out
reed popg clean.vcf.gz --pop pops.txt --sfs --proj 20,20 -o out
```

---

## 8. `reed index`

`reed index [-c|-t] [-o FILE] [-f] [--threads N] <FILE>`；默认 CSI，`-t` TBI；stdin 明确拒绝（"needs a seekable file"）。输出与 bcftools 的索引在 `bcftools view -r` 下逐字节等价（测试锁定）。

---

## 8b. `reed convert`（doc_v13）

转换命令：一次读入，多目标输出（同一 worker 池，输出与线程数无关）。至少给一个转换目标，否则 usage 错。

| 参数 | 语义 | 来源 |
|---|---|---|
| `--sfs [folded] --proj N[,N…] --sfs-int --pop FILE` | 投影 SFS：与 `reed popg --sfs` **逐字节等价**（同前缀同输入下 `diff -r` 为空）；`--pop` 缺省全体一组 | easySFS |
| `--phylip` / `--fasta` / `--nexus` | 核苷酸矩阵（relaxed PHYLIP 布局 / FASTA / NEXUS）；三格式共享一份列模型，**`--phylip` 是 opt-in**（与 vcf2phylip 默认写相反，B13-1） | vcf2phylip |
| `--nexus-binary` | 二元 NEXUS（SNAPP；仅双等位、二倍体 GT 参与，其余 `?`） | vcf2phylip |
| `--outgroup NAME` | 该样本写在每个矩阵第一行；不在（子集后的）样本集 → usage 错（B13-4） | vcf2phylip |
| `--min-samples-locus N` | 位点门：有 GT 的**样本**数下限（phylo 默认 4，超样本数自动截断；`--012`/`--hapmap` 只在显式给出时应用） | vcf2phylip |
| `--resolve-iupac` | 杂合随机拆解为单字母；**确定性**（seed 0，threads {1,4} 输出相同），与 vcf2phylip 的每次不同有意分歧（B13-3） | vcf2phylip |
| `--write-used-sites` | 写 `PREFIX.used_sites.tsv`（仅核苷酸流接受的位点） | vcf2phylip |
| `--012` | `PREFIX.012`（每样本一行 `<原header下标>\t0/1/2/-1`）、`PREFIX.012.pos`、`PREFIX.012.indv`；双等位门（`>2` 等位跳过），**半调用与 haploid 写 `-1`**（vcftools 写 1，B13-8）；多倍体格保持 `-1`，同时警告一次并计入 `polyploid`（v29 D29-06） | vcftools |
| `--hapmap` | `PREFIX.hmp.txt`：11 固定列 + 样本列；`alleles` 是 REF/ALT **声明集**（TASSEL 写观察集，B13-5）；格取 TASSEL 读侧字母表（A/C/G/T/R/Y/S/W/K/M/N/-，其余 → `N`） | TASSEL |
| `--msa --reference FASTA [--region CHR:B-E] [--flank N] [--collapse-suffix STR]` | 参考驱动的全位点 MSA：每 contig/区域一个 `PREFIX_<contig>[_<s>-<e>].fasta`，无记录处写 REF；**默认参考坐标对齐**：`POS + len(REF)` 消耗参考列，块宽 `max(len(REF), len(ALT...))`，插入只加 gap 列；REF 与 FASTA 大小写不敏感比较，越界/不一致/重复 contig 报错，非安全 contig 名百分号编码（v29 D29-01/V29-07/V29-08）；样本名默认不折叠（B13-7） | vcf2msa |
| `--vcf [-O v\|z[level]] [--no-version] [--no-command] [-o FILE]` | **反向转换**：输入是 hapmap（`.hmp.txt`），输出 VCF。与每个 VCF 输入目标互斥（门规则 6），不接受 `-s/-S/--keep/--remove`。`chrom`/`pos`/`rs#`/`alleles` 直抄（`ID` = `rs#`，REF/ALT 按声明顺序，B13-11）；格按 IUPAC 反查展开为 GT（`R`→`0/1` 等），仅 `N`/`?` 是缺失（`./.`）；双字母半缺失保留缺失 slot（`AN`→`0/.`、`NG`→`1/.`，v29 D29-02）；`-`/`+`/`0` 按 `alleles` 列查下标；`alleles=NA` → 全 `./.` 行。`-O` 缺省 `v`（纯文本），`-o` 以 `.gz`/`.bgz` 结尾时缺省 `z6`；`b`/`u`（BCF）报 usage 错。头无 `##contig`（TASSEL 同款），`##reed_version`/`##reed_command` 由 `--no-version`/`--no-command` 分别关闭（B13-12） | TASSEL |
| `-o PREFIX` | 输出前缀（缺省：输入文件名去扩展）；`PREFIX.log` 写计数与参数（含 `polyploid`）。运行前计算完整输出集合，重复路径或与 input/reference/populations/`PREFIX.log` 别名冲突 → usage 错且不写文件（v29 D29-04）。`--vcf` 下 `-o` 是**输出文件路径**（缺省 stdout） | reed |

**与参照工具的有意分歧（B13 登记，不写对拍断言）**：B13-1 `--phylip` opt-in；B13-2 畸形行跳过 + 计数 + 一次性警告（vcf2phylip 打印整行）；B13-3 resolve 固定 seed；B13-4 outgroup 报错；B13-5 hapmap 声明集；B13-6 msa 不调外部对齐器；B13-7 msa 样本名不折叠；B13-8 `--012` 半调用/haploid = `-1`；**B13-9** AMBIG 表未命中（REF/ALT 含表外字母）vcf2phylip **直接崩溃**，reed 跳过 + 计数；**B13-11** hmp→VCF 的 `ID`/REF/ALT 直抄声明值（TASSEL 的 `ExportUtils` 会重排/重命名）；**B13-12** hmp→VCF 头不写 `##contig`（TASSEL 也不写）且 `##reed_*` 可关。

**对拍门**：`gold/popgen/run_convert_parity.sh`（vcf2phylip 五文件逐字节 / vcftools `--012` 干净夹具逐字节 + B13-8 断言 / TASSEL 读回 / vcf2msa 序列相等 / convert ≡ stats 的 SFS 树 / hapmap↔VCF 往返 + TASSEL 读 reed 的 VCF）；可选 `DATA.vcf.gz` 参数追加全量档（同一负载跑参照与 reed 各一遍并 diff）。**实测**（clean.vcf.gz，8 GB / 348 样本 / 331 万记录，28 核）：五格式一次跑 vcf2phylip 2.9 = 27 min 27 s，`reed convert` = 10.4 s（≈158×，五文件逐字节相同；v13 STATUS §基线）。

---

## 9. 退出码与消息

0 成功；1 运行期失败（带 `contig:pos`）；2 用法错误（参数、表达式、标签、群体缺失、不变位点检查未过、撤回的参数）。错误 `reed: …`（Display，不带引号）；警告 `reed: warning: …`。

---

## 10. 库 API 与往返

`FilterSpec`（`spec/{cohort,mask,missing_rate,predicate,recompute,region,render}.rs`）与 `PopgenRequest`/`StatsReportRequest` 是类型化结构；`to_args()` 渲染为 §3/§7 的参数且 `parse(render(x)) == x`（`translate::filter::tests::spec_to_args_round_trips_through_the_flags` 等）。clap 结构体、单位解析、错误渲染只在 `reed-cli`。

---

## 12. v14 新增面（doc_v14）

### 12.1 `reed popg`（窗口群体统计）

原 `reed stats` 的窗口统计族，flag 拼写、默认值、输出文件与列布局全部不变
（§7.2–§7.4 的统计族与 §7.3 的窗口/清单参数即为 `popg` 的参数面）。
`--pop FILE` 在窗口模式必需（现状不变）。`--sfs` 的等价契约更新为
`reed popg --sfs` ≡ `reed convert --sfs` 逐字节（原 `stats --sfs`）。

### 12.2 `reed stats` 的 QC 面

`--freq/--hardy/--het/--missing/--depth/--summary` 的拼写、输出文件与列布局
零变化。新增 `--hist LIST`：逗号分隔的内建指标（`qual`、`dp`、`dp-site`、
`gq`、`idl`、`af`）与通用 `INFO/<TAG>`/`FMT/<TAG>`；每个 metric 写
`PREFIX.<m>.hist` TSV（列 `bin_lower bin_upper count percent`，只写非空桶；
整数指标附精确 `#mean`/`#median`/`#p95` 行，缺失观测附 `#missing` 行）。
浮点边界就是该量的单位（QUAL 用质量值、`af` 用频率，不是 bcftools 内部的
iqual 索引）；超出累加器量程的整数观测写 `>max` 行且不进分位数。`idl` 用有
符号长度（缺失为负、插入为正，bcftools IDD 约定）。内建与通用标签都必须在
header 声明对应字段且为 Integer/Float，否则用法错（§0.7）；空列表
（`--hist ""`）同样是用法错。`--hist` 可单独使用（裸
`reed stats` 仍是用法错，但给了 `--hist` 即为合法请求）。
`dp` 是深度列而非字面 `FMT/DP`：header 有 `FORMAT/DP` 用 DP，否则用
`FORMAT/AD` 之和（与 `--depth`/`--summary` 同口径，doc_v22 D22-1）；两者
皆无才报错。深度消费者（`--depth`、`--summary`、`--hist dp`）与 `gq`/
`dp-site` 的 header 类型校验共用 `validate_report_tags`：非 Integer 的
`DP`/`AD`/`GQ`/`INFO/DP` 是用法错（exit 2），不再静默按缺失。

另有 `--singletons`：逐等位（含 REF）输出 singleton（计数 1）与 private
doubleton（计数 2 且有纯合携带者），列 `CHROM POS SINGLETON/DOUBLETON
ALLELE INDV`（vcftools 布局，`PREFIX.singletons`）。

`--pop FILE`（`--force-samples` 同义沿用）分层 QC：`--freq`/`--missing` 各
另写一份按群体的行——`PREFIX.afreq.pop`（列
`#CHROM ID POP REF ALT ALT_FREQS OBS_CT`）与 `PREFIX.vmiss.pop`（列
`#CHROM ID POP MISSING_CT OBS_CT F_MISS`），每群体一行、按文件首现序；
`--singletons` 加第六列 `POP`（携带者的群体，不在群体文件中的样本写
`.`，计数仍按全体样本）。分层值 == 把该群体样本单独取出后的 plink2
`--freq/--missing` 值（`gold/popgen/run_popqc.sh`，逐群体对拍；多等位
ALT 频率为折叠单值，与 `.afreq` 的 `CollapseAlt` 约定一致）。不给
`--pop` 时全部输出与 0.3.x 逐字节相同；给了 `--pop` 但没有
`--freq/--missing/--singletons` 之一时为用法错（不静默忽略）。多等位位点
不拆分（`CollapseAlt` 语义：ALT_FREQS 是全部 ALT 等位的合并频率）——
`stats` 全家族一致，非分层独有。

### 12.3 搬迁 flag 的重定向

§7 的窗口族与统计族 flag 出现在 `reed stats` 上时，是**解析期用法错（exit 2）
+ 完整改写提示**，例如：

```
reed: --pi moved to `reed popg`: the windowed population-genetics statistics
      live there now; run `reed popg <input> --pop FILE --pi ...`
```

无静默别名、无转发执行（同 `--max-missing` 家族，§4.4）。

### 12.4 `reed rename`

四个平面，求值序 header 替换 → 染色体 → ID → 样本 → header meta 编辑；
只编辑 header 行、CHROM 列、ID 列与样本名，**从不解码基因型**（结构性守卫：
`crates/reed/src/rename/` 不引用 GenotypeScanner/GtCode），记录其余字节直通。

| 平面 | flag |
|---|---|
| header | `-h/--header FILE`、`-f/--fai FILE`、`--add-meta LINE`、`--remove-meta KEY` |
| 染色体 | `--rename-chrs FILE`（`##contig` 行与 CHROM 列同改）、`--chr-style plain\|ucsc\|mt-is-m` |
| ID | `--set-id PATTERN`（`%CHROM %POS %REF %ALT`；ID 用改名后的 CHROM）、`--set-missing-var-ids PATTERN`、`--update-name FILE`、`--idspace-to SEP`、`--rm-dup-ids`、`--clear-ids` |
| 样本 | `-s "old new,…"`、`-N/--samples-file FILE`、`--replace-sample-name PATTERN`（字面：`pre*` 去前缀、`*suf` 去后缀、其余整体删除；正则元字符报用法错） |

输出 `-o FILE`（默认 stdout）、`-O v\|z[level]`（BCF 输入/输出暂不支持）、
`-W[=csi\|tbi]`（filter 语义：默认不写索引；索引按改名后的 contig 名建）。
输出旁若存在陈旧索引会打印 warning 提示 `reed index -f`。
校验（§4.3）：改后样本名重复、名字不存在、`--set-id` 与
`--set-missing-var-ids` 同给、`--clear-ids` 与其他 ID flag 同给、
`--idspace-to` 与 `--set-id` 同给、无任何编辑 flag —— 全部用法错。

## 11c. `reed distance`（doc_v17）

个体×个体矩阵族。每种 `--type` 复刻一个参照工具的公式，输出文件名沿用
参照工具的后缀。

```
reed distance in.vcf.gz --type grm -o out      # out.rel + out.rel.id
```

| `--type` | 参照 | 输出 | 对拍状态 |
|---|---|---|---|
| `allele-ct` | plink `--distance` | `.dist` | 匹配（5e-6） |
| `ibs` | plink `--distance ibs` | `.mibs` | 由 distance 换算 |
| `1-ibs` | plink `--distance 1-ibs` | `.mdist` | 由 distance 换算 |
| `grm` | plink2 `--make-rel`、GCTA | `.rel` | 匹配（5e-6） |
| `cov` | plink2 `--make-rel cov` | `.rel` | 未对拍 |
| `king` | plink2 `--make-king` | `.king` | 匹配（5e-7） |
| `pihat` | plink `--genome` | `.genome` | **未对齐**（见下） |
| `phi` | vcftools `--relatedness2` | `.relatedness2` | 匹配（计数零差异） |
| `ajk` | vcftools `--relatedness` | `.relatedness` | 未对拍 |
| `discordance` | bcftools `gtcheck` | `.gtcheck` | 匹配（计数模式） |

| 参数 | 说明 |
|---|---|
| `--format triangle\|square\|square0\|bin` | 仅矩阵类（`allele-ct`/`ibs`/`1-ibs`/`grm`/`cov`）；`triangle` 含对角线（plink 语义），`bin` 是双精度方阵（R `readBin` 可读）。表类（`king`/`pihat`/`phi`/`ajk`/`discordance`）只有一种布局，显式给 `--format` 是 usage 错误（doc_v23 V23-32），不再静默忽略 |
| `--stand binom2\|binom` | 标准化口径 |
| `--mean-impute` | `grm`/`cov` 用总位点数作分母（plink `meanimpute`） |
| `--unbounded`、`--nudge` | `pihat` 的裁剪与修正（plink 同名修饰符） |
| `--mismatch-count` | `discordance` 输出失配计数而非概率分数（`gtcheck -E 0`） |
| `--error-probability INT` | `discordance` 的概率模型参数（`gtcheck -E`，默认 40） |
| `-o PREFIX` | 必填 |

**已知差异**：

- **`pihat` 未对齐 plink**。plink 的期望 IBS 系数用 PLINK 1.07 的 Nei
  偏差修正（`1.9/plink_calc.c:4848-4872`），reed 用的是理论期望值；两者
  的 Z0/Z1/Z2 不同。输出保留但不要用于与 plink 对拍。
- `discordance` 的第 5 列（`average -log P(HWE)`）写 0，未实现。
- `--genome` 的 DST/PPC/RATIO 写占位值。
- `king` 需要只喂常染色体（plink2 强制），reed 的 VCF 桥接不过滤 contig。

## 11b. `reed pca`（doc_v16）

样本关系（GRM）矩阵的主成分。数据流与 GCTA/plink2 一致：逐 SNP 标准化
基因型 → 建 N×N 关系矩阵 → 取前 k 个特征对。**缺失策略与标准化口径是
与 plink2/GCTA/flashpca 对拍的两条主线**，两者都实测逐位一致。

```
reed pca in.vcf.gz --pcs 10 -o out
```

| 参数 | 说明 |
|---|---|
| `--pcs INT` | 输出的 PC 数（默认 10） |
| `--stand binom2\|binom` | 标准化：`binom2 = sqrt(2p(1-p))`（GCTA/plink2/flashpca，默认）；`binom = sqrt(p(1-p))`（老 EIGENSOFT）。两者给出**相同的 PC**，特征值恰好相差 2 倍 |
| `--missing pairwise\|meanimpute` | 缺失策略：`pairwise`（每对用自己的分母，plink2/GCTA 默认）；`meanimpute`（flashpca、plink2 `meanimpute`） |
| `--solver auto\|dense\|stream` | `auto`（默认）：按 **dense 路径的真实峰值**判断（doc_v26 V26-20：`4·N·M·8 + 6·N²·8`，pairwise 再加 `N²·8`），在内存预算内走 `dense`，否则 `stream`；旧规则只看 `N²·8`，会把峰值远超预算的路径选成 dense。`dense` 物化 N×N 并取全谱；`stream` 是矩阵-free 的块 Lanczos |
| `-o PREFIX` | **必填**：写 `PREFIX.eigenvec`、`PREFIX.eigenval`、`PREFIX.pve` |
| `-s/-S/--samples-file/--keep/--remove` | 样本子集（与 `reed filter` 同拼写） |
| `--threads INT`、`--memory MB` | 线程与内存预算 |

**输出**：

- `PREFIX.eigenvec`：表头 `#FID	IID	PC1..PCk`（plink 兼容），每样本一行，
  特征向量按单位范数写、9 位小数；`FID` 与 `IID` 都用样本名。
- `PREFIX.eigenval`：每行一个特征值（降序，= GRM 的特征值）。
- `PREFIX.pve`：每个 PC 占全谱的比例。

**语义要点**：

- 只计**双等位**位点（多等位位点无 0/1/2 剂量，跳过）；无变异的位点跳过。
- 只计**二倍体** GT（半调用、单倍体、等位编号越界 → 缺失）。
- `--stand`/`--missing`/`--solver` 的非法值、缺 `-o`、`--pcs 0` 都是用法错
  （exit 2）。
- 不接收 `--indep-pairwise`：LD 修剪是上游预处理，先跑
  `reed filter --indep-pairwise` 再喂输出（与 `stats`/`popg` 同款约束）。

**与参照物的实测一致性**（HapMap3 957×14266，k=10）：

| stand + missing | reed λ1 | plink2 对应模式 |
|---|---|---|
| binom2 + meanimpute | 26.200944934 | 26.2009（`--pca 10 meanimpute`） |
| binom2 + pairwise | 26.280628904 | 26.2806（`--pca 10`） |
| binom + meanimpute | 52.401889869 | = binom2 × 2（精确） |

**不做**（doc_v16 §P2 定稿）：`--missing em`（换了估计量，不是同一 PCA 的
缺失策略）、`--use-gl`（PCAngsd 是独立算法）、`sd/center/none` 标准化
（面向非基因型矩阵）、`--window`（Local PCA）、`--tw`（Tracy–Widom）——
后两项登记为后续轮。

## 11. 本轮核对出的差异（登记到 01-review.md）

| # | 差异 | 处理 |
|---|---|---|
| ~~D-1~~ | `--bed-file`、`--sites-file`（doc_v2 §5.3）已实现（Y6） | 完成 |
| D-2 | `-q/-Q` 的 `:type` 后缀未实现 | 路线 X6 |
| D-3 | stats `--tmp-dir` 帮助文本过期（"read twice"） | **已改**（doc_v15 D15-23：help 与 §2 表同步为单遍语义） |
| D-4 | `reed qc` 隐藏子命令仍在 | 路线 X1（03 C-2） |
| D-5 | `--fst-pops` 仍出现在 `reed-stats/src/lib.rs:47` 注释与 doc_v2 02 §5.2 | 路线 X4 随 `--fst-global` 清理 |
| D-6 | Fst 列名文档写 `avg_wc84_fst`、代码写 `avg_wc_fst` | 本文以代码（pixy 拼写）为准 |
| D-7 | 在途 X4.4 把 `--indep-pairwise` 放在 `reed stats` 并以 `.prune.in/.out` 为产物（照 05 §3.4 旧文） | 2026-10-10 裁决改为 §3.4 的过滤规则 + 一条命令出剪枝后 VCF；`--ld-decay/--ld-pairs` 留在 stats 不变（05 §3.4.3） |

## 12. 输出文件与原子性（doc_v26 V26-08）

- 每个命令的文件输出都先写到**同目录的临时文件**
  （`<name>.reed-tmp-<pid>-<n>`，`create_new` 创建），成功后 `fsync` 并
  `rename` 覆盖目标。因此单文件输出是原子的：读者看到的要么是完整的旧文件，
  要么是完整的新文件，不会是半截。
- **多文件输出只承诺逐文件原子**（`stats` 报告族、`popg` 窗口族、
  `pca` 三件套、`dapc` 四件套、`convert --012`/SFS 布局）。组内写错误不会留下
  半写的文件（全部写完才逐个发布），但进程在发布过程中被中断可能留下"新新
  旧旧"的混合结果。整组事务（staging 目录 + 回滚）不在当前承诺内。
- **`popg` 的输出集合由请求决定，而不是由结果是否非空决定**（doc_v27 V27-05/V27-20）：
  `--ld-pairs` 即使没有一对可计算也发布只含表头的 `.ld`；`--ld-decay` 对请求的每个 bin
  写 `0` / `NA`；空 SFS 写合法零谱，空 f 统计保留一行（加和型估计为 0、SE 为 NA）。
  因而同前缀的空结果运行会替换上一轮文件，不会留下陈旧配对、谱或 f 统计。
  流式 `.ld` 的临时文件在运行开始创建，但仍须等输入完整性检查通过才发布（V27-02），
  并出现在成功运行的文件清单中。
- 窗口类 `popg` 输出采用流式会话：窗口完成即写同目录临时文件，输入完整性检查通过后逐文件发布。
  空结果同样写表头/零谱，失败不发布临时文件。库 API 保留完整窗口累加器，CLI 不把它们保留到运行结束
  （doc_v27 V27-18）。`--memory` 只限制输入在途块，并不承诺整个进程的 RSS 上限。
- 只请求 SFS、f 统计或 LD（没有窗口级统计量）时，contig 没有 `length` 也可以运行；
  这些统计没有尾窗裁剪需求（doc_v27 V27-07）。`--bed-file` 仍要求窗口级统计量。
- `filter -W`/`rename -W` 的索引 sidecar 也是原子文件，且**先发布数据文件、
  再发布索引**：反过来的顺序会让旧索引指向新数据，区域查询静默返回错的记录。
- 进程被 `SIGKILL` 时临时文件来不及删除；下一次在同一目录运行会清理 60 秒
  以上的陈旧临时文件（更年轻的可能属于并发运行，不动）。
- 输出目录不存在仍是错误（与旧行为一致），只有 SFS 布局会自动创建
  `_sfs/{dadi,fastsimcoal2}` 子目录。
