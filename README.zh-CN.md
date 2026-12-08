# reed

[English](README.md) | [简体中文](README.zh-CN.md)

reed 是用 Rust 写的群体遗传学工具。它读 VCF/BCF，按窗口或全基因组计算 π、dxy、Fst、θ、Tajima's D、PBS、SFS、f 统计量与 LD 衰减；也做硬过滤、LD 剪枝、QC 报告、PCA/DAPC、个体间矩阵、格式转换与索引。

reed 有两个入口：

- **库入口**：`reed` 门面 crate（`cargo add reed`）提供类型化请求、`run_*` 驱动、报告与单一错误类型。已发布 API 与稳定性承诺见 [`docs/spec/api-contract.md`](docs/spec/api-contract.md)。
- **命令行入口**：`reed-cli` 安装 `reed` 二进制；下面的示例都用它。

## 安装

需要 Rust 1.91 或更高版本。

### 命令行

```bash
git clone https://github.com/WWz33/reed.git
cd reed
cargo install --locked --path crates/reed-cli
~/.cargo/bin/reed --version
```

默认安装位置为 `~/.cargo/bin/reed`。把 `~/.cargo/bin` 加入 PATH 即可直接运行 `reed`。CLI 构建默认启用纯 Rust 的 `faer` 后端。

### 库

```bash
cargo add reed
```

门面再导出请求类型、`run_*` 入口、报告与 `reed::Error`；`use reed::prelude::*;` 可一次导入。每个入口、对应请求/报告类型与可运行示例见[库调用指南](docsite/src/content/docs/library.md)。

### 最小依赖构建

`reed` 与 `reed-reduce` 默认使用无第三方数值依赖的回退后端。关闭 `faer-backend` 时，`reed-reduce` 使用回退特征值求解器，`reed` 保持最小依赖集：

```bash
# 最小库构建：不含 faer
cargo add reed

# 显式启用纯 Rust 的 faer 特征值后端
cargo add reed --features faer-backend
```

feature 只切换内部线性代数路径，影响性能与二进制体积；输出格式与统计定义不变。两套后端在 `1e-12` 相对容差内对拍（`crates/reed-reduce/src/pca.rs:278-287`），末位可能不同。CLI 固定启用 `faer-backend`，CLI/golden 字节契约不受 feature 切换影响。完整 feature 政策见 [`docs/spec/api-contract.md`](docs/spec/api-contract.md) §4 与 §11。

## 快速开始

```bash
# 建索引
reed index raw.vcf.gz

# 硬过滤：先掩码浅深度基因型，再按位点阈值过滤
reed filter raw.vcf.gz -o clean.vcf.gz -Oz6 --min-dp 5 --min-gq 20 --geno 0.1 --maf 0.05 -W

# 只含变异位点的文件上做窗口统计
reed popg clean.vcf.gz --pop pops.txt --variant-only --pi --fst --window 100k -o out

# QC 报告与直方图
mkdir -p qc
reed stats raw.vcf.gz --freq --missing --depth --hist qual,dp-site,gq -o qc/raw

# LD 剪枝，然后 PCA
reed filter clean.vcf.gz --indep-pairwise 50 5 0.2 -Oz6 -o pruned.vcf.gz
reed pca pruned.vcf.gz --pcs 20 -o pcs

# 个体间矩阵与建树
reed distance clean.vcf.gz --type grm -o rel
reed distance clean.vcf.gz --type 1-ibs --tree nj --bootstrap 100 -o tree
```

## 文档

完整手册在 [`docsite/`](docsite/)：安装、每个命令一页的完整参数、逐步的快速开始、过滤表达式、输出约定与 Rust API。用 Astro Starlight 构建，发布在 <https://wwz33.github.io/reed/>。本地预览：

```bash
cd docsite && npm install && npm run dev
```

公共 API 契约（含 9 个 crate 的 lockstep、feature 默认、错误与 panic 政策）见 [`docs/spec/api-contract.md`](docs/spec/api-contract.md)；0.7 决策记录见 [`docs/spec/v0.7-decisions.md`](docs/spec/v0.7-decisions.md)。

## 引用

使用到的方法请引用对应文献，完整列表见 [`docsite/src/content/docs/zh-cn/citation.md`](docsite/src/content/docs/zh-cn/citation.md)。

## 许可

MIT OR Apache-2.0。见 [LICENSE-MIT](LICENSE-MIT) 与 [LICENSE-APACHE](LICENSE-APACHE)。
