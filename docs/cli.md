# SideroScope 中文使用手册

SideroScope 用于从微生物**基因组、宏基因组组装基因组（MAG）、组装片段（contigs）或蛋白质序列**出发，一站式注释输出：

1. **铁载体相关基因（`genes.tsv`、`siderophore_genes.faa`、`siderophore_genes.gff3`）**：区分合成（`biosynthesis`）、修饰与铁释放（`modification`）、外排（`export`）、特异摄取受体（`specific_uptake`）四类活性功能，并主动剔除维生素 B12 受体 `BtuB`、血红素受体 `ChuA`/`HasR`、转铁蛋白受体及游离金属转运体等非铁载体混淆蛋白（`confounder_non_siderophore`）。
2. **铁载体生物合成基因簇与摄取位点（`clusters.tsv`）**：聚合 `NRPS`、`NIS`、`Hybrid` 生物合成基因簇、摄取操纵子（`Uptake_Operon`）与外源铁载体孤儿受体（`Orphan_Receptor`），自动识别 contig 边缘截断（`contig_edge_truncated`）与跨 contig 断裂（`split_locus`）。
3. **组装完整度校准的物种系统角色（`systems.tsv`）**：通过 `M3+` 缺失校准区分真正的“仅摄取不合成”（`uptake_only`）与草图组装不完整导致的“摄取检出、合成待定”（`uptake_supported_biosynthesis_unknown`）。
4. **候选铁载体化合物与化学结构（`compounds.tsv`）**：关联 SideroDB v2 标准化合物编号（`SD2-...`）、化合物名称、分子式、分子量、螯合配体类别（儿茶酚型、异羟肟酸型、羧酸型、酚噻唑啉型及混合型）、生物合成途径、InChIKey 与异构 SMILES。

---

## 1. 安装方法

运行环境仅需 **Python ≥ 3.10** 与 **NumPy ≥ 1.24**。

### 方式一：`pip` / `uv` 安装（轻量级纯 Python 核心）

```sh
# 从 PyPI 安装（发布后）
pip install sideroscope
# 或使用 uv 隔离安装命令行工具
uv tool install sideroscope

# 从源码仓库本地安装
git clone https://github.com/Asa12138/SideroScope.git
cd SideroScope
python -m pip install .
```

### 方式二：`conda` / `mamba` 安装（自动配齐可选外部加速工具 `prodigal`、`diamond`、`hmmer`）

```sh
# Bioconda 发布后直接安装
mamba install -c conda-forge -c bioconda sideroscope

# 或使用仓库自带的 environment.yml 创建环境
mamba env create -f environment.yml
conda activate sideroscope
```

检查运行环境：

```sh
sideroscope doctor
```

---

## 2. 数据库下载与配置（`sideroscope download-db`）

SideroScope 将轻量级程序代码与参考数据库分离。推荐在安装后执行一次数据库配置，下载完整的 **SideroDB v2**（压缩包约 20 MB，解压后 SQLite 约 62 MB，含 22,225 条参考蛋白序列、1,212 个铁载体标准化学结构、244 个 MIBiG 基因簇产物关联与 26 类铁载体家族）：

```sh
# 默认下载并校验至 ~/.sideroscope/db/SideroDB.sqlite，同时自动写入 ~/.sideroscope/config.json
sideroscope download-db

# 指定自定义存放目录（如课题组服务器共享目录）
sideroscope download-db -d /data/db/sideroscope
```

### 离线服务器 / 集群配置方式

若计算集群无外网访问权限，可先下载 `SideroDB.sqlite.gz`（或 `SideroDB.sqlite`）上传至服务器，再离线导入或直接绑定路径：

```sh
# 从本地压缩包或文件解压校验并注册配置
sideroscope download-db --from-file /path/to/SideroDB.sqlite.gz -d /data/db/sideroscope

# 或直接指向服务器上已解压的共享 SideroDB.sqlite（无需重复拷贝）
sideroscope db set /data/db/sideroscope/SideroDB.sqlite

# 查看当前生效的数据库信息
sideroscope db info
```

也可通过环境变量 `export SIDEROSCOPE_DB=/path/to/SideroDB.sqlite` 或命令行 `-d / --db` 临时指定数据库路径。

---

## 3. 生物序列注释（基因组 / MAG / Contigs / 蛋白）

### 3.1 一键跑通内置测试样例

```sh
sideroscope demo -o demo_out
sideroscope verify demo_out
open demo_out/report.html
```

### 3.2 常见生物输入场景

```sh
# 1. GenBank 基因组（读取 CDS 坐标并扫描上游 51 bp Fur-box 铁调控启动子）
sideroscope annotate examples/genomes/ecoli_enterobactin_locus.gbk -o out_ecoli

# 2. 核酸组装基因组或草图 MAG（自动预测原核 ORF + Fur-box 扫描 + M3+ 截断校准；支持 .gz）
sideroscope annotate examples/genomes/fragmented_yersiniabactin_mag.fna -o out_mag

# 3. 纯蛋白质 FASTA（如宏蛋白质组、无坐标蛋白序列集；自动关闭共线性假设并输出基因与候选化合物）
sideroscope annotate examples/genomes/commensal_xenosiderophore.faa --gff /dev/null 2>/dev/null || \
sideroscope annotate my_proteins.faa -o out_proteins

# 4. 蛋白质 FASTA + GFF3（或 NCBI RefSeq feature_table.txt，可附带 --fna 扫描 Fur-box）
sideroscope annotate examples/genomes/commensal_xenosiderophore.faa \
  --gff examples/genomes/commensal_xenosiderophore.gff \
  -o out_commensal

# 5. 整个基因组目录批量注释（自动按文件名前缀配对同名 .faa 与 .gff）
sideroscope annotate examples/genomes/ -o out_batch
```

### 3.3 输出结果目录说明

| 文件名 | 内容 |
| --- | --- |
| `report.html` | 独立离线交互式网页报告（汇总基因簇、候选铁载体化合物、活性基因与质控表，可一键导出 PDF） |
| `qc.tsv` | 每个输入基因组/蛋白集的组装指标（contig 数、N50、完整度）、使用的数据库版本及检出基因/基因簇/化合物数 |
| `genes.tsv` | 基因级六分类预测、铁载体家族、上游 `Fur-box` 得分及最佳 SideroDB 参考同源蛋白（`ref_protein_id`、`ref_identity`） |
| `clusters.tsv` | 铁载体基因簇与孤儿受体坐标、类型（`NRPS`/`NIS`/`Hybrid`/`Uptake_Operon`/`Orphan_Receptor`）、完整度及对应代表化合物 |
| `compounds.tsv` | 预测合成或摄取的候选铁载体化合物清单（`SD2-...` 编号、名称、生物活性、螯合基团、分子式、分子量、InChIKey、SMILES 及支撑基因）；加 `--all-congeners` 可展开同家族全部结构同系物 |
| `systems.tsv` | 经 `M3+` 完整度校准的基因组×铁载体系统角色（`producer_and_uptake`、`producer_only`、`uptake_only`、`uptake_supported_biosynthesis_unknown`） |
| `weights.tsv` | 可直接输入 `sideroscope project` 计算群落铁载体生态分工指标 `D` 的物种权重表 |
| `siderophore_genes.faa` | 检出的所有活性铁载体蛋白质氨基酸序列（FASTA） |
| `siderophore_genes.gff3` | 检出的铁载体基因簇与活性基因坐标注释（标准 GFF3，可导入 IGV / SnapGene） |
| `run.json` / `SHA256SUMS` | 运行元数据与全部输出文件的 SHA-256 校验清单（可用 `sideroscope verify <目录>` 校验） |

---

## 4. 数据库检索、化合物表格匹配与群落分工投影

```sh
# 在终端检索 SideroDB 中的铁载体化合物或家族
sideroscope db search enterobactin
sideroscope db search --families
sideroscope db search --details SD2-4A7775CDC3624818

# 批量匹配自定义化合物名称 / InChIKey / 结构编号清单
sideroscope match my_queries.tsv -o matched_compounds.tsv

# 基于注释得到的 weights.tsv 与群落物种丰度表计算分工指数 D = H(特异摄取) - H(合成)
sideroscope project \
  --abundances examples/community/abundances.tsv \
  --weights out_batch/weights.tsv \
  --pairs examples/community/pairs.tsv \
  -o community_pairs.tsv
```
