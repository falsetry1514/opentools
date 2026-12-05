# opentools

opentools 是一个用于 **Open-ST 空间组学**的 Rust 命令行工具。它将 Illumina flow cell 的 BCL 或 FASTQ 转为空间 barcode 坐标表，根据样本 R1 查找对应的 tile，并为下游分析生成白名单和校正后的 barcode。

## 工作流程

| 命令 | 用途 |
| --- | --- |
| `touchbarcode` | 从芯片 BCL 或 FASTQ 提取 barcode 和坐标，生成 `barcodes.txt.gz` 和 Tabix 索引 |
| `tilesmatch` | 用样本 R1 搜索候选 tile 区块 |
| `makewhitelist` | 根据选中的 tile 生成坐标映射、唯一 barcode 白名单和 `chip_info.tsv` |
| `barcode-index build` | 从白名单构建可复用的校正索引 |
| `correctbarcode` | 校正输入 barcode，并可输出 edit 计数 |

芯片提取保留含 `N` 的序列、低质量 reads 和重复坐标。tile 搜索和校正允许两侧的 `N` 通配。校正接受至多一次碱基替换，先比较错配数，再比较双方相同的 A/C/G/T 位点数。校正结果可用 mapping 回查空间坐标，同一 barcode 可能对应多个坐标。

## 安装

在仓库根目录运行：

```bash
cargo build --release
export PATH="$PWD/target/release:$PATH"
opentools --version
```

BCL 输入在 Linux 上需要 Illumina BCL Convert，在 macOS 上需要 Docker 和 BCL Convert 镜像。已有 FASTQ 可以直接输入。BGZF 写入和 Tabix 建索引由程序内的 htslib 完成。[依赖与平台说明](docs/DEPENDENCIES.md)

## 快速开始

以下以 32 bp Open-ST 芯片为例。已有芯片坐标表和 `.tbi` 时，可从 `tilesmatch` 开始。对 28 bp 数据，使用 `--mode openst28bc`，并提取样本 read 的第 3 至第 30 个碱基作为待校正序列。

```bash
chip_fastq=/path/to/chip/Undetermined_S0_R1_001.fastq.gz
sample_r1=/path/to/sample_R1.fastq.gz

opentools touchbarcode "$chip_fastq" --mode openst32bc -o chip
opentools tilesmatch -R "$sample_r1" -I chip/barcodes.txt.gz --mode openst32bc
```

从候选区块中选定 tile。下面以 `3_2604` 和 `3_2605` 为例，对应 Tabix contig `32604` 和 `32605`。

```bash
opentools makewhitelist chip/barcodes.txt.gz \
  --tile-list 32604 32605 --output-dir sample
opentools barcode-index build --whitelist sample/barcode_whitelist.txt \
  --mode openst32bc --output sample/barcodes.idx

gzip -cd "$sample_r1" | awk 'NR % 4 == 2 { print substr($0, 1, 32) }' \
  > sample/raw_barcodes.txt
opentools correctbarcode --index sample/barcodes.idx \
  --input sample/raw_barcodes.txt --output sample/barcode_correct.tsv \
  --ambiguous unique --mark-ambiguous
```

默认结果表包含 `barcode`、`match` 和 `edit` 三列。此示例中，同分歧义标为 `A`，无合格候选标为 `X`。

## 文档

- [版本更新与迁移](CHANGELOG.md)
- [Barcode 校正原理](docs/ALGORITHM.md)
- [测试说明](docs/VALIDATION.md)

项目采用 MIT 许可证。
