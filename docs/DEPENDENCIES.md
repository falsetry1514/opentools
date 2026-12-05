# 依赖与平台

从源码构建需要支持 Rust 2024 edition 的 Rust 工具链、Cargo，以及用于构建 htslib 的系统编译工具。

| 操作 | 运行时外部依赖 |
| --- | --- |
| `touchbarcode` 读取已有 FASTQ | 无 |
| `touchbarcode` 读取 BCL（Linux） | Illumina BCL Convert |
| `touchbarcode` 读取 BCL（macOS） | Docker 和 `zymoresearch/bcl-convert` 镜像 |
| `touchbarcode --fastqc` 处理 run-level FASTQ | FastQC |
| `tilesmatch`、`makewhitelist`、`barcode-index build`、`correctbarcode` | 无 |

opentools 通过 htslib 读写 BGZF，并生成标准 Tabix `.tbi` 索引。BCL 模式每次都会调用转换器。复用转换结果时，将 FASTQ 文件或目录直接作为输入。针对 BCL Convert 的已知行为，请参见[版本说明](../CHANGELOG.md)。
