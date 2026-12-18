//! Arguments for demultiplexing and tagging FASTQ reads.

// ------------------
// 1. std
// ------------------
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use clap::Parser;

// ------------------
// 3. inner crate
// ------------------

const FILES: &str = "FASTQ inputs, outputs and barcode index";
const REPORTS: &str = "Statistics";
const OPTIONS: &str = "Filtering, barcode correction and parallelism";

/// Correct barcodes and write tagged FASTQ for matching reads or read pairs.
/// Positions refer to the original reads. Intervals are zero-based and exclude
/// the end. A minus strand reverse-complements bases and reverses quality scores.
#[derive(Parser, Debug)]
#[command(name = "demux", next_line_help = true)]
#[command(after_long_help = r#"Examples
  opentools demux -1 reads.fq.gz -x barcode.index -o tagged.fq.gz

  # R1 barcode, first 9 bases of R2 as UMI, remaining R2 bases as output
  opentools preset add library rna --from openst32bc -u read2:+:0-9 --seq1 read2:+:9-end
  opentools demux -1 sample_R1.fq.gz -2 sample_R2.fq.gz --preset rna \
    -x sample/barcode.index -o rna.fq.gz --stats stats.tsv

The first example keeps the entire R1. Accepted reads carry CB and, when
a UMI is defined, UR and UY. Use -p for a second output."#)]
pub struct DemuxArgs {
    /// Replace existing output files on success. Missing parent directories are created.
    #[arg(long)]
    pub force: bool,
    /// Built-in openst32bc (default), openst28bc, saved name or TOML file.
    /// See "opentools preset show openst32bc" for the layout.
    #[arg(long, value_name = "NAME_OR_FILE")]
    pub preset: Option<String>,
    /// R1 FASTQ. All FASTQ inputs may be plain text or gzip-compressed.
    #[arg(short = '1', long = "read1", value_name = "FASTQ", help_heading = FILES)]
    pub r1: PathBuf,

    /// R2 FASTQ with matching read IDs in R1 order. Omit -p for single-output extraction.
    #[arg(short = '2', long = "read2", value_name = "FASTQ", help_heading = FILES)]
    pub r2: Option<PathBuf>,

    /// I1 FASTQ in R1 order. Supply only for index1 positions.
    #[arg(short = 'i', long = "index1", alias = "index-read1", value_name = "FASTQ", help_heading = FILES)]
    pub index1: Option<PathBuf>,

    /// I2 FASTQ in R1 order. Supply only for index2 positions.
    #[arg(short = 'I', long = "index2", alias = "index-read2", value_name = "FASTQ", help_heading = FILES)]
    pub index2: Option<PathBuf>,

    /// First output FASTQ. Use a path ending in .gz for gzip compression.
    #[arg(short = 'o', long = "output", value_name = "FASTQ", help_heading = FILES)]
    pub out1: PathBuf,

    /// Second output FASTQ. Requires --read2. Both outputs preserve pair order.
    #[arg(short = 'p', long = "paired-output", value_name = "FASTQ", help_heading = FILES)]
    pub out2: Option<PathBuf>,

    /// OTBC10v6 correction index from build-index or build-reference. Its barcode length must
    /// match the total length of all barcode segments.
    #[arg(short = 'x', long = "barcode-index", value_name = "FILE", help_heading = FILES)]
    pub index: PathBuf,

    /// Write a metric/value TSV with outcomes, barcode and UMI checks and segment
    /// quality totals. Includes rejected reads. Each pair counts once.
    #[arg(long, value_name = "TSV", help_heading = REPORTS)]
    pub stats: Option<PathBuf>,

    /// Write a separate TSV with mate, cycle, bases, q30, n and phred_sum before
    /// filtering. Cycles start at 1. Only covered bases contribute (Phred+33).
    #[arg(long, value_name = "TSV", help_heading = REPORTS)]
    pub cycle_stats: Option<PathBuf>,

    /// Discard the read or pair if the extracted UMI contains N. Requires sample.umi in the preset.
    #[arg(long, help_heading = OPTIONS)]
    pub filter_umi_n: bool,

    /// Discard the read or pair if the entire UMI is a repeat of A, C, G or T.
    /// Requires sample.umi in the preset. Both UMI filters are off by default.
    #[arg(long, help_heading = OPTIONS)]
    pub filter_umi_homopolymer: bool,

    /// Correction workers. Defaults to available parallelism minus two (minimum one).
    /// Requests above that limit are capped.
    #[arg(short = '@', long, value_name = "N", help_heading = OPTIONS)]
    pub cores: Option<usize>,
}
