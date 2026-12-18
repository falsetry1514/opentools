//! Named sources shared by chip construction and library sampling.

// ------------------
// 1. std
// ------------------
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use clap::Args;

// ------------------
// 3. inner crate
// ------------------
// (none)

#[derive(Args, Debug, Default)]
pub struct FastqArgs {
    /// R1 FASTQ. Plain or gzip-compressed. Alias: -R. Supply only sources used by the barcode.
    #[arg(
        short = '1',
        long,
        short_alias = 'R',
        alias = "read",
        value_name = "FILE",
        help_heading = "FASTQ inputs"
    )]
    pub read1: Option<PathBuf>,
    /// R2 FASTQ for read2 positions.
    #[arg(short = '2', long, value_name = "FILE", help_heading = "FASTQ inputs")]
    pub read2: Option<PathBuf>,
    /// I1 FASTQ for index1 positions.
    #[arg(long, value_name = "FILE", help_heading = "FASTQ inputs")]
    pub index1: Option<PathBuf>,
    /// I2 FASTQ for index2 positions.
    #[arg(long, value_name = "FILE", help_heading = "FASTQ inputs")]
    pub index2: Option<PathBuf>,
}
