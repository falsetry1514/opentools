//! Reusable chip construction.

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

#[derive(Args, Debug)]
#[command(next_line_help = true)]
#[command(after_long_help = r#"Examples
  opentools build-chip --chip-preset illumina-s4 -1 chip.fq.gz -o chip
  opentools build-chip --chip-preset genemind --preset openst28bc -1 lane.fq.gz -o lane
  opentools build-chip --chip-preset illumina-s4 --bcl Run01 -o chip_bcl
  opentools build-chip --chip-preset genemind -1 lane.fq.gz -o lane --force

The default library reads R1 bases [0,32) in reverse complement.
Use FASTQ files, one lane per GeneMind build. For split barcodes, supply
all reads used by the chip layout in the library preset (2-64 bp total).
Use the same library preset for tilesmatch. Keep chip.json,
barcodes.txt.gz and its .tbi together."#)]
pub struct BuildChipArgs {
    /// Replace chip files and remove the obsolete tiles.index on success. Other files are preserved.
    #[arg(long)]
    pub force: bool,
    /// Built-in openst32bc (default), openst28bc, saved name or TOML file.
    /// See "opentools preset show openst32bc" for the layout.
    #[arg(long, value_name = "NAME_OR_FILE")]
    pub preset: Option<String>,
    /// Hardware configuration: illumina-s4, genemind, installed name or chip TOML.
    #[arg(long, value_name = "NAME_OR_FILE")]
    pub chip_preset: String,
    /// S4 BCL run containing RunInfo.xml. Converts R1 only. Mutually exclusive with FASTQs.
    #[arg(long,value_name="RUN_DIR",conflicts_with_all=["read1","read2","index1","index2"])]
    pub bcl: Option<PathBuf>,
    #[command(flatten)]
    pub fastq: super::fastq::FastqArgs,

    /// New or existing directory for v4 chip.json, headerless barcodes.txt.gz and its Tabix index.
    /// Rows contain tile_id, x_raw, y_raw and barcode. Raw XY must be unique
    /// within each tile and each coordinate must be in 0..=4194303.
    #[arg(short, long)]
    pub output: PathBuf,

    /// S4 only. Include these lane/tile IDs, e.g. 1_1101 11102.
    #[arg(long, num_args=1.., value_delimiter=' ', help_heading="Illumina S4")]
    pub tile_list: Option<Vec<String>>,
    /// BGZF compression workers.
    #[arg(short = '@', long)]
    pub cores: Option<usize>,
}
