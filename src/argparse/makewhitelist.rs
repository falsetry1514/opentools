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
use crate::utils::tile_ids::is_valid_tile_id;

/// Build `barcode_mapping.txt` (all records) and `barcode_whitelist.txt`
/// (unique barcodes) for a set of tiles.
#[derive(Parser, Debug)]
#[command(name = "makewhitelist")]
#[command(
    about = "Build barcode mapping / whitelist from a chip barcode file",
    long_about = None
)]
#[command(next_line_help = true)]
pub struct MakeWhitelistArgs {
    /// The path to the chip barcode file (BGZF + tabix, e.g. barcodes.txt.gz)
    pub(crate) barcode_file: PathBuf,

    /// The tile id list to query
    #[arg(long, value_delimiter = ' ', num_args = 1.., value_parser = is_valid_tile_id)]
    pub(crate) tile_list: Vec<u64>,

    /// Output directory for barcode_mapping.txt / barcode_whitelist.txt / chip_info.tsv
    #[arg(short, long)]
    pub(crate) output_dir: PathBuf,

    /// Chip identifier recorded in chip_info.tsv (default: barcode file parent dir)
    #[arg(long)]
    pub(crate) chip: Option<String>,

    /// Sample / library identifier recorded in chip_info.tsv
    #[arg(long)]
    pub(crate) sample: Option<String>,

    /// The cores used for reading tiles
    #[arg(short = '@', long)]
    pub(crate) cores: Option<usize>,
}
