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
use crate::barcode::config::BarcodeMode;
use crate::utils::{position::Position, tile_ids::normalize_tile_id};

#[derive(Parser, Debug)]
#[command(name = "bcl")]
#[command(about = "Extract chip barcodes from BCL or FASTQ (no barcode filtering)", long_about = None)]
#[command(next_line_help = true)]
pub struct TouchBarcodeArgs {
    /// BCL directory, run-level FASTQ file, or per-tile FASTQ directory.
    /// If use BCL directory, rewrite run-level FASTQ file by default.
    #[arg(value_name = "INPUT")]
    pub(crate) input: PathBuf,

    /// Path to output directory.
    /// Defaults to the parent of INPUT when INPUT is a BCL directory;
    /// required for FASTQ input.
    #[arg(short = 'o', long)]
    pub(crate) output: Option<PathBuf>,

    /// The cores used for running
    #[arg(short = '@', long)]
    pub(crate) cores: Option<usize>,

    /// turn on to run fastqc on the run-level FASTQ
    #[arg(long)]
    pub(crate) fastqc: bool,

    /// Only process these tile IDs (space separated, e.g. --tile-list 3_2604 3_2605).
    /// By default every tile in RunInfo.xml / the input directory is processed.
    #[arg(
        long = "tile-list",
        alias = "tiles",
        value_delimiter = ' ',
        num_args = 1..,
        value_parser = normalize_tile_id
    )]
    pub(crate) tiles: Option<Vec<String>>,

    /// barcode parsing mode
    #[arg(short, long, value_enum, default_value_t = BarcodeMode::Openst28bc)]
    pub(crate) mode: BarcodeMode,

    /// Custom barcode position (only effective when mode=custom)
    ///
    /// Format: "read{1/2}:{+/-}:start-end"
    ///
    /// Due to single-ended sequencing, there should only be read1, (e.g. "read1:+:1-16" or "read1:-:2-30")
    #[arg(
        long,
        required_if_eq("mode", "custom"),
        value_parser = clap::value_parser!(Position),
        value_name = "BARCODE_POS"
    )]
    pub(crate) barcode_pos: Option<Position>,
}

#[cfg(test)]
mod tests {
    use super::normalize_tile_id;

    #[test]
    fn parses_tile_ids() {
        assert_eq!(normalize_tile_id("3_2604").unwrap(), "3_2604");
        assert_eq!(normalize_tile_id("32604").unwrap(), "3_2604");
        assert_eq!(normalize_tile_id("1_1101").unwrap(), "1_1101");
    }

    #[test]
    fn rejects_bad_tile_ids() {
        assert!(normalize_tile_id("5_2604").is_err());
        assert!(normalize_tile_id("3_260").is_err());
        assert!(normalize_tile_id("3_26040").is_err());
        assert!(normalize_tile_id("abc").is_err());
        assert!(normalize_tile_id("").is_err());
    }
}
