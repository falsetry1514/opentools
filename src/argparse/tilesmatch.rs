// ------------------
// 1. std
// ------------------
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use clap::{Parser, ValueEnum};

// ------------------
// 3. inner crate
// ------------------
use crate::barcode::config::BarcodeMode;
use crate::utils::{position::Position, tile_ids::is_valid_tile_id};

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ReportMode {
    /// Candidate summary only.
    Minimal,
    /// Candidate summary plus per-tile details inside each candidate block.
    Full,
}

/// Find connected tile blocks that match a sample.  A tile is a candidate when
/// `matched / tile_total_barcodes >= --threshold`; candidates are grouped by
/// 4-neighbour adjacency within one lane/surface, and blocks are ranked by
/// total matched barcodes, average matched barcodes, average match ratio and
/// tile count.
#[derive(Parser, Debug)]
#[command(name = "tilesmatch")]
#[command(about = "Find connected tile blocks matching a sample (auto bottom/top face)", long_about = None)]
#[command(next_line_help = true)]
pub struct TilesMatchArgs {
    /// Generally Read1 fastq file
    #[arg(short = 'R', long, required = true)]
    pub(crate) read: PathBuf,

    /// The path to the barcode file
    #[arg(short = 'I', long, required = true)]
    pub(crate) barcode_file: PathBuf,

    /// Tile id list to query (space separated).  Defaults to every contig in the
    /// barcode file.
    #[arg(long, value_delimiter = ' ', num_args = 1.., value_parser = is_valid_tile_id)]
    pub(crate) tile_list: Option<Vec<u64>>,

    /// Disable the coarse grid pre-scan and search every tile
    #[arg(long)]
    pub(crate) full: bool,

    /// Number of unique sample barcodes used to query; 0 for unlimited.
    /// Sampling stops at the first N unique barcodes of the FASTQ (no full-file
    /// scan), which is the intended speed/accuracy trade-off.
    #[arg(short, long, default_value_t = 10_000)]
    pub(crate) num_barcode: usize,

    /// Per-tile match-ratio threshold (matched / barcodes on that tile).
    /// The default is 1e-5 for 10k sampled barcodes; this is the
    /// ratio used when the empirical threshold was estimated.
    #[arg(short = 'M', long, default_value_t = 0.00001)]
    pub(crate) threshold: f32,

    /// Minimum number of tiles in a reported candidate block
    #[arg(long, default_value_t = 4)]
    pub(crate) min_block_tiles: usize,

    /// Report style: minimal candidate summary, or full per-candidate per-tile details
    #[arg(long, value_enum, default_value_t = ReportMode::Minimal)]
    pub(crate) report: ReportMode,

    /// The cores used for matching
    #[arg(short = '@', long)]
    pub(crate) cores: Option<usize>,

    /// Output only candidate 1's tile ids (space separated)
    #[arg(short, long)]
    pub(crate) quiet: bool,

    /// Barcode/UMI parsing mode
    #[arg(short, long, value_enum, default_value_t = BarcodeMode::Openst28bc)]
    pub(crate) mode: BarcodeMode,

    /// Custom barcode position (only effective when mode=custom)
    ///
    /// Format: "read{1/2}:{+/-}:start-end"
    #[arg(
        long,
        required_if_eq("mode", "custom"),
        value_parser = clap::value_parser!(Position),
        value_name = "BARCODE_POS"
    )]
    pub(crate) barcode_pos: Option<Position>,
}
