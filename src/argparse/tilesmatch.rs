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
// (none)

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
    /// Built-in openst32bc (default), openst28bc, saved name or TOML file.
    /// See "opentools preset show openst32bc" for the layout.
    #[arg(long, value_name = "NAME_OR_FILE")]
    pub preset: Option<String>,
    #[command(flatten)]
    pub fastq: super::fastq::FastqArgs,

    /// Write all tile scores and candidates to a new JSON file.
    #[arg(short, long)]
    pub output: Option<PathBuf>,
    /// Print the complete result as JSON.
    #[arg(long)]
    pub json: bool,

    /// Chip directory or barcodes.txt.gz with chip.json. Uses tiles.index when
    /// present. Otherwise scans all eligible tiles via Tabix, on every platform.
    #[arg(short = 'I', long, required = true)]
    pub(crate) reference: PathBuf,

    /// Search only these tile labels or numeric IDs, separated by spaces.
    /// GeneMind accepts R001C045 R001C046 or 1045 1046 (row * 1000 + col).
    /// For a single tile, set --min-block-tiles 1 to allow a one-tile candidate.
    /// All requested tiles must exist. Omit to consider the indexed tiles.
    #[arg(long, value_delimiter = ' ', num_args = 1..)]
    pub(crate) tile_list: Option<Vec<String>>,

    /// Scan all tiles through Tabix, bypassing tiles.index. Conflicts with --tile-list.
    #[arg(long, conflicts_with = "tile_list")]
    pub(crate) full: bool,

    /// Stop sampling after this many distinct library barcodes (default 10000). Set 0 to read
    /// all barcodes.
    #[arg(short, long)]
    pub(crate) num_barcode: Option<usize>,

    /// Minimum matched / total barcode ratio on one tile. Default 0.00001, calibrated for
    /// 10000 sampled barcodes.
    #[arg(short = 'M', long)]
    pub(crate) threshold: Option<f64>,

    /// Minimum number of adjoining passing tiles in a reported block (default 4).
    #[arg(long)]
    pub(crate) min_block_tiles: Option<usize>,

    /// Output detail for each candidate: minimal (default) lists block statistics and tiles;
    /// full adds per-tile counts and ratios.
    #[arg(long, value_enum, conflicts_with_all=["json","quiet"])]
    pub(crate) report: Option<ReportMode>,

    /// Worker count. Defaults to available parallelism minus two (at least one); explicit
    /// requests are clamped to that range.
    #[arg(short = '@', long)]
    pub(crate) cores: Option<usize>,

    /// Write only the highest-ranked block’s space-separated tile IDs to stdout. With no
    /// block, stdout is empty.
    #[arg(short, long, conflicts_with = "json")]
    pub(crate) quiet: bool,
}
