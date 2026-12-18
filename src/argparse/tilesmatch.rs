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

/// Find connected tile blocks that match a sample.  A tile is a candidate when it has a hit and
/// `matched / tile_total_barcodes >= --threshold`; candidates are grouped by
/// 4-neighbour adjacency within one lane/surface, and blocks are ranked by
/// total matched barcodes, average matched barcodes, average match ratio and
/// tile count.
#[derive(Parser, Debug)]
#[command(name = "tilesmatch")]
#[command(about = "Find and rank connected chip tiles matching a sample", long_about = None)]
#[command(next_line_help = true)]
#[command(after_long_help = r#"Examples
  opentools tilesmatch -I chip -1 sample_R1.fq.gz -o matches.json
  opentools tilesmatch -I chip -1 sample_R1.fq.gz --full --json
  opentools tilesmatch -I chip -1 small.fq.gz -n 0 --threshold 0.00001
  opentools tilesmatch -I lane -1 sample.fq.gz --preset openst28bc --tile-list R001C045 --min-block-tiles 1

Supply only reads used for the sample barcode. Each tile scores distinct
matching chip barcodes divided by all spots on that tile. N is a wildcard
on either side. All-N sample barcodes are skipped before sampling.
Review candidates in the JSON before running build-reference."#)]
pub struct TilesMatchArgs {
    /// Replace the JSON report specified by -o on success. Missing parent directories are created.
    #[arg(requires = "output", long)]
    pub force: bool,
    /// Built-in openst32bc (default), openst28bc, saved name or TOML file.
    /// See "opentools preset show openst32bc" for the layout.
    #[arg(long, value_name = "NAME_OR_FILE")]
    pub preset: Option<String>,
    #[command(flatten)]
    pub fastq: super::fastq::FastqArgs,

    /// Write version, effective parameters, tile scores and candidates to JSON. Use --force to replace an existing report.
    #[arg(short, long)]
    pub output: Option<PathBuf>,
    /// Print the complete result as JSON.
    #[arg(long)]
    pub json: bool,

    /// Chip directory or barcodes.txt.gz with chip.json. Uses tiles.index when
    /// present. Otherwise scans all eligible tiles via Tabix, on every platform.
    /// Rebuild incompatible indexes with build-tile-index or bypass with --full.
    #[arg(short = 'I', long, required = true)]
    pub(crate) reference: PathBuf,

    /// Search only these tile labels or numeric IDs, separated by spaces.
    /// GeneMind accepts R001C045 R001C046 or 1045 1046 (row * 1000 + col).
    /// For a single tile, set --min-block-tiles 1 to allow a one-tile candidate.
    /// All requested tiles must exist. Omit to consider all tiles.
    #[arg(long, value_delimiter = ' ', num_args = 1..)]
    pub(crate) tile_list: Option<Vec<String>>,

    /// Scan all tiles through Tabix, bypassing tiles.index. Conflicts with --tile-list.
    #[arg(long, conflicts_with = "tile_list")]
    pub(crate) full: bool,

    /// Require this many distinct usable barcodes (default 100000 on all chips).
    /// Fewer cause an error. Set 0 to use the entire input. Empty and all-N inputs fail.
    /// Above 1000000000, specify --threshold explicitly.
    #[arg(short, long)]
    pub(crate) num_barcode: Option<usize>,

    /// Minimum inclusive tile ratio. Defaults to N / 1,000,000,000 for a positive
    /// sample size N (100000 gives 0.0001), or 0.1 with -n 0. An explicit value
    /// in [0, 1] overrides either rule. Even at zero, each tile needs a hit.
    #[arg(short = 'M', long)]
    pub(crate) threshold: Option<f64>,

    /// Minimum number of adjoining passing tiles in a reported block (default 4).
    #[arg(long)]
    pub(crate) min_block_tiles: Option<usize>,

    /// Output detail for each candidate: minimal (default) shows a summary and tile map;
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
