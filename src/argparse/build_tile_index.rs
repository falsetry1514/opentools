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
// (none)

#[derive(Parser, Debug)]
#[command(next_line_help = true)]
#[command(after_long_help = r#"Examples
  opentools build-tile-index -I chip
  opentools build-tile-index -I chip --force --temp-dir scratch --memory 4G -@ 4

Build once for repeated searches. This creates chip/tiles.index.
Use --force to rebuild an existing index in OTTILE03 format.
Without it, tilesmatch scans the chip through Tabix."#)]
pub struct BuildTileIndexArgs {
    /// Replace the existing tiles.index only after the new index is complete.
    #[arg(long)]
    pub force: bool,
    /// Any v4 chip directory (2–64 bp barcodes) or barcodes.txt.gz with chip.json and Tabix index.
    /// Creates tiles.index next to the table (requires --force if already present).
    #[arg(short = 'I', long)]
    pub reference: PathBuf,
    /// Scratch directory for external sorting. Defaults to the chip directory with system temporary storage as a fallback.
    /// Allow 12, 16 or 28 bytes per spot depending on the layout. Large partitions are sorted in place in this directory.
    #[arg(long)]
    pub temp_dir: Option<PathBuf>,
    /// Sorting buffer budget, in whole GiB (e.g. 8G or 8). Auto uses half of available memory up to 8 GiB. Excludes I/O and thread overhead.
    #[arg(long, default_value = "auto")]
    pub memory: String,
    /// Parallel partition and sorting workers. Default: available CPUs minus two.
    #[arg(short = '@', long)]
    pub cores: Option<usize>,
}
