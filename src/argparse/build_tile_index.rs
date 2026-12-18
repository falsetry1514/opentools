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
pub struct BuildTileIndexArgs {
    /// Any v4 chip directory (2–64 bp barcodes) or barcodes.txt.gz with chip.json and Tabix index.
    /// Creates tiles.index next to the table without overwriting an existing index.
    #[arg(short = 'I', long)]
    pub reference: PathBuf,
    /// Scratch directory for external sorting. Defaults to the system temporary directory.
    /// Allow 12, 16 or 28 bytes per spot depending on the layout. Large partitions are sorted in place in this directory.
    #[arg(long)]
    pub temp_dir: Option<PathBuf>,
    /// Sorting buffer budget, in whole GiB (e.g. 8G or 8). Excludes I/O and thread overhead.
    #[arg(long, default_value = "8G")]
    pub memory: String,
    /// Parallel partition and sorting workers. Default: available CPUs minus two.
    #[arg(short = '@', long)]
    pub cores: Option<usize>,
}
