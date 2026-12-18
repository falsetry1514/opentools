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

#[derive(Debug, Args)]
#[command(next_line_help = true)]
#[command(after_long_help = r#"Examples
  opentools build-reference -I chip --matches matches.json --candidate-id 1 -o sample
  opentools build-reference -I chip --matches sample/match.json --candidate-id 1 -o sample --force
  opentools build-reference -I chip --tile-list 11101 11102 -o region --no-index

Choose an ID from this chip's report or specify tiles directly.
Direct selection leaves sample barcode positions unset in the metadata.
The output contains coordinates.parquet and, by default, barcode.index."#)]
pub struct BuildReferenceArgs {
    /// Built-in openst32bc (default), openst28bc, saved name or TOML file.
    /// Only correction.whitelist_n is used to build the index. Sample positions come from --matches.
    #[arg(long, conflicts_with = "no_index", value_name = "NAME_OR_FILE")]
    pub preset: Option<String>,
    /// Chip directory or indexed barcodes.txt.gz produced by build-chip. Requires chip.json beside the table.
    #[arg(short = 'I', long)]
    pub reference: PathBuf,
    /// JSON saved by tilesmatch -o for this chip.
    #[arg(
        long,
        requires = "candidate_id",
        required_unless_present = "tile_list",
        conflicts_with = "tile_list"
    )]
    pub matches: Option<PathBuf>,
    /// One-based candidate number in the supplied result.
    #[arg(long, requires = "matches")]
    pub candidate_id: Option<u64>,
    /// Select numeric tile IDs or GeneMind or Custom labels directly instead of a saved candidate.
    #[arg(long, num_args=1.., value_delimiter=' ')]
    pub tile_list: Vec<String>,
    /// Force a dense index with this prefix width per half. Omit for automatic layout selection.
    /// Must be 1-12 and at most half the barcode length.
    #[arg(long, conflicts_with = "no_index")]
    pub prefix_len: Option<usize>,
    /// Print the embedded Parquet metadata as JSON.
    #[arg(long)]
    pub json: bool,
    /// Sample directory. Created if missing. Existing directories may contain other files.
    /// Existing results require --force.
    #[arg(short, long)]
    pub output: PathBuf,
    /// Replace existing coordinates.parquet and barcode.index after a successful build.
    /// With --no-index, replacing existing coordinates also removes their old barcode.index on success.
    #[arg(long)]
    pub force: bool,
    /// Skip barcode.index. Required for barcodes longer than 32 bases.
    /// Conflicts with --preset and --prefix-len.
    #[arg(long)]
    pub no_index: bool,
}
