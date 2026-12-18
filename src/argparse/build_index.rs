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

/// Build a barcode correction index from a whitelist.
#[derive(Parser, Debug)]
#[command(next_line_help = true)]
#[command(after_long_help = r#"Examples
  opentools build-index -w whitelist.txt.gz -o barcode.index
  opentools build-index -w whitelist.txt --preset correction.toml -o custom.index

The first barcode sets the width. By default, a whitelist containing N
creates an N-aware index. Set whitelist_n = "reject" under [correction]
to fail on N. Rebuild older indexes before using correctbarcode or demux."#)]
pub struct BuildIndexArgs {
    /// Replace existing output files on success. Missing parent directories are created.
    #[arg(long)]
    pub force: bool,
    /// Built-in openst32bc (default), openst28bc, saved name or TOML file.
    /// See "opentools preset show openst32bc" for the layout.
    #[arg(long, value_name = "NAME_OR_FILE")]
    pub preset: Option<String>,
    /// Text or gzip whitelist, or - for stdin. The first field is a barcode (A/C/G/T/N).
    /// All rows must have the same length (2-32 bp). Duplicate barcodes are merged.
    /// Optional counts do not affect correction. Blank lines, # comments and barcode or cell_bc headers are skipped.
    #[arg(short = 'w', long, value_name = "FILE")]
    pub whitelist: String,

    /// Index file, e.g. barcode.index, for correctbarcode or demux.
    #[arg(short, long, value_name = "FILE")]
    pub output: PathBuf,

    /// Force a dense index with this prefix width per half. Omit for automatic layout selection.
    /// Must be 1-12 and at most half the barcode length.
    #[arg(long)]
    pub prefix_len: Option<usize>,
}
