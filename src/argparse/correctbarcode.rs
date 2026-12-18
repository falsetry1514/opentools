//! Arguments for N-aware barcode correction.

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

#[derive(Parser, Debug)]
#[command(name = "correctbarcode")]
#[command(about = "Correct barcodes using a prebuilt index with a correction preset", long_about = None)]
#[command(next_line_help = true)]
pub struct CorrectBarcodeArgs {
    /// Built-in openst32bc (default), openst28bc, saved name or TOML file.
    /// See "opentools preset show openst32bc" for the layout.
    #[arg(long, value_name = "NAME_OR_FILE")]
    pub preset: Option<String>,
    /// Existing OTBC10v6 file from build-index or build-reference.
    /// Barcode length and layout are stored in the index.
    #[arg(long, value_name = "FILE")]
    pub(crate) index: PathBuf,

    /// Query text: the first whitespace-delimited field of each nonempty query line is the
    /// barcode. Default: standard input (-).
    #[arg(short = 'i', long)]
    pub(crate) input: Option<String>,

    /// New TSV file or stdout (-). One row per parsed query in input order.
    /// Files are removed on processing errors. Stdout may contain earlier batches on failure.
    /// Columns: barcode, match (* if rejected), edit (=, S/I/D<position>><base>, A for ambiguous, X for no match).
    #[arg(short = 'o', long)]
    pub(crate) output: Option<String>,

    /// Suppress the column names in table output.
    #[arg(long)]
    pub(crate) no_header: bool,

    /// Optional new TSV file for counts grouped by edit label, with columns edit and n.
    #[arg(long)]
    pub(crate) stats_out: Option<String>,

    /// Worker count. Defaults to available parallelism minus two (at least one); explicit
    /// requests are clamped to that range.
    #[arg(short = '@', long)]
    pub(crate) cores: Option<usize>,

    /// Suppress timing and correction summaries on stderr; query output and requested
    /// statistics are still written.
    #[arg(long)]
    pub(crate) quiet: bool,
}
