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
#[command(after_long_help = r#"Examples
  opentools correctbarcode --index barcode.index -i queries.txt -o corrected.tsv
  opentools correctbarcode --index barcode.index --no-header < queries.txt

Each query produces a TSV row in input order. S4>T means base 4 becomes T.
With the default substitution rule, query N counts as one mismatch on
concrete indexes and acts as a wildcard on N-aware indexes."#)]
pub struct CorrectBarcodeArgs {
    /// Replace existing output files on success. Missing parent directories are created.
    #[arg(long)]
    pub force: bool,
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

    /// TSV file or stdout (-). One row per parsed query in input order.
    /// Processing errors preserve existing files. Stdout may contain earlier batches on failure.
    /// Columns are barcode, match (* if rejected) and edit. Edit codes are = for exact,
    /// S/I/D for substitution, insertion or deletion, A for ambiguous and X for no match.
    #[arg(short = 'o', long)]
    pub(crate) output: Option<String>,

    /// Suppress the column names in table output.
    #[arg(long)]
    pub(crate) no_header: bool,

    /// Optional TSV file for counts grouped by edit label, with columns edit and n.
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
