//! Arguments for N-aware barcode correction.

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
use crate::barcode::correct::{AmbiguousPolicy, DEFAULT_PREFIX_LEN};
use crate::utils::position::Position;

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum OutMode {
    /// `query<TAB>match<TAB>edit`, compatible with `cb_correct.py query`.
    Table,
    /// One corrected barcode per line (only matched barcodes).
    Match,
}

#[derive(Parser, Debug)]
#[command(name = "correctbarcode")]
#[command(about = "Correct barcodes against a whitelist or prebuilt index (N-aware, substitution distance <= 1)", long_about = None)]
#[command(next_line_help = true)]
#[command(group(
    clap::ArgGroup::new("source")
        .required(true)
        .args(["whitelist", "index"])
))]
pub struct CorrectBarcodeArgs {
    /// Whitelist: one barcode per line, optionally followed by a count column
    #[arg(short = 'w', long, conflicts_with = "index")]
    pub(crate) whitelist: Option<String>,

    /// Prebuilt `OTBC10v2` index from `barcode-index build`
    #[arg(long, conflicts_with = "whitelist")]
    pub(crate) index: Option<PathBuf>,

    /// Barcode parsing mode; determines the expected whitelist length. Ignored with `--index`.
    #[arg(short, long, value_enum, default_value_t = BarcodeMode::Openst28bc)]
    pub(crate) mode: BarcodeMode,

    /// Custom barcode position (only effective when mode=custom; ignored with `--index`)
    #[arg(
        long,
        required_if_eq("mode", "custom"),
        value_parser = clap::value_parser!(Position),
        value_name = "BARCODE_POS"
    )]
    pub(crate) barcode_pos: Option<Position>,

    /// Positions used as base-5 prefix bucket key when building from
    /// `--whitelist` (default 10, max 12). Ignored with `--index`.
    #[arg(long, default_value_t = DEFAULT_PREFIX_LEN)]
    pub(crate) prefix_len: usize,

    /// Query barcodes: first field of every line (`-` for stdin)
    #[arg(short = 'i', long, default_value = "-")]
    pub(crate) input: String,

    /// Output path (`-` for stdout)
    #[arg(short = 'o', long, default_value = "-")]
    pub(crate) output: String,

    /// Output format
    #[arg(long, value_enum, default_value_t = OutMode::Table)]
    pub(crate) out_mode: OutMode,

    /// Maximum number of substitutions: 0 = exact only, 1 = one substitution.
    /// Indels are not corrected.
    #[arg(long, default_value_t = 1)]
    pub(crate) dist: u8,

    /// How to resolve multiple equally good candidates
    #[arg(long, value_enum, default_value_t = AmbiguousPolicy::PreferConcrete)]
    pub(crate) ambiguous: AmbiguousPolicy,

    /// Do not write the `barcode<TAB>match<TAB>edit` header
    #[arg(long)]
    pub(crate) no_header: bool,

    /// Write per-edit statistics to this path
    #[arg(long)]
    pub(crate) stats_out: Option<String>,

    /// Write `A` instead of `X` for ambiguous matches (the default keeps the
    /// historical `cb_correct.py` convention of dropping them as no-match)
    #[arg(long)]
    pub(crate) mark_ambiguous: bool,

    /// Number of worker threads
    #[arg(short = '@', long)]
    pub(crate) cores: Option<usize>,

    /// Suppress the summary on stderr
    #[arg(long)]
    pub(crate) quiet: bool,
}
