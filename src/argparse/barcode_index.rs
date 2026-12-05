//! Arguments for building a reusable barcode index.

// ------------------
// 1. std
// ------------------
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use clap::{Parser, Subcommand};

// ------------------
// 3. inner crate
// ------------------
use crate::barcode::config::BarcodeMode;
use crate::barcode::correct::DEFAULT_PREFIX_LEN;
use crate::utils::position::Position;

#[derive(Parser, Debug)]
#[command(name = "barcode-index")]
#[command(about = "Build a reusable barcode index", long_about = None)]
#[command(next_line_help = true)]
pub struct BarcodeIndexArgs {
    #[command(subcommand)]
    pub(crate) command: BarcodeIndexCommand,
}

#[derive(Subcommand, Debug)]
pub(crate) enum BarcodeIndexCommand {
    /// Build an index from a whitelist
    Build(BuildIndexArgs),
}

#[derive(Parser, Debug)]
pub struct BuildIndexArgs {
    /// Whitelist: one barcode per line, optionally followed by a count
    #[arg(short = 'w', long, required = true)]
    pub(crate) whitelist: String,

    /// Output index path (must not already exist)
    #[arg(short = 'o', long, required = true)]
    pub(crate) output: PathBuf,

    /// Barcode parsing mode; also determines the expected length
    #[arg(short, long, value_enum, default_value_t = BarcodeMode::Openst28bc)]
    pub(crate) mode: BarcodeMode,

    /// Custom barcode position (only effective when mode=custom)
    #[arg(
        long,
        required_if_eq("mode", "custom"),
        value_parser = clap::value_parser!(Position),
        value_name = "BARCODE_POS"
    )]
    pub(crate) barcode_pos: Option<Position>,

    /// Positions used as base-5 prefix bucket key (default 10, max 12);
    /// must not exceed half of the barcode length
    #[arg(long, default_value_t = DEFAULT_PREFIX_LEN)]
    pub(crate) prefix_len: usize,
}
