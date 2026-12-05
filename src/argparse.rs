// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
use clap::{Parser, Subcommand};

// ------------------
// 3. inner crate
// ------------------
use self::{
    barcode_index::BarcodeIndexArgs, correctbarcode::CorrectBarcodeArgs,
    makewhitelist::MakeWhitelistArgs, tilesmatch::TilesMatchArgs, touchbarcode::TouchBarcodeArgs,
};

pub mod barcode_index;
pub mod correctbarcode;
pub mod makewhitelist;
pub mod tilesmatch;
pub mod touchbarcode;

/// Command line arguments resolve the main structure
///
/// Use the clap-derived macro to implement command line parameter parsing
#[derive(Parser)]
#[command(name = "opentools")]
#[command(version = env!("CARGO_PKG_VERSION"))]
#[command(about = "OpenST toolbox", long_about = None)]
#[command(next_line_help = true)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Commands,
}

/// Subcommand enumeration definitions
///
/// Each variant corresponds to a specific tool function
#[derive(Subcommand)]
pub enum Commands {
    #[clap(name = "touchbarcode")]
    TouchBarcode(TouchBarcodeArgs),

    #[clap(name = "makewhitelist")]
    MakeWhitelist(MakeWhitelistArgs),

    #[clap(name = "tilesmatch")]
    TilesMatch(TilesMatchArgs),

    #[clap(name = "barcode-index")]
    BarcodeIndex(BarcodeIndexArgs),

    #[clap(name = "correctbarcode")]
    CorrectBarcode(CorrectBarcodeArgs),
}
