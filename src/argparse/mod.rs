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
use self::{correctbarcode::CorrectBarcodeArgs, tilesmatch::TilesMatchArgs};

pub mod build_chip;
pub mod build_index;
pub mod build_reference;
pub mod build_tile_index;
pub mod correctbarcode;
pub mod demux;
pub mod fastq;
#[cfg(feature = "legacy-cli")]
mod legacy;
pub mod preset;
pub mod tilesmatch;
pub use preset::PresetAction;

/// Command line arguments resolve the main structure
///
/// Use the clap-derived macro to implement command line parameter parsing
#[derive(Parser)]
#[command(name = "opentools")]
#[command(version = env!("CARGO_PKG_VERSION"))]
#[command(about = "OpenST toolbox", long_about = None)]
#[command(next_line_help = true)]
#[cfg_attr(feature = "legacy-cli", command(defer(legacy::attach)))]
pub struct Cli {
    #[command(subcommand)]
    pub command: Commands,
}

/// Subcommand enumeration definitions
///
/// Each variant corresponds to a specific tool function
#[derive(Subcommand)]
pub enum Commands {
    /// Create, derive, edit, import and export chip or library presets.
    #[command(subcommand)]
    Preset(PresetAction),
    /// Build an indexed chip with raw coordinates for Illumina S4, GeneMind or Custom.
    #[command(name = "build-chip")]
    BuildChip(build_chip::BuildChipArgs),
    /// Build a full-chip reverse barcode index for tile matching.
    BuildTileIndex(build_tile_index::BuildTileIndexArgs),
    /// Extract and correct cellular/spatial barcodes, tag and slice FASTQ reads.
    Demux(demux::DemuxArgs),
    /// Build global coordinates and a barcode correction index from a candidate or tile list.
    #[command(name = "build-reference")]
    BuildReference(build_reference::BuildReferenceArgs),

    /// Find and rank connected chip tiles matching a library FASTQ.
    #[clap(name = "tilesmatch")]
    TilesMatch(TilesMatchArgs),

    /// Build a reusable correction index from a barcode whitelist.
    #[command(name = "build-index")]
    BuildIndex(build_index::BuildIndexArgs),
    /// Correct query barcode strings using a prebuilt index.
    #[clap(name = "correctbarcode")]
    CorrectBarcode(CorrectBarcodeArgs),
}
