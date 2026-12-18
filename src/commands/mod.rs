// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::{
    argparse::{self, Commands::*},
    utils,
};

pub mod build_chip;
pub mod build_index;
pub mod build_reference;
pub mod build_tile_index;
pub mod correctbarcode;
pub mod demux;
mod fastq;
mod preset;
pub mod tilesmatch;

pub fn execute(command: argparse::Commands) -> Result<(), utils::error::AppError> {
    match command {
        Preset(action) => action.init()?.run(),
        BuildTileIndex(args) => args.init()?.run(),
        BuildChip(args) => args.init()?.run(),
        Demux(args) => args.init()?.run(),
        BuildReference(args) => args.init()?.run(),
        TilesMatch(args) => crate::tilesmatch::timed("init", || args.init())?.run(),
        BuildIndex(args) => args.init()?.run(),
        CorrectBarcode(args) => args.init()?.run(),
    }
}
