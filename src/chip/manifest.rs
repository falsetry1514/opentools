//! On-disk chip metadata.
// ------------------
// 1. std
// ------------------
use std::path::{Path, PathBuf};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{ChipType, ResultBox, table::ChipTable};

mod create;
mod schema;
pub use schema::{ChipManifest, Layout, Positions, Space, TileInfo};

impl ChipManifest {
    pub(super) fn read(path: &Path) -> ResultBox<Self> {
        Ok(serde_json::from_slice(&std::fs::read(path)?)?)
    }
}

pub fn load(input: &Path) -> ResultBox<(PathBuf, ChipType, ChipManifest)> {
    let table = ChipTable::open(input)?;
    Ok((table.path, table.chip.platform, table.info))
}
