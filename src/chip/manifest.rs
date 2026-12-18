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
    pub(crate) fn validate_totals(&self) -> ResultBox<()> {
        let spots = self
            .tiles
            .values()
            .try_fold(0u64, |n, t| n.checked_add(t.reads));
        if self.chip_id.is_empty()
            || self.n_tiles != self.tiles.len()
            || spots != Some(self.n_spots)
        {
            return Err("inconsistent chip ID or totals".into());
        }
        Ok(())
    }
    pub(crate) fn check_tile_reads(&self, id: u32, actual: usize) -> ResultBox<()> {
        let expected = self
            .tiles
            .get(&id.to_string())
            .ok_or("tile missing from chip.json")?
            .reads;
        if actual as u64 != expected {
            return Err(
                format!("tile {id} has {actual} rows, expected {expected} from chip.json").into(),
            );
        }
        Ok(())
    }

    /// Only a previous S4 manifest identifies barcode_stats.tsv as a chip output.
    pub(crate) fn was_s4(dir: &Path) -> bool {
        Self::read(&dir.join("chip.json")).is_ok_and(|m| matches!(m.layout, Layout::S4 { .. }))
    }

    pub(super) fn read(path: &Path) -> ResultBox<Self> {
        Ok(serde_json::from_slice(&std::fs::read(path)?)?)
    }
}

pub fn load(input: &Path) -> ResultBox<(PathBuf, ChipType, ChipManifest)> {
    let table = ChipTable::open(input)?;
    Ok((table.path, table.chip.platform, table.info))
}
