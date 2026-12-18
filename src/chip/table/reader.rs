// ------------------
// 1. std
// ------------------
use std::collections::{HashMap, HashSet};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{ChipReader, ChipTable, ResultBox};
use crate::chip::geometry::Tile;

/// Raw per-tile measurements, independent of candidate scoring and thresholds.
pub(crate) struct TileCounts {
    pub(crate) tile: Tile,
    pub(crate) matched: usize,
    pub(crate) total: usize,
}

struct Selection<'a> {
    requested: Option<&'a HashSet<String>>,
    missing: HashSet<String>,
}
impl<'a> Selection<'a> {
    fn new(requested: Option<&'a HashSet<String>>) -> Self {
        Self {
            requested,
            missing: requested.cloned().unwrap_or_default(),
        }
    }
    fn includes(&mut self, name: &str, id: &str) -> bool {
        let Some(set) = self.requested else {
            return true;
        };
        self.take_aliases(name, id) || set.contains(name) || set.contains(id)
    }
    fn take_aliases(&mut self, name: &str, id: &str) -> bool {
        if self.requested.is_none() {
            return true;
        }
        let named = self.missing.remove(name);
        let numeric = self.missing.remove(id);
        named || numeric
    }
    fn validate(self) -> ResultBox<()> {
        let missing = self.missing;
        if !missing.is_empty() {
            let mut unknown = missing.into_iter().collect::<Vec<_>>();
            unknown.sort();
            return Err(format!("unknown requested tiles: {}", unknown.join(", ")).into());
        }
        Ok(())
    }
}
impl ChipTable {
    /// Keep index ordinals intact until all counts have been reduced.
    pub(crate) fn selection_mask(
        counts: &[TileCounts],
        requested: Option<&HashSet<String>>,
    ) -> ResultBox<Vec<bool>> {
        let mut selection = Selection::new(requested);
        let mask = counts
            .iter()
            .map(|c| selection.take_aliases(&c.tile.id, &c.tile.tile_id.to_string()))
            .collect();
        selection.validate()?;
        Ok(mask)
    }
    fn tile_names(&self) -> HashMap<&str, &str> {
        self.info
            .tiles
            .iter()
            .map(|(id, t)| (t.name.as_str(), id.as_str()))
            .collect()
    }

    pub(crate) fn tile_ids(&self, labels: &[String]) -> ResultBox<Vec<u32>> {
        let names = self.tile_names();
        let mut selected = Vec::new();
        for label in labels {
            let id = names.get(label.as_str()).copied().unwrap_or(label.as_str());
            selected.push(
                id.parse::<u32>()
                    .map_err(|_| format!("unknown tile {label}"))?,
            );
        }
        selected.sort_unstable();
        selected.dedup();
        Ok(selected)
    }

    pub(crate) fn select_tiles(
        &self,
        reader: &mut ChipReader,
        requested: Option<&HashSet<String>>,
    ) -> ResultBox<Vec<Tile>> {
        self.tiles_from_names(reader.names()?, requested)
    }
    pub(crate) fn tiles_from_names(
        &self,
        names: Vec<String>,
        requested: Option<&HashSet<String>>,
    ) -> ResultBox<Vec<Tile>> {
        let lane = self.info.lane.as_deref().unwrap_or("");
        let mut selection = Selection::new(requested);
        let mut tiles = Vec::new();
        // Preserve index order and check both name and numeric aliases. The ID
        // in chip.json lets us skip regex parsing for unselected tiles.
        let ids = self.tile_names();
        if ids.len() != names.len() || ids.len() != self.info.tiles.len() {
            return Err("indexed tile count differs from chip.json".into());
        }
        for name in names {
            let id = ids
                .get(name.as_str())
                .ok_or("indexed tile missing from chip.json")?;
            if !selection.includes(&name, id) {
                continue;
            }
            let tile = self.chip.parse_tile(&name, lane)?;
            if tile.tile_id != id.parse::<u32>()? {
                return Err("tile ID differs from chip.json".into());
            }
            tiles.push(tile);
        }
        selection.validate()?;
        if tiles.is_empty() {
            return Err("no requested tiles available".into());
        }
        Ok(tiles)
    }
}
