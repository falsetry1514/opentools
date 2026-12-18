// ------------------
// 1. std
// ------------------
use std::collections::HashSet;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{ChipReader, ChipTable, ResultBox};
use crate::chip::geometry::Tile;

pub(crate) struct Selection<'a> {
    requested: Option<&'a HashSet<String>>,
    missing: HashSet<String>,
}
impl<'a> Selection<'a> {
    pub(crate) fn new(requested: Option<&'a HashSet<String>>) -> Self {
        Self {
            requested,
            missing: requested.cloned().unwrap_or_default(),
        }
    }
    pub(crate) fn includes(&mut self, name: &str, id: &str) -> bool {
        let Some(set) = self.requested else {
            return true;
        };
        self.take_aliases(name, id) || set.contains(name) || set.contains(id)
    }
    pub(crate) fn take_aliases(&mut self, name: &str, id: &str) -> bool {
        if self.requested.is_none() {
            return true;
        }
        let named = self.missing.remove(name);
        let numeric = self.missing.remove(id);
        named || numeric
    }
    pub(crate) fn validate(self) -> ResultBox<()> {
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
        let ids = self
            .info
            .tiles
            .iter()
            .map(|(id, t)| (t.name.as_str(), id.as_str()))
            .collect::<std::collections::HashMap<_, _>>();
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
