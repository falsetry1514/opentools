// ------------------
// 1. std
// ------------------
use std::collections::{BTreeMap, HashSet};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{ChipTable, ResultBox};

pub(crate) struct RegionTile {
    pub(crate) id: u32,
    pub(crate) reads: u64,
    offset: Option<(f64, f64)>,
}

pub(crate) struct Region {
    pub(crate) lane: String,
    pub(crate) labels: Vec<(String, String)>,
    pub(crate) tiles: BTreeMap<String, RegionTile>,
}

impl ChipTable {
    pub(crate) fn tile_ids(&self, labels: &[String]) -> ResultBox<Vec<u32>> {
        let manifest = &self.info;
        let names: BTreeMap<_, _> = manifest
            .tiles
            .iter()
            .map(|(id, tile)| (tile.name.as_str(), id))
            .collect();
        let mut selected = Vec::new();
        for label in labels {
            let id = names
                .get(label.as_str())
                .map_or(label.as_str(), |id| id.as_str());
            selected.push(
                id.parse::<u32>()
                    .map_err(|_| format!("unknown tile {label}"))?,
            );
        }
        selected.sort_unstable();
        selected.dedup();
        Ok(selected)
    }

    pub(crate) fn region(&self, ids: &[u32]) -> ResultBox<Region> {
        let manifest = &self.info;
        let chip = &self.chip;
        let mut lanes = HashSet::new();
        let mut surfaces = HashSet::new();
        let mut region = BTreeMap::new();
        let mut labels = Vec::new();
        for &id in ids {
            let tile = manifest
                .tiles
                .get(&id.to_string())
                .ok_or("tile missing from chip")?;
            let name = tile.name.as_str();
            let label = tile.label.as_str();
            let lane = tile
                .lane
                .as_deref()
                .or(manifest.lane.as_deref())
                .ok_or("missing lane")?;
            lanes.insert(lane);
            if chip.is_s4() {
                surfaces.insert(id / 1000 % 10);
            }
            let offset = if manifest.is_local() {
                Some(
                    tile.dx
                        .zip(tile.dy)
                        .ok_or_else(|| format!("missing offset for tile {name}"))?,
                )
            } else {
                None
            };
            let row = RegionTile {
                id,
                reads: tile.reads,
                offset,
            };
            if region.insert(label.to_owned(), row).is_some() {
                return Err("duplicate tile".into());
            }
            labels.push((name.to_owned(), label.to_owned()));
        }
        if lanes.len() != 1 || surfaces.len() > 1 {
            return Err("candidate crosses lanes or surfaces".into());
        }
        let lane = lanes.into_iter().next().unwrap().to_owned();
        Ok(Region {
            lane,
            labels,
            tiles: region,
        })
    }
}

impl RegionTile {
    pub(crate) fn offset(&self) -> (f64, f64) {
        self.offset.unwrap_or_default()
    }
    pub(crate) fn coordinates(&self, x: u32, y: u32) -> ResultBox<(f64, f64)> {
        let (dx, dy) = self.offset();
        let (gx, gy) = (f64::from(x) + dx, f64::from(y) + dy);
        if !gx.is_finite() || !gy.is_finite() {
            return Err("non-finite coordinates".into());
        }
        Ok((gx, gy))
    }
}
