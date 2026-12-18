// ------------------
// 1. std
// ------------------
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
};

// ------------------
// 2. external crates
// ------------------
use chrono::Local;

// ------------------
// 3. inner crate
// ------------------
use super::schema::{ChipManifest, Layout, Positions, Space, TileInfo};
use crate::{
    chip::{Chip, ChipType, ResultBox, write::ChipSummary},
    utils::position::Position,
};

impl ChipManifest {
    pub(crate) fn new(
        id: &str,
        chip: &Chip,
        positions: &[Position],
        summary: ChipSummary,
    ) -> ResultBox<Self> {
        let s4 = chip.platform == ChipType::IlluminaS4;
        let local = chip.offsets.is_some();
        let mut lanes = BTreeSet::new();
        let mut tiles = BTreeMap::new();
        let n_spots = summary.counts.values().sum();
        for (name, reads) in summary.counts {
            let (key, label, lane) = if s4 {
                let lane = name[..1].to_owned();
                lanes.insert(lane.clone());
                (name.clone(), name[1..].to_owned(), Some(lane))
            } else {
                (
                    chip.patterns.tile_id(&summary.lane, &name)?.to_string(),
                    name.clone(),
                    None,
                )
            };
            let shift = chip.tile_offset(&name)?;
            let tile = TileInfo {
                name,
                label,
                reads,
                lane,
                dx: shift.map(|v| v.0),
                dy: shift.map(|v| v.1),
            };
            if tiles.insert(key, tile).is_some() {
                return Err("duplicate tile ID".into());
            }
        }
        let lane = if !s4 {
            Some(summary.lane)
        } else if lanes.len() == 1 {
            lanes.first().cloned()
        } else {
            None
        };
        let layout = Self::layout(chip, lanes, summary.bounds.map(|b| b.0))?;
        let barcode_pos = match positions {
            [p] => Positions::One(p.to_string()),
            ps => Positions::Many(ps.iter().map(ToString::to_string).collect()),
        };
        Ok(Self {
            version: Self::VERSION,
            spot_id_encoding: crate::chip::spot_id::ENCODING.into(),
            chip_id: id.to_owned(),
            columns: Self::COLUMNS.map(String::from).to_vec(),
            tile_encoding: Some(
                if s4 {
                    "lane * 10000 + surface * 1000 + swath * 100 + tile"
                } else {
                    "row * 1000 + column"
                }
                .into(),
            ),
            coordinate_space: Some(if local {
                Space::TileLocal
            } else {
                Space::Global
            }),
            raw_coordinate_space: local.then_some(Space::TileLocal),
            offset_file: chip
                .offset_file
                .as_ref()
                .and_then(|p| p.file_name())
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_else(|| {
                    if s4 {
                        "openst_coordinate_system.csv".into()
                    } else {
                        String::new()
                    }
                }),
            barcode_pos: Some(barcode_pos),
            barcode_length: summary.width,
            n_tiles: tiles.len(),
            tiles,
            n_spots,
            lane,
            layout,
        })
    }

    fn layout(chip: &Chip, lanes: BTreeSet<String>, extent: Option<[f64; 4]>) -> ResultBox<Layout> {
        let lane_pattern = chip.patterns.lane_pattern.clone();
        let tile_pattern = chip.patterns.tile_pattern.clone();
        Ok(match chip.platform {
            ChipType::IlluminaS4 => Layout::S4 {
                lanes,
                scale_factor: chip.scale_factor,
            },
            ChipType::GeneMind => Layout::GeneMind {
                lane_pattern,
                tile_pattern,
                scale_factor: chip.scale_factor.ok_or("missing scale")?,
            },
            ChipType::Custom => {
                let (width_um, height_um) = chip.physical_size_um.ok_or("missing physical size")?;
                let (bounds, global_bounds) = if chip.offsets.is_some() {
                    (None, extent)
                } else {
                    (extent, None)
                };
                Layout::Custom {
                    lane_pattern,
                    tile_pattern,
                    width_um,
                    height_um,
                    bounds,
                    global_bounds,
                }
            }
        })
    }

    pub fn save(&self, dest: &Path) -> ResultBox<()> {
        if matches!(self.layout, Layout::S4 { .. }) {
            let total = self.n_spots;
            let width = self.barcode_length;
            fs::write(
                dest.join("barcode_stats.tsv"),
                format!(
                    "metric\tvalue\ntotal_records\t{total}\ntile_count\t{}\nbarcode_len\t{width}\ncompleted_at\t{}\n",
                    self.n_tiles,
                    Local::now().to_rfc3339()
                ),
            )?;
        }
        fs::write(
            dest.join("chip.json"),
            serde_json::to_string_pretty(self)? + "\n",
        )?;
        Ok(())
    }
}
