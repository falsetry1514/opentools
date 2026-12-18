//! Full-chip reverse membership. The record order is (bin, barcode, tile).
// ------------------
// 1. std
// ------------------
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use serde::{Deserialize, Serialize};

// ------------------
// 3. inner crate
// ------------------
use crate::chip::{ResultBox, geometry::Tile, table::ChipTable};

mod build;
mod codec;
mod directory;
mod query;
mod sort;
mod writer;

pub(crate) use build::build;
pub(crate) use query::scores;

const MAGIC: &[u8; 8] = b"OTTILE02";
const LEGACY: &[u8; 8] = b"OTTILE01";

pub(crate) fn path(table: &ChipTable) -> PathBuf {
    table.path.with_file_name("tiles.index")
}

pub(crate) fn validate(table: &ChipTable) -> ResultBox<()> {
    let m = &table.info;
    if !(2..=64).contains(&m.barcode_length) || !(1..=1 << 20).contains(&m.tiles.len()) {
        return Err("tiles.index requires 2–64 bp barcodes and 1–1048576 tiles".into());
    }
    if m.chip_id.is_empty()
        || m.n_tiles != m.tiles.len()
        || m.tiles
            .values()
            .try_fold(0u64, |n, t| n.checked_add(t.reads))
            != Some(m.n_spots)
    {
        return Err("inconsistent chip ID or totals".into());
    }
    Ok(())
}

#[derive(Serialize, Deserialize, PartialEq)]
struct Header {
    chip_id: String,
    version: u8,
    width: usize,
    #[serde(default)]
    params: Option<codec::Parameters>,
    tiles: Vec<(String, u64)>,
}

impl Header {
    fn new(table: &ChipTable, tiles: &[Tile]) -> Self {
        let m = &table.info;
        Self {
            chip_id: m.chip_id.clone(),
            version: m.version,
            width: m.barcode_length,
            params: Some(codec::Parameters::choose(
                m.barcode_length,
                m.n_spots,
                m.n_tiles,
            )),
            tiles: tiles
                .iter()
                .map(|t| (t.id.clone(), m.tiles[&t.tile_id.to_string()].reads))
                .collect(),
        }
    }
}
