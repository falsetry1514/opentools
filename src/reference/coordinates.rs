// ------------------
// 1. std
// ------------------
use std::collections::BTreeMap;

// ------------------
// 2. external crates
// ------------------
use parquet::data_type::ByteArray;

// ------------------
// 3. inner crate
// ------------------
use super::{Reference, ResultBox};
use crate::{
    barcode::collection::BarcodeCollection,
    chip::{spot_id, table::RegionTile},
};

#[derive(Default)]
pub(super) struct Counts {
    pub barcodes: u64,
    pub multi_barcodes: u64,
    pub multi_spots: u64,
    pub ambiguous: u64,
}
pub(super) struct Row {
    pub(super) spot: u64,
    pub(super) id: u32,
    pub(super) barcode: ByteArray,
    pub(super) gx: f64,
    pub(super) gy: f64,
    pub(super) n: i32,
}

pub(super) fn parse_spots(
    data: &ByteArray,
    width: usize,
    tiles: &BTreeMap<u32, &RegionTile>,
) -> ResultBox<Vec<Row>> {
    let stride = 8 + width;
    let records = data.data().chunks_exact(stride);
    if !records.remainder().is_empty() {
        return Err("truncated spot partition".into());
    }
    let mut rows = Vec::with_capacity(records.len());
    for (i, record) in records.enumerate() {
        let spot = u64::from_le_bytes(record[..8].try_into()?);
        let (id, x, y) = spot_id::decode(spot);
        let tile = tiles.get(&id).ok_or("unexpected tile")?;
        let (gx, gy) = tile.coordinates(x, y)?;
        rows.push(Row {
            spot,
            id,
            barcode: data.slice(i * stride + 8, width),
            gx,
            gy,
            n: 0,
        });
    }
    Ok(rows)
}

impl Reference {
    pub(super) fn group_barcodes(
        &self,
        rows: &mut [Row],
        counts: &mut Counts,
        barcodes: &mut Option<BarcodeCollection>,
    ) -> ResultBox<()> {
        rows.sort_unstable_by(|a, b| (a.barcode.data(), a.spot).cmp(&(b.barcode.data(), b.spot)));
        for same in rows.chunk_by_mut(|a, b| a.barcode == b.barcode) {
            let n = same.len();
            let barcode = same[0].barcode.data();
            if let Some(collection) = barcodes {
                collection
                    .push(barcode)
                    .map_err(|_| "invalid barcode in chip")?;
            } else if barcode.contains(&b'N') {
                counts.ambiguous += 1;
            }
            counts.barcodes += 1;
            if n > 1 {
                counts.multi_barcodes += 1;
                counts.multi_spots += n as u64;
            }

            for row in same {
                row.n = i32::try_from(n)?;
            }
        }
        Ok(())
    }
}
