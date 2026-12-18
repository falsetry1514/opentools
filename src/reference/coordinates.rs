// ------------------
// 1. std
// ------------------
use std::collections::BTreeMap;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{Reference, ResultBox, codec};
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
pub(super) struct Row<'a> {
    pub(super) spot: u64,
    pub(super) id: u32,
    pub(super) barcode: &'a [u8],
    pub(super) gx: f64,
    pub(super) gy: f64,
    pub(super) n: i32,
}

pub(super) fn parse_spots<'a>(
    data: &'a [u8],
    width: usize,
    tiles: &BTreeMap<u32, &RegionTile>,
) -> ResultBox<Vec<Row<'a>>> {
    let stride = codec::stride(width);
    let records = data.chunks_exact(stride);
    if !records.remainder().is_empty() {
        return Err("truncated spot partition".into());
    }
    let mut rows = Vec::with_capacity(records.len());
    for record in records {
        let spot = u64::from_le_bytes(record[..8].try_into()?);
        let (id, x, y) = spot_id::decode(spot);
        let tile = tiles.get(&id).ok_or("unexpected tile")?;
        let (gx, gy) = tile.coordinates(x, y)?;
        rows.push(Row {
            spot,
            id,
            barcode: &record[8..],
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
        rows.sort_unstable_by(|a, b| (a.barcode, a.spot).cmp(&(b.barcode, b.spot)));
        let mut buf = [0; 64];
        for same in rows.chunk_by_mut(|a, b| a.barcode == b.barcode) {
            let n = same.len();
            let barcode = &mut buf[..self.width];
            codec::decode(same[0].barcode, barcode)?;
            let n = counts.record(barcode, n, barcodes)?;
            for row in same {
                row.n = n;
            }
        }
        Ok(())
    }
}

impl Counts {
    pub(super) fn record(
        &mut self,
        barcode: &[u8],
        n: usize,
        barcodes: &mut Option<BarcodeCollection>,
    ) -> ResultBox<i32> {
        let length = i32::try_from(n)?;
        if let Some(collection) = barcodes {
            collection
                .push(barcode)
                .map_err(|_| "invalid barcode in chip")?;
        } else if barcode.contains(&b'N') {
            self.ambiguous += 1;
        }
        self.barcodes += 1;
        if n > 1 {
            self.multi_barcodes += 1;
            self.multi_spots += n as u64;
        }

        Ok(length)
    }
}
