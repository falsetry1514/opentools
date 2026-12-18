//! Sort one partition at a time for GeneMind, Custom and unordered multi-lane S4.

// ------------------
// 1. std
// ------------------
use std::fs;
use std::path::Path;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{ChipSummary, ChipWriter, ResultBox};
use crate::chip::{
    geometry::Bounds,
    partition::{self, Row},
    write::indexed_bgzf::IndexedBgzfWriter,
};
use crate::utils::progress;

impl ChipWriter<'_> {
    pub(super) fn write_sorted(&self, table: &Path) -> ResultBox<ChipSummary> {
        let offsets = self.chip.offsets.as_ref();
        let parts = table.with_extension("parts");
        fs::create_dir(&parts)?;

        let split = partition::split_tiles(
            self.input,
            &parts,
            Some(&self.chip.patterns),
            self.chip.platform,
            self.selected,
        )?;

        let mut out = IndexedBgzfWriter::create(table, self.cores)?;
        let bar = progress::sorting(split.count);
        let mut counts = std::collections::HashMap::new();
        let mut bounds = self.chip.physical_size_um.map(|_| Bounds::empty());

        for bucket in split.buckets() {
            let file = parts.join(bucket.to_string());
            let data = fs::read(&file)?;
            fs::remove_file(file)?;

            let groups = split.group(&data)?;
            for (label, mut rows) in groups {
                let key = label.to_owned();
                let offset = offsets
                    .map(|map| {
                        map.get(&key)
                            .copied()
                            .ok_or_else(|| format!("missing offset for tile_{key}"))
                    })
                    .transpose()?;

                write_tile(&mut out, &key, &mut rows, offset, bounds.as_mut())?;
                bar.inc(rows.len() as u64);
                if counts.insert(key, rows.len() as u64).is_some() {
                    return Err("duplicate tile".into());
                }
            }
        }

        if let Some(selected) = self.selected {
            for tile in selected {
                if !counts.contains_key(tile) {
                    return Err(format!("missing requested tile {tile}").into());
                }
            }
        }
        out.finish()?;
        fs::remove_dir(parts)?;
        bar.finish();

        Ok(ChipSummary {
            lane: split.lane,
            counts,
            width: split.width,
            bounds,
        })
    }
}

fn write_tile(
    out: &mut IndexedBgzfWriter,
    key: &str,
    rows: &mut [Row<'_>],
    offset: Option<(f64, f64)>,
    mut bounds: Option<&mut Bounds>,
) -> ResultBox<()> {
    out.start_tile(key)?;
    if !rows.is_sorted_by_key(|row| row.y) {
        rows.sort_by_key(|row| row.y);
    }
    for &Row { x, y, barcode } in rows.iter() {
        // Calibration needs whole-chip bounds. Persist only the original tile coordinates.
        if let Some(extent) = &mut bounds {
            let (dx, dy) = offset.unwrap_or_default();
            extent.include(f64::from(x) + dx, f64::from(y) + dy);
        }
        out.write_record(x, y, barcode)?;
    }
    Ok(())
}
