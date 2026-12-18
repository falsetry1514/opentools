//! Sort one partition at a time for GeneMind, Custom and unordered multi-lane S4.

// ------------------
// 1. std
// ------------------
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
use crate::{
    io::external_sort,
    utils::{progress, resources},
};

impl ChipWriter<'_> {
    pub(super) fn write_sorted(&self, table: &Path) -> ResultBox<ChipSummary> {
        let offsets = self.chip.offsets.as_ref();
        // Compressed FASTQ size is only a placement hint, never a rejection threshold.
        let scratch = resources::fastq_scratch(resources::parent(table), self.input.size()?)?;
        let parts = scratch.path();

        let split = partition::split_tiles(
            self.input,
            parts,
            Some(&self.chip.patterns),
            self.chip.platform,
            self.selected,
        )?;

        let mut out = IndexedBgzfWriter::create(table, self.cores)?;
        let bar = progress::sorting(split.count);
        let mut counts = std::collections::HashMap::new();
        let mut bounds = self.chip.physical_size_um.map(|_| Bounds::empty());

        let budget = external_sort::partition_budget();
        for bucket in split.buckets() {
            let file = parts.join(bucket.to_string());
            let mut current = None;
            let mut offset = (0., 0.);
            let mut count = 0u64;
            split.visit(&file, budget, |label, Row { x, y, barcode }| {
                if current != Some(label) {
                    if let Some(prev) = current {
                        counts.insert(String::from(prev), count);
                        bar.inc(count);
                    }
                    if counts.contains_key(label) {
                        return Err("duplicate tile".into());
                    }
                    offset = offsets
                        .map(|map| {
                            map.get(label)
                                .copied()
                                .ok_or_else(|| format!("missing offset for tile_{label}"))
                        })
                        .transpose()?
                        .unwrap_or_default();
                    out.start_tile(label)?;
                    current = Some(label);
                    count = 0;
                }
                if let Some(extent) = &mut bounds {
                    extent.include(f64::from(x) + offset.0, f64::from(y) + offset.1);
                }
                out.write_record(x, y, barcode)?;
                count += 1;
                Ok(())
            })?;
            if let Some(label) = current {
                counts.insert(label.to_owned(), count);
                bar.inc(count);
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
        scratch.close()?;
        bar.finish();

        Ok(ChipSummary {
            lane: split.lane,
            counts,
            width: split.width,
            bounds,
        })
    }
}
