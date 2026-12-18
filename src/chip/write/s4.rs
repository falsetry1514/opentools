//! Stream ordered Illumina reads into the reusable, Tabix-indexed chip table.

// ------------------
// 1. std
// ------------------
use std::collections::HashMap;
use std::path::Path;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{
    ChipSummary, ChipType, ChipWriter, ResultBox, indexed_bgzf::IndexedBgzfWriter, progress,
    reads::SpotReader,
};

#[derive(Debug, thiserror::Error)]
#[error("unordered S4 input")]
pub(super) struct Unordered;

impl ChipWriter<'_> {
    pub(super) fn stream(&self, output: &Path) -> ResultBox<ChipSummary> {
        let selected = self.selected;
        let offsets = self.chip.offsets.as_ref().ok_or("missing S4 offsets")?;
        let mut reader = SpotReader::new(ChipType::IlluminaS4, Some(&self.chip.patterns), selected);
        let threads = self.cores;
        let mut out = IndexedBgzfWriter::create(output, threads)?;
        let size = self.input.size()?;
        let bar = progress::bytes("FASTQ / BGZF + TBI", size);
        let mut current_reads = 0u64;
        let mut counts = HashMap::new();
        let mut current = String::new();
        let mut last_y = 0;

        reader.read(self.input, &bar, |spot| {
            let key = spot.address.key;
            if current != key {
                // check run-level order
                if counts.contains_key(key) {
                    return Err(Unordered.into());
                }

                if !current.is_empty() {
                    counts.insert(std::mem::take(&mut current), current_reads);
                }
                if !offsets.contains_key(key) {
                    return Err(format!("missing S4 offset for {key}").into());
                }
                out.start_tile(key)?;
                current.push_str(key);
                current_reads = 0;

                last_y = 0;
            }

            // check order
            let (x, y) = (spot.address.x, spot.address.y);
            if y < last_y {
                return Err(Unordered.into());
            }

            last_y = y;
            out.write_record(x, y, spot.barcode)?;
            current_reads += 1;
            Ok(())
        })?;

        if !current.is_empty() {
            counts.insert(current, current_reads);
        }
        if counts.is_empty() {
            return Err("empty input or no requested S4 tiles".into());
        }

        if let Some(requested) = selected {
            for tile in requested {
                if !counts.contains_key(tile) {
                    return Err(format!("missing requested tile {tile}").into());
                }
            }
        }

        out.finish()?;
        bar.finish_with_message(format!("{} reads", reader.count()));

        Ok(ChipSummary {
            counts,
            width: reader.width(),
            lane: String::new(),
            bounds: None,
        })
    }
}
