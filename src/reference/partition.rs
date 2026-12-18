//! Fixed-width records: little-endian spot ID followed by the original barcode.
// ------------------
// 1. std
// ------------------
use std::{
    collections::BTreeMap,
    fs::File,
    io::{Read, Seek, Write},
    path::Path,
};

// ------------------
// 2. external crates
// ------------------
use tempfile::tempfile_in;

// ------------------
// 3. inner crate
// ------------------
use super::ResultBox;
use crate::chip::{
    spot_id,
    table::{ChipReader, ChipTable, Region},
};

pub(super) const PARTS: usize = 128;
const BUFFER: usize = 32 * 1024;
pub(super) type Layout = BTreeMap<String, (u64, u32, u32, u32, u32)>;
pub(super) type Buckets = Vec<Bucket>;

/// Only full buffers spill. The final block stays in memory until consumption.
#[derive(Default)]
pub(super) struct Bucket {
    tail: Vec<u8>,
    spill: Option<File>,
    written: usize,
}

impl Bucket {
    fn push(&mut self, dir: &Path, spot: u64, barcode: &[u8]) -> ResultBox<()> {
        // Power-of-two growth keeps the allocation within BUFFER for every stride.
        if self.tail.capacity() == 0 {
            self.tail.reserve_exact(1024);
        }
        if self.tail.len() + 8 + barcode.len() > BUFFER {
            if self.spill.is_none() {
                self.spill = Some(tempfile_in(dir)?);
            }
            self.spill.as_mut().unwrap().write_all(&self.tail)?;
            self.written += self.tail.len();
            self.tail.clear();
        }
        self.tail.extend_from_slice(&spot.to_le_bytes());
        self.tail.extend_from_slice(barcode);
        Ok(())
    }

    pub(super) fn read(self) -> ResultBox<Vec<u8>> {
        let Some(mut file) = self.spill else {
            return Ok(self.tail);
        };
        file.rewind()?;
        let mut bytes = Vec::with_capacity(self.written + self.tail.len());
        bytes.resize(self.written, 0);
        file.read_exact(&mut bytes)?;
        bytes.extend_from_slice(&self.tail);
        Ok(bytes)
    }
}

pub(super) fn extract(
    table: &ChipTable,
    region: &Region,
    dir: &Path,
) -> ResultBox<(Buckets, Layout, u64)> {
    let mut reader = ChipReader::open(&table.path)?;
    let mut buckets: Buckets = (0..PARTS).map(|_| Bucket::default()).collect();
    let mut layout = Layout::new();
    let mut total = 0;
    for (id, label) in &region.labels {
        let tile = region.tiles.get(label).ok_or("unexpected tile")?;
        reader.fetch(id)?;
        let mut bounds = None;
        while let Some(row) = reader.next_row()? {
            let line = std::str::from_utf8(row)?;
            let mut fields = line.split('\t');
            let (Some(name), Some(x), Some(y), Some(bc), None) = (
                fields.next(),
                fields.next(),
                fields.next(),
                fields.next(),
                fields.next(),
            ) else {
                return Err("expected four chip columns".into());
            };
            if name != id || bc.len() != table.info.barcode_length {
                return Err("unexpected chip record".into());
            }
            let (x, y) = (x.parse::<u32>()?, y.parse::<u32>()?);
            let spot = spot_id::encode(tile.id, x, y)?;
            let bucket = (crc32fast::hash(bc.as_bytes()) % PARTS as u32) as usize;
            buckets[bucket].push(dir, spot, bc.as_bytes())?;
            let (count, x0, x1, y0, y1) = bounds.get_or_insert((0u64, x, x, y, y));
            *count += 1;
            *x0 = (*x0).min(x);
            *x1 = (*x1).max(x);
            *y0 = (*y0).min(y);
            *y1 = (*y1).max(y);
            total += 1;
        }
        layout.insert(label.clone(), bounds.ok_or("missing tile records")?);
    }
    if total == 0 || total != region.tiles.values().map(|tile| tile.reads).sum::<u64>() {
        return Err("selected tile counts differ from chip manifest".into());
    }
    Ok((buckets, layout, total))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spill_retains_partial_block_and_order() {
        let dir = tempfile::tempdir().unwrap();
        for n in [0, 1, 2048, 2049, 4096, 4097, 16385] {
            let mut bucket = Bucket::default();
            let mut expected = Vec::new();
            for i in 0..n {
                bucket.push(dir.path(), i, b"ACGTNNTA").unwrap();
                expected.extend(i.to_le_bytes());
                expected.extend(b"ACGTNNTA");
            }
            assert!(bucket.tail.capacity() <= BUFFER);
            assert_eq!(bucket.spill.is_some(), n > 2048);
            assert_eq!(bucket.read().unwrap(), expected);
            assert_eq!(dir.path().read_dir().unwrap().count(), 0);
        }
    }
}
