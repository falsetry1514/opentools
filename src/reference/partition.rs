//! Fixed-width records: little-endian spot ID followed by the order-preserving packed barcode.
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
use tempfile::{NamedTempFile, TempPath, tempfile_in};

// ------------------
// 3. inner crate
// ------------------
use super::{ResultBox, codec};
use crate::chip::{
    spot_id,
    table::{ChipReader, ChipTable, Region},
};

pub(super) const PARTS: usize = 128;
const BUFFER: usize = 32 * 1024;
pub(super) type Layout = BTreeMap<String, (u64, u32, u32, u32, u32)>;
pub(super) type Buckets = Vec<Bucket>;

/// Each bucket retains at most BUFFER bytes until the export stage.
pub(super) fn scratch_bytes(region: &Region, width: usize) -> ResultBox<u64> {
    let n = region
        .tiles
        .values()
        .try_fold(0u64, |n, t| n.checked_add(t.reads))
        .ok_or("spot count overflow")?;
    let bytes = n
        .checked_mul(codec::stride(width) as u64)
        .ok_or("scratch size overflow")?;
    Ok(bytes.saturating_sub((PARTS * BUFFER) as u64))
}

/// Only full buffers spill. The final block stays in memory until consumption.
#[derive(Default)]
pub(super) struct Bucket {
    tail: Vec<u8>,
    spill: Option<File>,
    closed: Option<TempPath>,
    reopen: bool,
    written: usize,
}

impl Bucket {
    fn push(&mut self, dir: &Path, spot: u64, barcode: &[u8]) -> ResultBox<()> {
        let mut packed = [0; codec::MAX_PACKED];
        let barcode = codec::encode(barcode, &mut packed)?;
        // Power-of-two growth keeps the allocation within BUFFER for every stride.
        if self.tail.capacity() == 0 {
            self.tail.reserve_exact(1024);
        }
        if self.tail.len() + 8 + barcode.len() > BUFFER {
            if let Some(path) = &self.closed {
                File::options()
                    .append(true)
                    .open(path)?
                    .write_all(&self.tail)?;
            } else if self.reopen {
                let mut file = NamedTempFile::new_in(dir)?;
                file.write_all(&self.tail)?;
                self.closed = Some(file.into_temp_path());
            } else {
                if self.spill.is_none() {
                    self.spill = Some(tempfile_in(dir)?);
                }
                self.spill.as_mut().unwrap().write_all(&self.tail)?;
            }
            self.written += self.tail.len();
            self.tail.clear();
        }
        self.tail.extend_from_slice(&spot.to_le_bytes());
        self.tail.extend_from_slice(barcode);
        Ok(())
    }

    pub(super) fn bytes(&self) -> usize {
        self.written + self.tail.len()
    }

    pub(super) fn into_file(self, dir: &Path) -> ResultBox<File> {
        let mut file = match (&self.closed, self.spill) {
            (Some(path), _) => File::options().read(true).write(true).open(path)?,
            (_, Some(file)) => file,
            _ => tempfile_in(dir)?,
        };
        file.seek(std::io::SeekFrom::End(0))?;
        file.write_all(&self.tail)?;
        Ok(file)
    }

    pub(super) fn read(self) -> ResultBox<Vec<u8>> {
        let mut file = match (&self.closed, self.spill) {
            (Some(path), _) => File::open(path)?,
            (_, Some(file)) => file,
            _ => return Ok(self.tail),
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
    let keep = crate::utils::resources::file_budget();
    let mut buckets: Buckets = (0..PARTS)
        .map(|i| Bucket {
            reopen: i >= keep,
            ..Bucket::default()
        })
        .collect();
    let mut layout = Layout::new();
    let mut total = 0;
    for (id, label) in &region.labels {
        let tile = region.tiles.get(label).ok_or("unexpected tile")?;
        reader.fetch(id)?;
        let mut bounds = None;
        while let Some(row) = reader.next_row()? {
            let record = crate::chip::table::parse_row(row, id, table.info.barcode_length)?;
            let (x, y) = record.coordinates()?;
            let bc = record.barcode;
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
        for reopen in [true, false] {
            let limit = (BUFFER / codec::stride(8)) as u64;
            for n in [0, 1, limit, limit + 1, 2 * limit, 2 * limit + 1, 16385] {
                let mut bucket = Bucket {
                    reopen,
                    ..Bucket::default()
                };
                let mut expected = Vec::new();
                for i in 0..n {
                    bucket.push(dir.path(), i, b"ACGTNNTA").unwrap();
                    expected.extend(i.to_le_bytes());
                    expected.extend([7, 118, 20]);
                }
                assert!(bucket.tail.capacity() <= BUFFER);
                assert_eq!(bucket.spill.is_some() || bucket.closed.is_some(), n > limit);
                assert_eq!(bucket.read().unwrap(), expected);
                assert_eq!(dir.path().read_dir().unwrap().count(), 0);
            }
        }
    }
    #[test]
    fn external_barcode_counts_cross_runs_and_column_batches() {
        use super::super::{Counts, external::SortedGroup};
        let dir = tempfile::tempdir().unwrap();
        for reopen in [false, true] {
            let mut part = Bucket {
                reopen,
                ..Default::default()
            };
            for i in (0..40001).rev() {
                part.push(dir.path(), i, if i == 7 { b"AA" } else { b"TN" })
                    .unwrap();
            }
            let mut counts = Counts::default();
            let mut group =
                SortedGroup::build(part, dir.path(), 2, 32768, &mut counts, &mut None).unwrap();
            assert_eq!(
                (counts.barcodes, counts.ambiguous, counts.multi_spots),
                (2, 1, 40000)
            );
            let mut lengths = Vec::new();
            group
                .keys(
                    |bc, n| {
                        assert_eq!(bc, if n == 1 { b"AA" } else { b"TN" });
                        n
                    },
                    |batch| {
                        lengths.extend_from_slice(batch);
                        Ok(())
                    },
                )
                .unwrap();
            assert_eq!(lengths.len(), 40001);
            assert_eq!(lengths[0], 1);
            assert!(lengths[1..].iter().all(|&n| n == 40000));
            let mut spots = Vec::new();
            group
                .spots(Ok, |batch| {
                    spots.extend_from_slice(batch);
                    Ok(())
                })
                .unwrap();
            assert_eq!(spots[0], 7);
            assert!(spots[1..].is_sorted());
        }
    }
}
