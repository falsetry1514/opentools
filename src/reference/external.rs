//! Large CRC buckets must still form one Parquet row group. Replay compact
//! spot IDs and barcode runs one column at a time, even for a single huge key.
// ------------------
// 1. std
// ------------------
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufReader, BufWriter, Read, Seek, Write},
    path::Path,
};

// ------------------
// 2. external crates
// ------------------
use parquet::data_type::{ByteArray, ByteArrayType, DoubleType, Int32Type, Int64Type};
use tempfile::tempfile_in;

// ------------------
// 3. inner crate
// ------------------
use super::{Counts, ResultBox, codec, parquet::Writer, partition::Bucket};
use crate::{
    barcode::collection::BarcodeCollection,
    chip::{calibration::Calibration, spot_id, table::RegionTile},
    io::external_sort,
    utils::resources,
};

pub(super) struct SortedGroup {
    spots: File,
    keys: File,
    width: usize,
    rows: usize,
}

impl SortedGroup {
    pub(super) fn build(
        part: Bucket,
        dir: &Path,
        width: usize,
        budget: usize,
        counts: &mut Counts,
        barcodes: &mut Option<BarcodeCollection>,
    ) -> ResultBox<Self> {
        let stride = codec::stride(width);
        let packed = codec::packed_len(width);
        let rows = part.bytes() / stride;
        resources::require_space(dir, 8 * rows as u64)?;
        eprintln!("External reference sort: {rows} records, {budget} byte workspace");
        let input = part.into_file(dir)?;
        let mut spots = BufWriter::with_capacity(1 << 18, tempfile_in(dir)?);
        let mut keys = BufWriter::with_capacity(1 << 18, tempfile_in(dir)?);
        let mut finish = |barcode: &[u8], n: usize| -> ResultBox<()> {
            let mut buf = [0; 64];
            codec::decode(barcode, &mut buf[..width])?;
            let length = counts.record(&buf[..width], n, barcodes)?;
            keys.write_all(barcode)?;
            keys.write_all(&length.to_le_bytes())?;
            Ok(())
        };
        let mut current = Vec::with_capacity(packed);
        let mut n = 0;
        external_sort::stable(
            input,
            stride,
            budget,
            |row| {
                let mut key = [0u8; codec::MAX_PACKED];
                key[..packed].copy_from_slice(&row[8..]);
                (key, u64::from_le_bytes(row[..8].try_into().unwrap()))
            },
            |row| {
                if current != row[8..] {
                    if n != 0 {
                        finish(&current, n)?;
                    }
                    current.clear();
                    current.extend_from_slice(&row[8..]);
                    n = 0;
                }
                n += 1;
                spots.write_all(&row[..8])?;
                Ok(())
            },
        )?;
        if n != 0 {
            finish(&current, n)?;
        }
        Ok(Self {
            spots: spots.into_inner()?,
            keys: keys.into_inner()?,
            rows,
            width,
        })
    }

    pub(super) fn spots<T>(
        &mut self,
        mut convert: impl FnMut(u64) -> ResultBox<T>,
        mut batch: impl FnMut(&[T]) -> ResultBox<()>,
    ) -> ResultBox<()> {
        self.spots.rewind()?;
        let mut file = BufReader::with_capacity(1 << 18, &self.spots);
        let mut values = Vec::with_capacity(16384);
        for _ in 0..self.rows {
            let mut bytes = [0; 8];
            file.read_exact(&mut bytes)?;
            values.push(convert(u64::from_le_bytes(bytes))?);
            if values.len() == 16384 {
                batch(&values)?;
                values.clear();
            }
        }
        if !values.is_empty() {
            batch(&values)?;
        }
        Ok(())
    }

    pub(super) fn keys<T: Clone>(
        &mut self,
        convert: impl Fn(&[u8], i32) -> T,
        mut batch: impl FnMut(&[T]) -> ResultBox<()>,
    ) -> ResultBox<()> {
        self.keys.rewind()?;
        let mut file = BufReader::with_capacity(1 << 18, &self.keys);
        let mut key = vec![0; codec::packed_len(self.width)];
        let mut ascii = vec![0; self.width];
        let mut values = Vec::with_capacity(16384);
        let mut left = self.rows;
        while left > 0 {
            file.read_exact(&mut key)?;
            let mut bytes = [0; 4];
            file.read_exact(&mut bytes)?;
            let n = i32::from_le_bytes(bytes);
            let mut remaining = usize::try_from(n)?;
            if remaining == 0 || remaining > left {
                return Err("invalid barcode run length".into());
            }
            left -= remaining;
            codec::decode(&key, &mut ascii)?;
            let value = convert(&ascii, n);
            while remaining > 0 {
                let take = remaining.min(16384 - values.len());
                values.resize(values.len() + take, value.clone());
                remaining -= take;
                if values.len() == 16384 {
                    batch(&values)?;
                    values.clear();
                }
            }
        }
        if !values.is_empty() {
            batch(&values)?;
        }
        Ok(())
    }

    pub(super) fn write(
        mut self,
        file: &mut Writer,
        tiles: &BTreeMap<u32, &RegionTile>,
        calibration: &Calibration,
    ) -> ResultBox<()> {
        let mut group = file.next_row_group()?;
        macro_rules! column {
            ($kind:ty,$source:ident,$convert:expr) => {{
                let mut col = group.next_column()?.ok_or("missing Parquet column")?;
                self.$source($convert, |values| {
                    col.typed::<$kind>().write_batch(values, None, None)?;
                    Ok(())
                })?;
                col.close()?;
            }};
        }
        column!(Int64Type, spots, |s| Ok(s as i64));
        column!(Int32Type, spots, |s| Ok(spot_id::decode(s).0 as i32));
        column!(ByteArrayType, keys, |bc, _| ByteArray::from(bc.to_vec()));
        for axis in 0..2 {
            column!(DoubleType, spots, |s| {
                let (id, x, y) = spot_id::decode(s);
                let (gx, gy) = tiles.get(&id).ok_or("unexpected tile")?.coordinates(x, y)?;
                Ok(calibration.micrometers(axis, if axis == 0 { gx } else { gy }))
            });
        }
        column!(Int32Type, keys, |_, n| n);
        group.close()?;
        Ok(())
    }
}
