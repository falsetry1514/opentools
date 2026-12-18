// ------------------
// 1. std
// ------------------
use std::{
    io::{self, Write},
    ops::Deref,
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
// (none)

/// Cumulative offsets in a dense prefix directory. The last offset is the row count.
pub(crate) struct Dense(Vec<u32>);
impl Dense {
    pub(crate) fn build(buckets: usize, keys: impl Iterator<Item = usize>) -> Self {
        let mut offsets = vec![0u32; buckets + 1];
        for key in keys {
            offsets[key + 1] += 1;
        }
        for i in 1..=buckets {
            offsets[i] += offsets[i - 1];
        }
        Self(offsets)
    }

    /// During stable scatter, consumed start offsets become end offsets.
    /// Restore the leading zero and sentinel without allocating another directory.
    pub(crate) fn scatter(
        &mut self,
        keys: impl Iterator<Item = usize>,
        mut write: impl FnMut(usize, usize),
    ) {
        for (source, bucket) in keys.enumerate() {
            let cursor = &mut self.0[bucket];
            write(source, *cursor as usize);
            *cursor += 1;
        }
        self.0.rotate_right(1);
        self.0[0] = 0;
    }

    pub(crate) fn from_offsets(v: Vec<u32>, count: u32) -> Option<Self> {
        (v.first() == Some(&0) && v.last() == Some(&count) && v.windows(2).all(|w| w[0] <= w[1]))
            .then_some(Self(v))
    }
    #[inline]
    pub(crate) fn range(&self, key: usize) -> std::ops::Range<usize> {
        self.0[key] as usize..self.0[key + 1] as usize
    }
}
impl Deref for Dense {
    type Target = [u32];
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

/// Sparse bin counts encoded as runs, followed by CRC32, byte length and signature.
#[derive(Default)]
pub(crate) struct SparseWriter {
    bytes: Vec<u8>,
    current: u32,
    count: u64,
}
impl SparseWriter {
    // Bin sizes use one byte in the common case. Zero introduces an empty
    // range and 255 introduces a large count. No dense 2 GiB offset array.
    fn advance(&mut self, key: u32) {
        if self.count != 0 {
            if self.count < 255 {
                self.bytes.push(self.count as u8)
            } else {
                self.bytes.push(255);
                self.bytes.extend(self.count.to_le_bytes());
            }
            self.current += 1;
        }
        if key > self.current {
            self.bytes.push(0);
            self.bytes.extend((key - self.current).to_le_bytes());
        }
        self.current = key;
        self.count = 0;
    }

    pub(crate) fn record(&mut self, key: u32) -> Result<(), &'static str> {
        if key != self.current {
            if key < self.current {
                return Err("unordered tile index");
            }
            self.advance(key);
        }
        self.count += 1;
        Ok(())
    }
    pub(crate) fn finish(
        mut self,
        bins: u32,
        out: &mut impl Write,
        magic: &[u8; 8],
    ) -> io::Result<()> {
        self.advance(bins);
        out.write_all(&self.bytes)?;
        out.write_all(&crc32fast::hash(&self.bytes).to_le_bytes())?;
        out.write_all(&(self.bytes.len() as u64).to_le_bytes())?;
        out.write_all(magic)
    }
}

pub(crate) fn next_bin(
    input: &mut &[u8],
    key: &mut u32,
    limit: u32,
) -> Result<Option<u64>, &'static str> {
    while let Some((&code, tail)) = input.split_first() {
        *input = tail;
        if *key >= limit {
            return Err("excess tile bins");
        }
        match code {
            0 => {
                *key = key
                    .checked_add(u32::from_le_bytes(take(input)?))
                    .ok_or("invalid tile bin skip")?
            }
            255 => return Ok(Some(u64::from_le_bytes(take(input)?))),
            n => return Ok(Some(u64::from(n))),
        }
    }
    Ok(None)
}
fn take<const N: usize>(input: &mut &[u8]) -> Result<[u8; N], &'static str> {
    let (bytes, rest) = input
        .split_first_chunk::<N>()
        .ok_or("truncated tiles.index directory")?;
    *input = rest;
    Ok(*bytes)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sparse_runs_and_extended_counts() {
        let mut writer = SparseWriter::default();
        writer.record(1).unwrap();
        for _ in 0..255 {
            writer.record(3).unwrap();
        }
        assert!(writer.record(2).is_err());
        let mut out = vec![];
        writer.finish(6, &mut out, b"12345678").unwrap();
        let mut data = &out[..out.len() - 20];
        let mut key = 0;
        for (k, n) in [(1, 1), (3, 255)] {
            assert_eq!(next_bin(&mut data, &mut key, 6), Ok(Some(n)));
            assert_eq!(key, k);
            key += 1;
        }
        assert_eq!(next_bin(&mut data, &mut key, 6), Ok(None));
        assert_eq!(key, 6);
        assert!(next_bin(&mut &[255][..], &mut 0, 6).is_err());
    }
    #[test]
    fn dense_offsets_must_cover_all_rows_in_order() {
        assert!(Dense::from_offsets(vec![0, 2, 1, 3], 3).is_none());
        assert!(Dense::from_offsets(vec![0, 1], 2).is_none());
        assert_eq!(Dense::build(3, [0, 2, 2].into_iter()).range(2), 1..3);
    }
}
