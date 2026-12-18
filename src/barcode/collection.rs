//! Fixed-width construction buffer. Store the OTBC planes once per row.
// ------------------
// 1. std
// ------------------
use std::cmp::Ordering;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{codec::ALPHABET, packed::Packed};
use crate::utils::error::AppError;

#[derive(Default)]
pub(crate) struct BarcodeCollection {
    width: usize,
    rows: Vec<[u32; 3]>,
}

// Position zero is the least significant bit. Only decode the first unequal
// position. The OTBC digit order (ATCGN) differs from the ASCII sort order.
fn compare(a: &[u32; 3], b: &[u32; 3]) -> Ordering {
    let diff = (a[0] ^ b[0]) | (a[1] ^ b[1]) | (a[2] ^ b[2]);
    if diff == 0 {
        return Ordering::Equal;
    }
    let pos = diff.trailing_zeros();
    let base = |p: &[u32; 3]| {
        let digit = ((p[0] >> pos) & 1) | (((p[1] >> pos) & 1) << 1) | (((p[2] >> pos) & 1) << 2);
        ALPHABET[digit as usize]
    };
    base(a).cmp(&base(b))
}

impl BarcodeCollection {
    pub(crate) fn push(&mut self, seq: &[u8]) -> Result<(), AppError> {
        let barcode = Packed::from_ascii(seq)
            .ok_or_else(|| AppError::CommandError("invalid barcode".into()))?;
        if self.rows.is_empty() {
            self.width = barcode.len();
        }
        if self.width != barcode.len() || self.rows.len() == u32::MAX as usize {
            return Err(AppError::CommandError(
                "invalid barcode count or width".into(),
            ));
        }
        self.rows.push(barcode.words());
        Ok(())
    }

    pub(crate) fn width(&self) -> usize {
        self.width
    }
    pub(crate) fn len(&self) -> usize {
        self.rows.len()
    }
    pub(crate) fn words(&self, i: usize) -> [u32; 3] {
        self.rows[i]
    }
    pub(crate) fn iter(&self) -> impl Iterator<Item = Packed> + '_ {
        self.rows
            .iter()
            .map(|&words| Packed::from_words(words, self.width))
    }

    /// Each reference barcode belongs to exactly one CRC32 group.
    pub(crate) fn sort_groups(&mut self) {
        self.rows.sort_unstable_by(compare);
    }

    pub(crate) fn sort_and_dedup(&mut self) {
        self.sort_groups();
        self.rows.dedup();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ascii_order_and_duplicates_at_every_position() {
        for width in 2..=32 {
            let mut input = Vec::new();
            for pos in 0..width {
                for base in b"TNGCA" {
                    let mut seq = vec![b'C'; width];
                    seq[pos] = *base;
                    input.push(seq);
                }
            }
            let mut rows = BarcodeCollection::default();
            for seq in &input {
                rows.push(seq).unwrap();
            }
            input.sort();
            input.dedup();
            rows.sort_and_dedup();
            assert_eq!(rows.len(), input.len());
            for (seq, p) in input.iter().zip(rows.iter()) {
                assert_eq!(seq.as_slice(), &p.to_ascii()[..width]);
            }
        }
    }
}
