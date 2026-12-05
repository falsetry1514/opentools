//! Three-bitplane representation of a barcode up to 32 bp.
//!
//! The indexed implementation uses `A/T/C/G/N` as digits 0..4 and stores each
//! barcode in three `u32` words (one bitplane per digit bit).  Two barcodes can
//! then be compared with a handful of bit operations instead of a per-base
//! loop.  `N` (digit 4) has only the third bit set, so its base bits are zero
//! and the `known` mask can be derived from the N planes.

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
// (none)

pub(crate) const MAX_BARCODE_LEN: usize = 32;
pub(crate) const MAX_PREFIX_LEN: usize = 12;
pub(crate) const ALPHABET: [u8; 5] = *b"ATCGN";

/// A barcode packed into three bitplanes plus its actual length.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct Packed {
    words: [u32; 3],
    len: usize,
}

impl Packed {
    /// Parse an uppercase `A/T/C/G/N` barcode of length `1..=32`.
    pub(crate) fn from_ascii(bytes: &[u8]) -> Option<Self> {
        if bytes.is_empty() || bytes.len() > MAX_BARCODE_LEN {
            return None;
        }

        let mut words = [0u32; 3];
        for (pos, &base) in bytes.iter().enumerate() {
            let digit = ALPHABET.iter().position(|&candidate| candidate == base)? as u8;
            for (plane, word) in words.iter_mut().enumerate() {
                *word |= u32::from((digit >> plane) & 1) << pos;
            }
        }

        Some(Self {
            words,
            len: bytes.len(),
        })
    }

    /// Reconstruct a barcode from its persisted words and length.
    #[inline]
    pub(crate) fn from_words(words: [u32; 3], len: usize) -> Self {
        Self { words, len }
    }

    /// Return the three persisted words.
    #[inline]
    pub(crate) fn words(self) -> [u32; 3] {
        self.words
    }

    #[inline]
    pub(crate) fn len(self) -> usize {
        self.len
    }

    /// Reconstruct one digit (0..4) at `pos`.
    #[inline]
    pub(crate) fn base(self, pos: usize) -> u8 {
        (((self.words[0] >> pos) & 1)
            | (((self.words[1] >> pos) & 1) << 1)
            | (((self.words[2] >> pos) & 1) << 2)) as u8
    }

    /// Render the barcode back to uppercase ASCII.  Only `[..len]` is valid.
    pub(crate) fn to_ascii(self) -> [u8; MAX_BARCODE_LEN] {
        let mut out = [0u8; MAX_BARCODE_LEN];
        for pos in 0..self.len {
            out[pos] = ALPHABET[self.base(pos) as usize];
        }
        out
    }

    /// The base-5 key of `prefix_len` positions starting at `start`.
    pub(crate) fn prefix(self, start: usize, prefix_len: usize) -> usize {
        (start..start + prefix_len).fold(0, |key, pos| 5 * key + usize::from(self.base(pos)))
    }

    /// Write `prefix_len` digits starting at `start` into `out`.
    pub(crate) fn write_prefix_digits(self, start: usize, out: &mut [u8]) {
        for (offset, slot) in out.iter_mut().enumerate() {
            *slot = self.base(start + offset);
        }
    }

    #[inline]
    fn valid_mask(self) -> u32 {
        if self.len() == MAX_BARCODE_LEN {
            u32::MAX
        } else {
            ((1u32 << self.len) - 1) as u32
        }
    }

    /// `(mismatch_bitmap, support_bitmap)` for two equal-length barcodes.
    ///
    /// Only positions where both barcodes are concrete are counted.  A set bit
    /// in `mismatch_bitmap` is a concrete mismatch; a set bit in
    /// `support_bitmap` is a concrete match.
    #[inline]
    pub(crate) fn differences(self, other: Self) -> (u32, u32) {
        debug_assert_eq!(self.len, other.len);
        let known = !(self.words[2] | other.words[2]) & self.valid_mask();
        let differences =
            ((self.words[0] ^ other.words[0]) | (self.words[1] ^ other.words[1])) & known;
        (differences, known & !differences)
    }

    /// Number of N bases.
    #[inline]
    pub(crate) fn n_bases(self) -> u32 {
        self.words[2].count_ones()
    }

    /// True when every valid position is `N`.
    #[inline]
    pub(crate) fn is_all_n(self) -> bool {
        self.words[2] == self.valid_mask()
    }

    /// Compare equal-length barcodes in ASCII lexicographic order.
    pub(crate) fn cmp_positional(self, other: Self) -> Ordering {
        debug_assert_eq!(self.len, other.len);
        for pos in 0..self.len {
            let a = ALPHABET[self.base(pos) as usize];
            let b = ALPHABET[other.base(pos) as usize];
            match a.cmp(&b) {
                Ordering::Equal => {}
                ordering => return ordering,
            }
        }
        Ordering::Equal
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrips_32bp_and_counts_n() {
        let input = b"ATCGNATCGNATCGNATCGNATCGNATCGNAT";
        assert_eq!(input.len(), MAX_BARCODE_LEN);
        let packed = Packed::from_ascii(input).unwrap();
        assert_eq!(&packed.to_ascii()[..packed.len()], input);
        assert_eq!(packed.n_bases(), 6);
    }

    #[test]
    fn roundtrips_28bp() {
        let input = b"ATCGNATCGNATCGNATCGNATCGNATC";
        assert_eq!(input.len(), 28);
        let packed = Packed::from_ascii(input).unwrap();
        assert_eq!(packed.len(), 28);
        assert_eq!(&packed.to_ascii()[..28], input);
        assert_eq!(packed.n_bases(), 5);
    }

    #[test]
    fn difference_bitmaps_ignore_n() {
        let a = Packed::from_ascii(b"ATCGNATCGNATCGNATCGNATCGNATCGNAT").unwrap();
        let mut b = a.to_ascii();
        b[0] = b'C';
        b[4] = b'A';
        let b = Packed::from_ascii(&b[..a.len()]).unwrap();

        let (differences, support) = a.differences(b);
        assert_eq!(differences.count_ones(), 1);
        assert_eq!(differences.trailing_zeros(), 0);
        assert_eq!(support.count_ones(), a.len() as u32 - 7);
    }

    #[test]
    fn support_excludes_padding_for_shorter_barcodes() {
        let a = Packed::from_ascii(&[b'A'; 28]).unwrap();
        assert_eq!(a.differences(a), (0, (1u32 << 28) - 1));
    }

    #[test]
    fn recognizes_all_n_at_full_width() {
        let unknown = Packed::from_ascii(&[b'N'; 32]).unwrap();
        let concrete = Packed::from_ascii(&[b'A'; 32]).unwrap();
        assert!(unknown.is_all_n());
        assert!(!concrete.is_all_n());
    }

    #[test]
    fn prefix_digits_use_the_requested_start_and_length() {
        let packed = Packed::from_ascii(b"ATCGNATCGNATCGNATCGNATCGNATCGNAT").unwrap();
        let mut prefix = [0u8; 8];
        packed.write_prefix_digits(0, &mut prefix);
        assert_eq!(prefix, [0, 1, 2, 3, 4, 0, 1, 2]);
        packed.write_prefix_digits(16, &mut prefix);
        assert_eq!(prefix, [1, 2, 3, 4, 0, 1, 2, 3]);
    }
}
