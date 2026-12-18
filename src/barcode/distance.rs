// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::packed::Packed;

#[inline]
pub(crate) fn low_mask(bits: usize) -> u32 {
    if bits >= 32 {
        u32::MAX
    } else {
        (1u32 << bits) - 1
    }
}

impl Packed {
    /// `(mismatch_bitmap, support_bitmap)` for two equal-length barcodes.
    ///
    /// Only positions where both barcodes are concrete are counted.  A set bit
    /// in `mismatch_bitmap` is a concrete mismatch; a set bit in
    /// `support_bitmap` is a concrete match.
    #[inline]
    pub(crate) fn differences(self, other: Self) -> (u32, u32) {
        debug_assert_eq!(self.len(), other.len());
        self.comparison().differences(other)
    }

    /// Cache the valid positions and known bases once per query.
    #[inline]
    pub(crate) fn comparison(self) -> Comparison {
        let [low, high, unknown] = self.words();
        Comparison {
            low,
            high,
            known: low_mask(self.len()) & !unknown,
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Comparison {
    low: u32,
    high: u32,
    known: u32,
}

impl Comparison {
    #[inline]
    pub(crate) fn differences(self, other: Packed) -> (u32, u32) {
        let [low, high, unknown] = other.words();
        let known = self.known & !unknown;
        let differences = ((self.low ^ low) | (self.high ^ high)) & known;
        (differences, known & !differences)
    }
}
