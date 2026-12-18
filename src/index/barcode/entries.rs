//! Compact resident bitplanes. A half stores the length once for all its entries.

// ------------------
// 1. std
// ------------------
use std::ops::Range;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::barcode::packed::Packed;

pub(super) enum Entries {
    Short(Vec<[u8; 3]>),
    Short2(Vec<[u8; 2]>),
    Medium(Vec<[u16; 3]>),
    Medium2(Vec<[u16; 2]>),
    Long(Vec<[u32; 3]>),
    Long2(Vec<[u32; 2]>),
}

impl Entries {
    pub(super) fn new(len: usize, count: usize, concrete: bool) -> Self {
        if concrete {
            return match len {
                2..=8 => Self::Short2(vec![[0; 2]; count]),
                9..=16 => Self::Medium2(vec![[0; 2]; count]),
                _ => Self::Long2(vec![[0; 2]; count]),
            };
        }
        match len {
            2..=8 => Self::Short(vec![[0; 3]; count]),
            9..=16 => Self::Medium(vec![[0; 3]; count]),
            _ => Self::Long(vec![[0; 3]; count]),
        }
    }

    pub(super) fn set(&mut self, index: usize, words: [u32; 3]) {
        match self {
            Self::Short(v) => v[index] = words.map(|w| w as u8),
            Self::Short2(v) => v[index] = [words[0], words[1]].map(|w| w as u8),
            Self::Medium(v) => v[index] = words.map(|w| w as u16),
            Self::Medium2(v) => v[index] = [words[0], words[1]].map(|w| w as u16),
            Self::Long(v) => v[index] = words,
            Self::Long2(v) => v[index] = [words[0], words[1]],
        }
    }

    #[inline]
    pub(super) fn visit(&self, range: Range<usize>, len: usize, callback: &mut impl FnMut(Packed)) {
        match self {
            Self::Short(v) => visit_slice(&v[range], len, callback),
            Self::Short2(v) => visit_slice(&v[range], len, callback),
            Self::Medium(v) => visit_slice(&v[range], len, callback),
            Self::Medium2(v) => visit_slice(&v[range], len, callback),
            Self::Long(v) => visit_slice(&v[range], len, callback),
            Self::Long2(v) => visit_slice(&v[range], len, callback),
        }
    }

    // Only used for a fully specified query. A literal match has maximal support.
    pub(super) fn contains(&self, range: Range<usize>, barcode: Packed) -> bool {
        let words = barcode.words();
        let pair = [words[0], words[1]];
        match self {
            Self::Short(v) => v[range].contains(&words.map(|w| w as u8)),
            Self::Short2(v) => v[range].contains(&pair.map(|w| w as u8)),
            Self::Medium(v) => v[range].contains(&words.map(|w| w as u16)),
            Self::Medium2(v) => v[range].contains(&pair.map(|w| w as u16)),
            Self::Long(v) => v[range].contains(&words),
            Self::Long2(v) => v[range].contains(&pair),
        }
    }
}

#[inline]
fn visit_slice<T: Copy + Into<u32>, const N: usize>(
    slice: &[[T; N]],
    len: usize,
    callback: &mut impl FnMut(Packed),
) {
    for &words in slice {
        callback(Packed::from_words(
            [
                words[0].into(),
                words[1].into(),
                words.get(2).copied().map(Into::into).unwrap_or(0),
            ],
            len,
        ));
    }
}
