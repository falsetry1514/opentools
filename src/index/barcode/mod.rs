//! Adaptive barcode index. Explicit prefixes retain the radix directory.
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
#[cfg(test)]
use crate::barcode::correct::{AmbiguousPolicy, Correction, EditKind};
use crate::{
    barcode::{
        collection::BarcodeCollection,
        correct::{Whitelist, WhitelistN},
        packed::{MAX_BARCODE_LEN, MAX_PREFIX_LEN, Packed},
    },
    index::directory::Dense,
    utils::error::AppError,
};
use entries::Entries;

mod adaptive;
mod entries;
mod key;
mod layout;
mod payload;
mod posting;
use adaptive::Adaptive;
pub(crate) use layout::IndexPlan;
mod format;
pub const DEFAULT_PREFIX_LEN: usize = 10;
pub(crate) struct Half {
    pub(crate) offsets: Dense,
    entries: Entries,
    len: usize,
}

impl Half {
    fn new(
        barcodes: &BarcodeCollection,
        start: usize,
        prefix_len: usize,
        buckets: usize,
        radix: usize,
    ) -> Self {
        let keys = || {
            barcodes
                .iter()
                .map(|barcode| barcode.key(start, prefix_len, radix))
        };
        let mut offsets = Dense::build(buckets, keys());
        let len = barcodes.width();
        let mut entries = Entries::new(len, barcodes.len(), radix == 4);
        offsets.scatter(keys(), |source, dest| {
            entries.set(dest, barcodes.words(source))
        });
        Self {
            offsets,
            entries,
            len,
        }
    }

    // A concrete prefix can only follow its own digit or the N digit.
    fn visit_concrete(
        &self,
        query: &[u8],
        prefix: usize,
        powers: &[usize],
        callback: &mut impl FnMut(Packed),
    ) {
        let width = powers[query.len()];
        let lo = self.offsets[prefix * width] as usize;
        let hi = self.offsets[(prefix + 1) * width] as usize;
        if lo == hi {
            return;
        }
        if let Some((&digit, rest)) = query.split_first() {
            self.visit_concrete(rest, prefix * 5 + digit as usize, powers, callback);
            self.visit_concrete(rest, prefix * 5 + 4, powers, callback);
        } else {
            self.entries.visit(lo..hi, self.len, callback);
        }
    }

    fn visit(
        &self,
        query: &[u8],
        prefix: usize,
        powers: &[usize],
        callback: &mut impl FnMut(Packed),
    ) {
        let width = powers[query.len()];
        let lo = self.offsets[prefix * width] as usize;
        let hi = self.offsets[(prefix + 1) * width] as usize;
        if lo == hi {
            return;
        }

        // All remaining query digits are unknown: every occupied bucket is
        // compatible, so the whole range can be handed to the scorer.
        if query.iter().all(|&digit| digit == 4) {
            self.entries.visit(lo..hi, self.len, callback);
            return;
        }

        let (&digit, rest) = query.split_first().expect("query is non-empty");
        let compatible: &[u8] = if digit == 4 {
            &[0, 1, 2, 3, 4]
        } else {
            &[digit, 4]
        };
        for &next in compatible {
            if next as usize >= powers[1] {
                continue;
            }
            self.visit(
                rest,
                prefix * powers[1] + usize::from(next),
                powers,
                callback,
            );
        }
    }
}

pub struct BarcodeIndex {
    pub(crate) n_aware: bool,
    pub(crate) len: usize,
    count: usize,
    backend: Backend,
}
enum Backend {
    Dense(PrefixIndex),
    Adaptive(Adaptive),
}
pub(crate) struct PrefixIndex {
    len: usize,
    prefix_len: usize,
    split: usize,
    powers: Vec<usize>,
    halves: [Half; 2],
}

impl BarcodeIndex {
    /// Target at most eight entries per concrete prefix under uniform A/C/G/T.
    /// N-aware directories also include N. Cap it at the previous default.
    fn resolve_prefix(
        len: usize,
        count: usize,
        requested: Option<usize>,
    ) -> Result<usize, AppError> {
        let prefix = requested.unwrap_or_else(|| {
            let cap = DEFAULT_PREFIX_LEN.min(len / 2);
            let mut p = 1;
            while p < cap && count > 8 * 4usize.pow(p as u32) {
                p += 1;
            }
            p
        });
        Self::validate(len, prefix)?;
        Ok(prefix)
    }

    pub(crate) fn validate(len: usize, prefix_len: usize) -> Result<(), AppError> {
        if !(2..=MAX_BARCODE_LEN).contains(&len) {
            return Err(AppError::CommandError(format!(
                "barcode length must be between 2 and {MAX_BARCODE_LEN}, got {len}"
            )));
        }

        let split = len / 2;
        if prefix_len == 0 || prefix_len > MAX_PREFIX_LEN {
            return Err(AppError::CommandError(format!(
                "prefix length must be between 1 and {MAX_PREFIX_LEN}, got {prefix_len}"
            )));
        }
        if prefix_len > split {
            return Err(AppError::CommandError(format!(
                "prefix length {prefix_len} exceeds half of the {len} bp barcode ({split})"
            )));
        }
        Ok(())
    }

    pub fn build(whitelist: Whitelist, prefix_len: usize) -> Result<Self, AppError> {
        Self::build_with_prefix(whitelist, WhitelistN::Auto, Some(prefix_len))
    }

    pub(crate) fn build_with_prefix(
        whitelist: Whitelist,
        kind: WhitelistN,
        requested: Option<usize>,
    ) -> Result<Self, AppError> {
        if whitelist.is_empty() {
            return Err(AppError::CommandError("whitelist is empty".to_string()));
        }

        let mut collection = BarcodeCollection::default();
        for i in 0..whitelist.len() {
            collection.push(whitelist.seq(i))?;
        }
        drop(whitelist);
        Ok(IndexPlan::new(collection, requested, kind)?.build())
    }

    pub(crate) fn from_parts(
        len: usize,
        prefix_len: usize,
        halves: [Half; 2],
        radix: usize,
        n_aware: bool,
    ) -> Self {
        let split = len / 2;
        let mut powers = vec![1usize; prefix_len + 1];
        for i in 1..powers.len() {
            powers[i] = radix * powers[i - 1];
        }
        let count = halves[0].offsets[powers[prefix_len]] as usize;
        Self {
            len,
            n_aware,
            count,
            backend: Backend::Dense(PrefixIndex {
                len,
                prefix_len,
                split,
                powers,
                halves,
            }),
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.count
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn l(&self) -> usize {
        self.len
    }

    /// Dense prefix width, or zero for layouts without a prefix directory.
    #[inline]
    pub fn prefix_len(&self) -> usize {
        match &self.backend {
            Backend::Dense(x) => x.prefix_len,
            Backend::Adaptive(_) => 0,
        }
    }
    pub fn layout(&self) -> &'static str {
        match &self.backend {
            Backend::Dense(_) => "dense",
            Backend::Adaptive(x) => x.name(),
        }
    }
    pub(crate) fn prefix_index(&self) -> Option<&PrefixIndex> {
        if let Backend::Dense(d) = &self.backend {
            Some(d)
        } else {
            None
        }
    }
    pub(crate) fn visit_candidates(
        &self,
        q: Packed,
        exact: bool,
        shifts: bool,
        visit: impl FnMut(Packed),
    ) {
        if let Backend::Adaptive(a) = &self.backend {
            a.visit(q, exact, shifts, visit)
        }
    }
}
#[cfg(test)]
mod exhaustive_tests;
mod lookup;
#[cfg(test)]
mod tests;
