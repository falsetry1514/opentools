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
use super::{Adaptive, Backend, BarcodeIndex, Half, WhitelistN};
use crate::{barcode::collection::BarcodeCollection, utils::error::AppError};

/// Bounds on the number of half keys, not the number of full sequences.
pub(super) const MAX_EXPANDED: u64 = 2_000_000;
const MAX_AVERAGE: u64 = 65;
pub(super) const MAX_DIRECT: usize = 14;
pub(super) const HASH_MIN: usize = 64;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Plan {
    Dense,
    Direct,
    Hash,
}

#[derive(Default)]
pub(super) struct Stats {
    pub ambiguous: usize,
    expanded: u64,
}

impl Stats {
    pub fn observe(&mut self, unknown: u32, split: usize) {
        if unknown == 0 {
            return;
        }
        self.ambiguous += 1;
        if self.expanded <= MAX_EXPANDED {
            let right = (unknown >> split).count_ones();
            let left = unknown.count_ones() - right;
            self.expanded += (1u64 << (2 * left)) + (1u64 << (2 * right));
        }
    }

    // Explicit prefixes select the historical radix directory. Never truncate an expansion.
    pub fn choose(&self, l: usize, total: usize, explicit: bool) -> Plan {
        let n = self.ambiguous;
        let m = total - n;
        if explicit
            || (n >= HASH_MIN && self.expanded > MAX_EXPANDED.min(MAX_AVERAGE * n as u64))
            || (n == 0 && (9..=16).contains(&l) && m <= 256)
        {
            return Plan::Dense;
        }
        let direct = match l {
            2..=8 => true,
            9 | 10 => m >= 1024,
            11 => m >= 16384,
            12 => m >= 65536,
            13 => m >= 262144,
            14 => m >= 1_000_000,
            _ => false,
        };
        if m != 0 && direct {
            Plan::Direct
        } else if m as u64 >= (4u64 << l) {
            Plan::Dense
        } else {
            Plan::Hash
        }
    }
}

/// Own the exact input described by this plan until the caller is ready to build.
pub(crate) struct IndexPlan {
    rows: BarcodeCollection,
    plan: Plan,
    ambiguous: usize,
    n_aware: bool,
    prefix: Option<usize>,
}

impl IndexPlan {
    pub(crate) fn new(
        rows: BarcodeCollection,
        requested: Option<usize>,
        kind: WhitelistN,
    ) -> Result<Self, AppError> {
        let len = rows.width();
        if rows.len() == 0 {
            return Err(AppError::CommandError("empty barcode set".into()));
        }
        if len < 2 {
            BarcodeIndex::validate(len, 1)?;
        }
        let mut stats = Stats::default();
        for p in rows.iter() {
            stats.observe(p.words()[2], len / 2);
        }
        let has_n = stats.ambiguous != 0;
        if has_n && kind == WhitelistN::Reject {
            return Err(AppError::InvalidInput(
                "whitelist contains N but whitelist-n=reject".into(),
            ));
        }
        let plan = stats.choose(len, rows.len(), requested.is_some());
        let prefix = match plan {
            Plan::Dense => Some(BarcodeIndex::resolve_prefix(len, rows.len(), requested)?),
            _ => None,
        };
        Ok(Self {
            rows,
            plan,
            ambiguous: stats.ambiguous,
            n_aware: has_n || kind == WhitelistN::Allow,
            prefix,
        })
    }

    pub(crate) fn prefix(&self) -> Option<usize> {
        self.prefix
    }
    pub(crate) fn ambiguous(&self) -> usize {
        self.ambiguous
    }
    pub(crate) fn layout(&self) -> &'static str {
        self.plan
            .name(self.ambiguous != 0, self.ambiguous >= HASH_MIN)
    }

    pub(crate) fn build(self) -> BarcodeIndex {
        let Self {
            rows,
            plan,
            n_aware,
            prefix,
            ambiguous,
        } = self;
        let len = rows.width();
        let count = rows.len();
        let Some(prefix_len) = prefix else {
            return BarcodeIndex {
                len,
                count,
                n_aware,
                backend: Backend::Adaptive(Adaptive::build(plan, rows, ambiguous)),
            };
        };
        let radix = if n_aware { 5usize } else { 4 };
        let buckets = radix.pow(prefix_len as u32);
        let halves = std::thread::scope(|scope| {
            let right = scope.spawn(|| Half::new(&rows, len / 2, prefix_len, buckets, radix));
            [
                Half::new(&rows, 0, prefix_len, buckets, radix),
                right.join().expect("index worker panicked"),
            ]
        });
        BarcodeIndex::from_parts(len, prefix_len, halves, radix, n_aware)
    }
}

impl Plan {
    pub(super) fn name(self, has_n: bool, hashed: bool) -> &'static str {
        match (self, has_n, hashed) {
            (Self::Dense, _, _) => "dense",
            (Self::Direct, false, _) => "direct",
            (Self::Direct, true, true) => "direct+hash",
            (Self::Direct, true, false) => "direct+linear",
            (Self::Hash, false, _) => "hash",
            (Self::Hash, true, true) => "hash+hash",
            (Self::Hash, true, false) => "hash+linear",
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn thresholds() {
        for (l, min) in [
            (9, 1024),
            (10, 1024),
            (11, 16384),
            (12, 65536),
            (13, 262144),
            (14, 1_000_000),
        ] {
            assert_eq!(Stats::default().choose(l, min, false), Plan::Direct);
            assert_ne!(Stats::default().choose(l, min - 1, false), Plan::Direct);
            assert_eq!(Stats::default().choose(l, min, true), Plan::Dense);
        }
        assert_eq!(Stats::default().choose(16, 262144, false), Plan::Dense);
        assert_eq!(Stats::default().choose(16, 262143, false), Plan::Hash);
        let mut s = Stats::default();
        for _ in 0..64 {
            s.observe(7, 16);
        }
        assert_eq!(s.choose(32, 1000, false), Plan::Hash);
        s.observe(15, 16);
        assert_eq!(s.choose(32, 1000, false), Plan::Dense);
        s.observe(u32::MAX, 16);
        assert_eq!(s.choose(32, 1000, false), Plan::Dense);
    }
}
