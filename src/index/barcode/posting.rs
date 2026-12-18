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
use super::{Packed, key};

/// Flat bucket boundaries and original sequence IDs. Collisions are checked by Corrector.
pub(super) struct Posting {
    pub offsets: Vec<u32>,
    pub ids: Vec<u32>,
}

impl Posting {
    #[inline]
    fn bucket(key: u64, buckets: usize) -> usize {
        (key.wrapping_mul(0x9e3779b97f4a7c15) >> (64 - buckets.ilog2())) as usize
    }
    pub fn buckets(count: usize, width: usize) -> usize {
        let target = count.div_ceil(2).max(2).next_power_of_two();
        target.min(1usize.checked_shl(2 * width as u32).unwrap_or(usize::MAX))
    }
    // Emit each (key, id) twice. No intermediate array of expanded sequences.
    pub fn build(width: usize, count: usize, emit: impl Fn(&mut dyn FnMut(u64, u32))) -> Self {
        let buckets = Self::buckets(count, width);
        let mut offsets = vec![0u32; buckets + 1];
        emit(&mut |key, _| offsets[Self::bucket(key, buckets) + 1] += 1);
        for i in 1..=buckets {
            offsets[i] += offsets[i - 1];
        }
        let mut ids = vec![0; count];
        // Reuse the previous end offsets as write cursors.
        emit(&mut |key, id| {
            let slot = &mut offsets[Self::bucket(key, buckets)];
            ids[*slot as usize] = id;
            *slot += 1;
        });
        offsets.rotate_right(1);
        offsets[0] = 0;
        Self { offsets, ids }
    }
    pub fn pair(width: usize, keys: impl Fn(usize) -> u64, count: usize) -> [Self; 2] {
        let split = width / 2;
        let mask = (1u64 << (2 * split)) - 1;
        std::array::from_fn(|h| {
            Self::build(if h == 0 { split } else { width - split }, count, |emit| {
                for i in 0..count {
                    let v = keys(i);
                    emit(if h == 0 { v & mask } else { v >> (2 * split) }, i as u32);
                }
            })
        })
    }
    pub fn wildcard(width: usize, refs: &[Packed]) -> [Self; 2] {
        let split = width / 2;
        std::array::from_fn(|h| {
            let count = refs
                .iter()
                .map(|p| {
                    let n = p.words()[2];
                    let right = (n >> split).count_ones();
                    let bits = if h == 0 {
                        n.count_ones() - right
                    } else {
                        right
                    };
                    1usize << (2 * bits)
                })
                .sum();
            Self::build(if h == 0 { split } else { width - split }, count, |emit| {
                for (i, &p) in refs.iter().enumerate() {
                    key::half(p, h == 1, |k| emit(k, i as u32));
                }
            })
        })
    }
    #[inline]
    pub fn get(&self, key: u64) -> &[u32] {
        let b = Self::bucket(key, self.offsets.len() - 1);
        &self.ids[self.offsets[b] as usize..self.offsets[b + 1] as usize]
    }
}
