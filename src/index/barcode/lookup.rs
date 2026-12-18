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
use super::{MAX_PREFIX_LEN, Packed, PrefixIndex};

impl PrefixIndex {
    pub(crate) fn split(&self) -> usize {
        self.split
    }

    #[inline]
    pub(crate) fn contains_concrete(&self, packed: Packed) -> bool {
        let left = &self.halves[0];
        let key = packed.key(0, self.prefix_len, self.powers[1]);
        left.entries.contains(left.offsets.range(key), packed)
    }

    #[inline]
    pub(crate) fn visit_half(
        &self,
        half: usize,
        packed: Packed,
        concrete_query: bool,
        mut score: impl FnMut(Packed),
    ) {
        let radix = self.powers[1];
        let index = &self.halves[half];
        let start = half * self.split;
        let mut prefix = [0u8; MAX_PREFIX_LEN];
        if concrete_query && radix == 4 {
            let key = packed.key(start, self.prefix_len, 4);
            let range = index.offsets.range(key);
            index.entries.visit(range, self.len, &mut score);
        } else {
            let digits = &mut prefix[..self.prefix_len];
            packed.write_prefix_digits(start, digits);
            if concrete_query {
                index.visit_concrete(digits, 0, &self.powers, &mut score);
            } else {
                index.visit(digits, 0, &self.powers, &mut score);
            }
        }
    }
    // A later shift preserves the left prefix. Earlier shifts displace the right prefix.
    pub(crate) fn visit_shifts(&self, q: Packed, mut visit: impl FnMut(Packed)) {
        let mut digits = [4; MAX_PREFIX_LEN];
        for (half, start) in [(0, 0), (1, self.split - 1), (1, self.split + 1)] {
            let prefix = &mut digits[..self.prefix_len];
            prefix.fill(4);
            let width = self.prefix_len.min(self.len - start);
            q.write_prefix_digits(start, &mut prefix[..width]);
            self.halves[half].visit(prefix, 0, &self.powers, &mut visit);
        }
    }
}
