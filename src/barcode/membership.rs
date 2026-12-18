// ------------------
// 1. std
// ------------------
use std::collections::HashSet;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::codec::{Masked, digit};
use crate::utils::error::AppError;

// A concrete window can exclude incompatible samples, never a sample
// with N inside the window. Verify the complete masked barcode on every hit.
struct Window {
    start: usize,
    len: usize,
    buckets: Vec<Vec<usize>>,
    ambiguous: Vec<usize>,
}
impl Window {
    fn key(&self, seq: &[u8]) -> Option<usize> {
        let mut key = 0;
        for &b in &seq[self.start..self.start + self.len] {
            let code = digit(b);
            if code == 4 {
                return None;
            }
            key = (key << 2) | usize::from(code);
        }
        Some(key)
    }
    fn new(start: usize, len: usize) -> Self {
        Self {
            start,
            len,
            buckets: vec![Vec::new(); 1 << (2 * len)],
            ambiguous: Vec::new(),
        }
    }
}

pub struct NMatcher {
    width: usize,
    samples: Vec<Masked>,
    windows: Vec<Window>,
}
impl NMatcher {
    pub(crate) fn from_barcodes(barcodes: &HashSet<String>) -> Result<Self, AppError> {
        let width = barcodes
            .iter()
            .next()
            .ok_or_else(|| AppError::InvalidInput("sample barcode set is empty".into()))?
            .len();
        if !(1..=64).contains(&width) {
            return Err(AppError::InvalidInput("invalid barcode width".into()));
        }
        let len = width.min(8);
        let mut windows = vec![Window::new(0, len)];
        if width > len {
            windows.push(Window::new(width - len, len));
        }
        if width >= 3 * len {
            windows.push(Window::new((width - len) / 2, len));
        }
        let mut samples = Vec::with_capacity(barcodes.len());
        for (i, s) in barcodes.iter().enumerate() {
            if s.len() != width {
                return Err(AppError::InvalidInput(
                    "sample barcodes have mixed lengths; tilesmatch needs a fixed barcode length"
                        .into(),
                ));
            }
            samples.push(Masked::pack(s.as_bytes()));
            for w in &mut windows {
                match w.key(s.as_bytes()) {
                    Some(k) => w.buckets[k].push(i),
                    None => w.ambiguous.push(i),
                }
            }
        }
        windows.sort_by_key(|w| w.ambiguous.len());
        Ok(Self {
            width,
            samples,
            windows,
        })
    }
    pub(crate) fn contains(&self, barcode: &str) -> bool {
        let seq = barcode.as_bytes();
        if seq.len() != self.width {
            return false;
        }
        for w in &self.windows {
            if let Some(k) = w.key(seq) {
                let bucket = &w.buckets[k];
                if bucket.is_empty() && w.ambiguous.is_empty() {
                    return false;
                }
                let q = Masked::pack(seq);
                return bucket
                    .iter()
                    .chain(&w.ambiguous)
                    .any(|&i| self.samples[i].matches(q));
            }
        }
        // A query with no concrete window cannot be filtered by one.
        let q = Masked::pack(seq);
        self.samples.iter().any(|s| s.matches(q))
    }
}
#[cfg(test)]
mod tests {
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
    use super::*;

    fn nmatcher(seqs: &[&str]) -> NMatcher {
        let set: HashSet<String> = seqs.iter().map(|seq| (*seq).to_string()).collect();
        NMatcher::from_barcodes(&set).unwrap()
    }

    #[test]
    fn nmatcher_matches_exact_and_rejects_mismatch() {
        let m = nmatcher(&["ACGTACGTACGTACGT"]);
        assert!(m.contains("ACGTACGTACGTACGT"));
        assert!(!m.contains("ACGTACGTACGTACGA"));
    }

    #[test]
    fn nmatcher_n_in_sample_matches_concrete_query() {
        let m = nmatcher(&["ACGTACGTACNTACGT"]);
        assert!(m.contains("ACGTACGTACGTACGT"));
        // The N is wildcard, but a mismatch at another concrete position still fails.
        assert!(!m.contains("ACGTACGTACGAACGT"));
    }

    #[test]
    fn nmatcher_n_in_query_matches_concrete_sample() {
        let m = nmatcher(&["ACGTACGTACGTACGT"]);
        assert!(m.contains("ACGTACGTACNTACGT"));
        // The N is wildcard, but a mismatch at another concrete position still fails.
        assert!(!m.contains("ACGTACGTACNAACGT"));
    }

    #[test]
    fn nmatcher_n_in_both_sides_matches() {
        let m = nmatcher(&["ACGTACGTACNTACGT"]);
        assert!(m.contains("ACGTACGTACNTACGT"));
    }

    #[test]
    fn nmatcher_ns_at_different_positions_match() {
        let m = nmatcher(&["ACGTACGTACNTACGT"]);
        assert!(m.contains("ACGTACGTACGTACNT"));
    }

    #[test]
    fn nmatcher_n_at_first_and_last_positions_matches() {
        let m = nmatcher(&["ACGTACGTACGTACGT"]);
        assert!(m.contains("NCGTACGTACGTACGT"));
        assert!(m.contains("ACGTACGTACGTACNT"));
    }

    #[test]
    fn nmatcher_n_in_sample_at_first_position_matches() {
        let m = nmatcher(&["NCGTACGTACGTACGT"]);
        assert!(m.contains("ACGTACGTACGTACGT"));
    }

    #[test]
    fn nmatcher_multiple_ns_match() {
        let m = nmatcher(&["ACGTACGTACGTACGT"]);
        assert!(m.contains("ACGTNCGTACGTNCGT"));
    }

    #[test]
    fn nmatcher_many_n_query_falls_back_to_wildcard_scan() {
        let m = nmatcher(&["ACGTACGTACGTACGT"]);
        assert!(m.contains("NNNNNCGTACGTACGT"));
        assert!(!m.contains("NNNNNCGTACGTACGA"));
    }

    #[test]
    fn nmatcher_many_n_sample_is_kept_as_wildcard() {
        let m = nmatcher(&["NNNNNCGTACGTACGT"]);
        assert!(m.contains("ACGTACGTACGTACGT"));
    }

    #[test]
    fn nmatcher_all_n_query_matches_any_sample() {
        let m = nmatcher(&["ACGTACGTACGTACGT"]);
        assert!(m.contains("NNNNNNNNNNNNNNNN"));
    }

    #[test]
    fn nmatcher_all_n_sample_is_matched_by_concrete_query() {
        let m = nmatcher(&["NNNNNNNNNNNNNNNN"]);
        assert!(m.contains("ACGTACGTACGTACGT"));
    }

    #[test]
    fn nmatcher_normalizes_lowercase_and_unknown_bases() {
        let m = nmatcher(&["acgtacgtacgtacgt"]);
        assert!(m.contains("ACGTACGTACGTACGT"));
        assert!(m.contains("acgtacgtacgtacgt"));
        // Unknown bases are treated as N, so R matches the sample's T.
        assert!(m.contains("ACGTACGTACGTACGR"));
    }

    #[test]
    fn nmatcher_rejects_empty_and_mixed_length_sets() {
        let empty: HashSet<String> = HashSet::new();
        assert!(NMatcher::from_barcodes(&empty).is_err());

        let mixed: HashSet<String> = ["ACGT", "ACGTA"]
            .iter()
            .map(|seq| (*seq).to_string())
            .collect();
        assert!(NMatcher::from_barcodes(&mixed).is_err());
    }

    #[test]
    fn matches_independent_oracle() {
        let mut state = 7357u64;
        for width in [1, 2, 7, 8, 9, 16, 28, 32, 33, 63, 64] {
            let mut draw = || {
                (0..width)
                    .map(|_| {
                        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                        b"ACGTN"[(state >> 32) as usize % 5] as char
                    })
                    .collect::<String>()
            };
            let samples = (0..80).map(|_| draw()).collect::<HashSet<_>>();
            let m = NMatcher::from_barcodes(&samples).unwrap();
            for _ in 0..1000 {
                let q = draw();
                let expected = samples.iter().any(|s| {
                    s.bytes()
                        .zip(q.bytes())
                        .all(|(a, b)| a == b || a == b'N' || b == b'N')
                });
                assert_eq!(m.contains(&q), expected, "{q}");
            }
            for s in samples {
                assert!(m.contains(&s));
            }
        }
    }
}
