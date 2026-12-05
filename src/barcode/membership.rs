//! N-aware barcode membership for tile discovery.

// ------------------
// 1. std
// ------------------
use std::borrow::Cow;
use std::collections::HashSet;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::utils::error::AppError;

/// Maximum number of `N` bases expanded into `4^k` variants.  Above this the
/// matcher compares the original barcodes position by position instead of
/// risking an exponential blow-up on heavily damaged or all-`N` barcodes.
const MAX_EXPAND_N: usize = 4;

/// Membership test for the sampled barcodes with `N` treated as a wildcard.
///
/// The common path expands every `N` in the sample barcodes into the four
/// possible bases and stores the concrete variants in a `HashSet`.  A chip
/// barcode with `N` is expanded the same way and any variant hit counts as a
/// match.  This also handles `N` on both sides: their expansions intersect when
/// the concrete positions agree.
pub(crate) struct NMatcher {
    l: usize,
    samples: Vec<Vec<u8>>,
    expanded: HashSet<Vec<u8>>,
    wild_samples: Vec<usize>,
}

impl NMatcher {
    pub(crate) fn from_barcodes(barcodes: &HashSet<String>) -> Result<Self, AppError> {
        if barcodes.is_empty() {
            return Err(AppError::InvalidInput(
                "sample barcode set is empty".to_string(),
            ));
        }

        let mut samples: Vec<Vec<u8>> = barcodes
            .iter()
            .map(|barcode| normalize_barcode(barcode.as_bytes()))
            .collect();
        samples.sort_unstable();
        samples.dedup();

        let l = samples[0].len();
        if l == 0 {
            return Err(AppError::InvalidInput(
                "sample barcodes have zero length".to_string(),
            ));
        }
        if samples.iter().any(|sample| sample.len() != l) {
            return Err(AppError::InvalidInput(
                "sample barcodes have mixed lengths; tilesmatch needs a fixed barcode length"
                    .to_string(),
            ));
        }

        let mut expanded = HashSet::with_capacity(samples.len());
        let mut wild_samples = Vec::new();
        let mut positions = [0; MAX_EXPAND_N];

        for (idx, sample) in samples.iter().enumerate() {
            let Some(n_positions) = expandable_n_positions(sample, &mut positions) else {
                wild_samples.push(idx);
                continue;
            };

            any_variant(sample, n_positions, &mut |variant| {
                expanded.insert(variant.to_vec());
                false
            });
        }

        Ok(Self {
            l,
            samples,
            expanded,
            wild_samples,
        })
    }

    pub(crate) fn contains(&self, barcode: &str) -> bool {
        let bytes = barcode.as_bytes();
        if bytes.len() != self.l {
            return false;
        }

        let query: Cow<'_, [u8]> = if bytes.iter().all(|&base| is_canonical(base)) {
            Cow::Borrowed(bytes)
        } else {
            Cow::Owned(normalize_barcode(bytes))
        };
        let query = query.as_ref();

        let mut positions = [0; MAX_EXPAND_N];
        let Some(n_positions) = expandable_n_positions(query, &mut positions) else {
            return self
                .samples
                .iter()
                .any(|sample| wildcard_equal(sample, query));
        };

        if n_positions.len() == query.len() {
            return true;
        }

        any_variant(query, n_positions, &mut |variant| {
            self.expanded.contains(variant)
        }) || self
            .wild_samples
            .iter()
            .any(|&idx| wildcard_equal(&self.samples[idx], query))
    }
}

fn expandable_n_positions<'a>(
    seq: &[u8],
    positions: &'a mut [usize; MAX_EXPAND_N],
) -> Option<&'a [usize]> {
    let mut count = 0;
    for (pos, &base) in seq.iter().enumerate() {
        if base == b'N' {
            *positions.get_mut(count)? = pos;
            count += 1;
        }
    }
    Some(&positions[..count])
}

/// Normalize one base for matching.  Lowercase is accepted; any character
/// other than A/C/G/T/N becomes `N` (unknown), matching `complement`'s policy.
fn normalize_base(base: u8) -> u8 {
    match base {
        b'A' | b'a' => b'A',
        b'C' | b'c' => b'C',
        b'G' | b'g' => b'G',
        b'T' | b't' => b'T',
        _ => b'N',
    }
}

#[inline]
fn is_canonical(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T' | b'N')
}

fn normalize_barcode(bytes: &[u8]) -> Vec<u8> {
    bytes.iter().map(|&base| normalize_base(base)).collect()
}

/// Call `f` for every concrete expansion of `seq`; stop early when `f` returns
/// `true`.  Returns `true` when stopped early.
fn any_variant<F>(seq: &[u8], n_positions: &[usize], f: &mut F) -> bool
where
    F: FnMut(&[u8]) -> bool,
{
    fn recurse<F>(buf: &mut [u8], positions: &[usize], f: &mut F) -> bool
    where
        F: FnMut(&[u8]) -> bool,
    {
        let Some((&pos, rest)) = positions.split_first() else {
            return f(buf);
        };

        for &base in b"ACGT" {
            buf[pos] = base;
            if recurse(buf, rest, f) {
                return true;
            }
        }

        false
    }

    if n_positions.is_empty() {
        return f(seq);
    }

    let mut buf = seq.to_vec();
    recurse(&mut buf, n_positions, f)
}

fn wildcard_equal(a: &[u8], b: &[u8]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(&x, &y)| x == b'N' || y == b'N' || x == y)
}

#[cfg(test)]
mod tests {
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
}
