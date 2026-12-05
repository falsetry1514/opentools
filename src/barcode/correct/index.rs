//! Indexed, N-aware barcode correction.
//!
//! The whitelist is grouped twice: once by the first `prefix_len` bases of its
//! left half and once by the first `prefix_len` bases of its right half.  A
//! query walks the compatible prefix buckets, and every candidate is scored on
//! the full barcode with the bitplane `differences` operation.

// ------------------
// 1. std
// ------------------
use std::cmp::{Ordering, Reverse};
use std::io::Write;

// ------------------
// 2. external crates
// ------------------
use clap::ValueEnum;

// ------------------
// 3. inner crate
// ------------------
use crate::utils::error::AppError;
use super::packed::{MAX_BARCODE_LEN, MAX_PREFIX_LEN, Packed};
use super::reader::Whitelist;

pub const DEFAULT_PREFIX_LEN: usize = 10;

/// How to resolve candidates with identical mismatch/support scores.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum AmbiguousPolicy {
    /// Prefer fewer `N` bases, then lexicographically smaller barcode.
    PreferConcrete,
    /// Report ambiguous when the best candidates are different barcodes.
    Unique,
    /// Keep the first candidate found by the index.
    First,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EditKind {
    Exact,
    Substitution { pos: u8, base: u8 },
    NoMatch,
    Ambiguous,
}

impl EditKind {
    pub fn write_label<W: Write>(&self, w: &mut W) -> std::io::Result<()> {
        match *self {
            EditKind::Exact => w.write_all(b"="),
            EditKind::Substitution { pos, base } => {
                write!(w, "S{}>{}", pos as usize + 1, base as char)
            }
            EditKind::NoMatch => w.write_all(b"X"),
            EditKind::Ambiguous => w.write_all(b"A"),
        }
    }

    pub fn label(&self) -> String {
        let mut buf = Vec::with_capacity(8);
        self.write_label(&mut buf)
            .expect("writing to a Vec cannot fail");
        String::from_utf8(buf).expect("labels are ASCII")
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Correction {
    /// ASCII whitelist barcode for a hit; only `[..len]` is valid.
    pub matched: Option<[u8; MAX_BARCODE_LEN]>,
    pub len: usize,
    pub edit: EditKind,
}

impl Correction {
    fn no_match() -> Self {
        Self {
            matched: None,
            len: 0,
            edit: EditKind::NoMatch,
        }
    }

    fn ambiguous() -> Self {
        Self {
            matched: None,
            len: 0,
            edit: EditKind::Ambiguous,
        }
    }
}

#[derive(Debug, Eq, PartialEq)]
enum Outcome {
    Hit(u8, Packed),
    Ambiguous(u8),
    NoMatch,
}

pub(crate) struct Half {
    pub(crate) offsets: Vec<u32>,
    pub(crate) entries: Vec<Packed>,
}

impl Half {
    fn new(barcodes: &[Packed], start: usize, prefix_len: usize, buckets: usize) -> Self {
        let mut offsets = vec![0u32; buckets + 1];
        for &barcode in barcodes {
            offsets[barcode.prefix(start, prefix_len) + 1] += 1;
        }
        for bucket in 1..=buckets {
            offsets[bucket] += offsets[bucket - 1];
        }

        let mut cursors = offsets[..buckets].to_vec();
        let mut entries = vec![Packed::default(); barcodes.len()];
        for &barcode in barcodes {
            let cursor = &mut cursors[barcode.prefix(start, prefix_len)];
            entries[*cursor as usize] = barcode;
            *cursor += 1;
        }

        Self { offsets, entries }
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
            for &entry in &self.entries[lo..hi] {
                callback(entry);
            }
            return;
        }

        let (&digit, rest) = query.split_first().expect("query is non-empty");
        let compatible: &[u8] = if digit == 4 {
            &[0, 1, 2, 3, 4]
        } else {
            &[digit, 4]
        };
        for &next in compatible {
            self.visit(rest, prefix * 5 + usize::from(next), powers, callback);
        }
    }
}

pub struct BarcodeIndex {
    pub(crate) len: usize,
    pub(crate) prefix_len: usize,
    pub(crate) split: usize,
    pub(crate) powers: Vec<usize>,
    pub(crate) halves: [Half; 2],
}

impl BarcodeIndex {
    pub fn build(whitelist: Whitelist, prefix_len: usize) -> Result<Self, AppError> {
        if whitelist.is_empty() {
            return Err(AppError::CommandError("whitelist is empty".to_string()));
        }

        let len = whitelist.l();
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

        if whitelist.len() > u32::MAX as usize {
            return Err(AppError::CommandError(
                "whitelist has more than 2^32 entries".to_string(),
            ));
        }

        let packed: Vec<Packed> = (0..whitelist.len())
            .map(|i| {
                Packed::from_ascii(whitelist.seq(i)).ok_or_else(|| {
                    AppError::CommandError(format!("invalid whitelist barcode at row {}", i + 1))
                })
            })
            .collect::<Result<Vec<Packed>, AppError>>()?;

        let buckets = 5usize.pow(prefix_len as u32);
        let halves = std::thread::scope(|scope| {
            let right = scope.spawn(|| Half::new(&packed, split, prefix_len, buckets));
            [
                Half::new(&packed, 0, prefix_len, buckets),
                right.join().expect("index worker panicked"),
            ]
        });
        Ok(Self::from_parts(len, prefix_len, halves))
    }

    pub(crate) fn from_parts(len: usize, prefix_len: usize, halves: [Half; 2]) -> Self {
        let split = len / 2;
        let mut powers = vec![1usize; prefix_len + 1];
        for i in 1..powers.len() {
            powers[i] = 5 * powers[i - 1];
        }
        Self {
            len,
            prefix_len,
            split,
            powers,
            halves,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.halves[0].entries.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn l(&self) -> usize {
        self.len
    }

    #[inline]
    pub fn prefix_len(&self) -> usize {
        self.prefix_len
    }

    /// Correct one ASCII barcode of length `self.l()`.
    pub fn correct(&self, query: &[u8], max_edits: u8, policy: AmbiguousPolicy) -> Correction {
        let Some(packed) = Packed::from_ascii(query) else {
            return Correction::no_match();
        };
        if packed.len() != self.len {
            return Correction::no_match();
        }
        if packed.is_all_n() {
            return Correction::no_match();
        }

        let left_mask = low_mask(self.split);
        let right_mask = low_mask(self.len - self.split) << self.split;
        let mut best = Best::default();
        let mut prefix = [0u8; MAX_PREFIX_LEN];

        for (half, index) in self.halves.iter().enumerate() {
            let start = half * self.split;
            let mask = if half == 0 { left_mask } else { right_mask };
            packed.write_prefix_digits(start, &mut prefix[..self.prefix_len]);
            index.visit(&prefix[..self.prefix_len], 0, &self.powers, &mut |entry| {
                let (differences, support) = entry.differences(packed);
                // If both halves qualify, the left traversal already scored it.

                let current_half_has_no_mismatch = (differences & mask) == 0;
                let visiting_left_half = half == 0;
                let left_half_has_mismatch = (differences & left_mask) != 0;

                if current_half_has_no_mismatch && (visiting_left_half || left_half_has_mismatch) {
                    best.consider(
                        entry,
                        differences.count_ones() as u8,
                        support.count_ones() as u8,
                        max_edits,
                        policy,
                    );
                }
            });
        }

        match best.outcome() {
            Outcome::Hit(distance, barcode) => {
                let matched = barcode.to_ascii();
                let edit = if distance == 0 {
                    EditKind::Exact
                } else {
                    substitution(query, &matched, self.len)
                };
                Correction {
                    matched: Some(matched),
                    len: self.len,
                    edit,
                }
            }
            Outcome::Ambiguous(_) => Correction::ambiguous(),
            Outcome::NoMatch => Correction::no_match(),
        }
    }
}

#[inline]
fn low_mask(bits: usize) -> u32 {
    if bits >= 32 {
        u32::MAX
    } else {
        (1u32 << bits) - 1
    }
}

fn substitution(query: &[u8], matched: &[u8; MAX_BARCODE_LEN], len: usize) -> EditKind {
    for (pos, (&query_base, &matched_base)) in
        query.iter().zip(matched.iter()).take(len).enumerate()
    {
        if query_base != b'N' && matched_base != b'N' && query_base != matched_base {
            return EditKind::Substitution {
                pos: pos as u8,
                base: matched_base,
            };
        }
    }
    EditKind::Exact
}

#[derive(Default)]
struct Best {
    entry: Option<(u8, u8, Packed)>,
    tied: bool,
}

impl Best {
    fn consider(
        &mut self,
        barcode: Packed,
        mismatches: u8,
        support: u8,
        max_edits: u8,
        policy: AmbiguousPolicy,
    ) {
        if mismatches > max_edits {
            return;
        }

        if let Some((best_distance, best_support, best_barcode)) = self.entry {
            match (mismatches, Reverse(support)).cmp(&(best_distance, Reverse(best_support))) {
                Ordering::Greater => return,
                Ordering::Less => {
                    self.entry = Some((mismatches, support, barcode));
                    self.tied = false;
                    return;
                }
                Ordering::Equal => {
                    if barcode == best_barcode {
                        return;
                    }
                    match policy {
                        AmbiguousPolicy::Unique => {
                            self.tied = true;
                            return;
                        }
                        AmbiguousPolicy::First => return,
                        AmbiguousPolicy::PreferConcrete => {
                            if compare_preference(barcode, best_barcode) == Ordering::Less {
                                self.entry = Some((mismatches, support, barcode));
                                self.tied = false;
                            }
                            return;
                        }
                    }
                }
            }
        }

        self.entry = Some((mismatches, support, barcode));
        self.tied = false;
    }

    fn outcome(self) -> Outcome {
        match self.entry {
            None => Outcome::NoMatch,
            Some((distance, _, _)) if self.tied => Outcome::Ambiguous(distance),
            Some((distance, _, barcode)) => Outcome::Hit(distance, barcode),
        }
    }
}

fn compare_preference(a: Packed, b: Packed) -> Ordering {
    a.n_bases()
        .cmp(&b.n_bases())
        .then_with(|| a.cmp_positional(b))
}

#[cfg(test)]
mod tests {
    use super::*;

    const A32: &str = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
    const C32: &str = "CAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
    const T32: &str = "TAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
    const N32: &str = "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN";
    const N_AT_15: &str = "AAAAAAAAAAAAAAANAAAAAAAAAAAAAAAA";
    const A28: &str = "AAAAAAAAAAAAAAAAAAAAAAAAAAAA";

    fn whitelist(seqs: &[&str]) -> Whitelist {
        Whitelist::from_ascii(seqs).unwrap()
    }

    fn index(seqs: &[&str]) -> BarcodeIndex {
        BarcodeIndex::build(whitelist(seqs), DEFAULT_PREFIX_LEN).unwrap()
    }

    fn matched(correction: Correction) -> Option<Vec<u8>> {
        correction
            .matched
            .map(|barcode| barcode[..correction.len].to_vec())
    }

    #[test]
    fn exact_and_substitution_outcomes() {
        let idx = index(&[A32]);
        let exact = idx.correct(A32.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
        assert_eq!(matched(exact), Some(A32.as_bytes().to_vec()));
        assert_eq!(exact.edit, EditKind::Exact);

        let substitution = idx.correct(C32.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
        assert_eq!(matched(substitution), Some(A32.as_bytes().to_vec()));
        assert_eq!(
            substitution.edit,
            EditKind::Substitution { pos: 0, base: b'A' }
        );

        let no_substitution = idx.correct(C32.as_bytes(), 0, AmbiguousPolicy::PreferConcrete);
        assert!(no_substitution.matched.is_none());
        assert_eq!(no_substitution.edit, EditKind::NoMatch);
    }

    #[test]
    fn n_is_a_wildcard_on_both_sides() {
        let concrete = index(&[A32]);
        let query_n = concrete.correct(N_AT_15.as_bytes(), 1, AmbiguousPolicy::Unique);
        assert_eq!(matched(query_n), Some(A32.as_bytes().to_vec()));
        assert_eq!(query_n.edit, EditKind::Exact);

        let whitelist_n = index(&[N_AT_15]);
        let concrete_query = whitelist_n.correct(A32.as_bytes(), 1, AmbiguousPolicy::Unique);
        assert_eq!(matched(concrete_query), Some(N_AT_15.as_bytes().to_vec()));
        assert_eq!(concrete_query.edit, EditKind::Exact);

        let both_n = whitelist_n.correct(N_AT_15.as_bytes(), 1, AmbiguousPolicy::Unique);
        assert_eq!(matched(both_n), Some(N_AT_15.as_bytes().to_vec()));
        assert_eq!(both_n.edit, EditKind::Exact);
    }

    #[test]
    fn all_n_query_is_no_match() {
        let idx = index(&[A32]);
        let correction = idx.correct(N32.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
        assert!(correction.matched.is_none());
        assert_eq!(correction.edit, EditKind::NoMatch);
    }

    #[test]
    fn all_n_whitelist_matches_concrete_query() {
        let idx = index(&[N32]);
        let correction = idx.correct(A32.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
        assert_eq!(matched(correction), Some(N32.as_bytes().to_vec()));
        assert_eq!(correction.edit, EditKind::Exact);
    }

    #[test]
    fn unique_policy_reports_true_ties() {
        let idx = index(&[C32, T32]);
        let correction = idx.correct(A32.as_bytes(), 1, AmbiguousPolicy::Unique);
        assert!(correction.matched.is_none());
        assert_eq!(correction.edit, EditKind::Ambiguous);
    }

    #[test]
    fn prefer_concrete_breaks_ties_lexicographically() {
        let idx = index(&[T32, C32]);
        let correction = idx.correct(A32.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
        assert_eq!(matched(correction), Some(C32.as_bytes().to_vec()));
    }

    #[test]
    fn supports_28bp_with_a_custom_prefix() {
        let idx = BarcodeIndex::build(whitelist(&[A28]), 8).unwrap();
        assert_eq!(idx.l(), 28);
        assert_eq!(idx.prefix_len(), 8);
        let correction = idx.correct(A28.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
        assert_eq!(matched(correction), Some(A28.as_bytes().to_vec()));
    }

    #[test]
    fn rejects_invalid_length_or_prefix() {
        let short = Whitelist::from_ascii(&["A"]).unwrap();
        assert!(BarcodeIndex::build(short, 1).is_err());

        let short_half = "AAAAAAAAAAAAAAAAAAAA";
        let whitelist = Whitelist::from_ascii(&[short_half]).unwrap();
        let error = match BarcodeIndex::build(whitelist, 12) {
            Ok(_) => panic!("prefix longer than half must fail"),
            Err(error) => error.to_string(),
        };
        assert!(error.contains("half"));
    }
}

#[cfg(test)]
mod exhaustive_tests {
    use super::*;
    use std::cmp::Reverse;

    const BASES: [u8; 5] = *b"ATCGN";

    fn barcode(positions: &[(usize, u8)]) -> String {
        let mut bytes = vec![b'A'; 32];
        for &(pos, digit) in positions {
            bytes[pos] = BASES[digit as usize];
        }
        String::from_utf8(bytes).unwrap()
    }

    fn score(a: &[u8], b: &[u8]) -> (u8, u8) {
        let mut mismatches = 0;
        let mut support = 0;
        for (&a, &b) in a.iter().zip(b) {
            if a != b'N' && b != b'N' {
                if a == b {
                    support += 1;
                } else {
                    mismatches += 1;
                }
            }
        }
        (mismatches, support)
    }

    fn exhaustive(entries: &[String], query: &[u8]) -> Option<[u8; 32]> {
        let mut candidates: Vec<_> = entries
            .iter()
            .filter_map(|barcode| {
                let (mismatches, support) = score(barcode.as_bytes(), query);
                (mismatches <= 1).then_some((mismatches, support, barcode))
            })
            .collect();

        candidates.sort_unstable_by(|a, b| {
            a.0.cmp(&b.0)
                .then_with(|| Reverse(a.1).cmp(&Reverse(b.1)))
                .then_with(|| {
                    let a_n = a.2.bytes().filter(|&base| base == b'N').count();
                    let b_n = b.2.bytes().filter(|&base| base == b'N').count();
                    a_n.cmp(&b_n)
                })
                .then_with(|| a.2.cmp(b.2))
        });

        candidates.first().map(|candidate| {
            let mut matched = [0u8; 32];
            matched.copy_from_slice(candidate.2.as_bytes());
            matched
        })
    }

    #[test]
    fn bucket_lookup_matches_exhaustive_scoring() {
        let mut entries = Vec::new();
        for left in 0..5 {
            for boundary in 0..5 {
                for right in 0..5 {
                    entries.push(barcode(&[(0, left), (15, boundary), (16, right)]));
                }
            }
        }
        let refs: Vec<&str> = entries.iter().map(String::as_str).collect();
        let index =
            BarcodeIndex::build(Whitelist::from_ascii(&refs).unwrap(), DEFAULT_PREFIX_LEN).unwrap();

        for left in 0..5 {
            for boundary in 0..5 {
                for right in 0..5 {
                    for last in 0..5 {
                        let query = barcode(&[(0, left), (15, boundary), (16, right), (31, last)]);
                        let expected = exhaustive(&entries, query.as_bytes());
                        let correction =
                            index.correct(query.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
                        let actual = correction
                            .matched
                            .map(|matched| matched[..correction.len].to_vec());
                        assert_eq!(
                            actual,
                            expected.map(|barcode| barcode.to_vec()),
                            "query={query}"
                        );
                    }
                }
            }
        }
    }
}
