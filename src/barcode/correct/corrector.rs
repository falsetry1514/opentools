// ------------------
// 1. std
// ------------------
use std::io::Write;

// ------------------
// 2. external crates
// ------------------
use clap::ValueEnum;

// ------------------
// 3. inner crate
// ------------------
use super::candidate::{Best, Outcome};
use super::{BarcodeIndex, MAX_BARCODE_LEN};
use crate::barcode::distance::low_mask;
use crate::{barcode::packed::Packed, utils::error::AppError};

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum WhitelistN {
    #[default]
    Auto,
    Allow,
    Reject,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum QueryN {
    Mismatch,
    Wildcard,
    Reject,
}
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Algorithm {
    Exact,
    #[default]
    Substitution,
    Edit,
}
#[derive(Debug, Clone, Copy)]
pub struct Rules {
    algorithm: Algorithm,
    query_n: QueryN,
    policy: AmbiguousPolicy,
}

/// How to resolve candidates with identical mismatch/support scores.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, serde::Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum AmbiguousPolicy {
    /// Prefer fewer `N` bases, then lexicographically smaller barcode.
    PreferConcrete,
    /// Report ambiguous when the best candidates are different barcodes.
    Unique,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EditKind {
    Exact,
    Substitution { pos: u8, base: u8 },
    Insertion { pos: u8, base: u8 },
    Deletion { pos: u8, base: u8 },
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
            EditKind::Insertion { pos, base } => write!(w, "I{}>{}", pos + 1, base as char),
            EditKind::Deletion { pos, base } => write!(w, "D{}>{}", pos + 1, base as char),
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

impl BarcodeIndex {
    /// Correct one ASCII barcode of length `self.l()`.
    pub fn correct(&self, query: &[u8], max_edits: u8, policy: AmbiguousPolicy) -> Correction {
        let algorithm = if max_edits == 0 {
            Algorithm::Exact
        } else {
            Algorithm::Substitution
        };
        self.apply(
            query,
            self.rules(algorithm, None, policy)
                .expect("substitution is always supported"),
        )
    }
    pub fn rules(
        &self,
        algorithm: Algorithm,
        query_n: Option<QueryN>,
        policy: AmbiguousPolicy,
    ) -> Result<Rules, AppError> {
        if algorithm == Algorithm::Edit && self.n_aware {
            return Err(AppError::InvalidInput(
                "edit requires a concrete whitelist (no N and no forced allow)".into(),
            ));
        }
        Ok(Rules {
            algorithm,
            policy,
            query_n: query_n.unwrap_or(if self.n_aware {
                QueryN::Wildcard
            } else {
                QueryN::Mismatch
            }),
        })
    }
    pub fn apply(&self, query: &[u8], rules: Rules) -> Correction {
        Corrector::new(self, rules).apply(query)
    }
}

/// A borrowed index with fixed correction rules. No per-query allocation.
pub struct Corrector<'a> {
    index: &'a BarcodeIndex,
    rules: Rules,
}
impl<'a> Corrector<'a> {
    pub fn new(index: &'a BarcodeIndex, rules: Rules) -> Self {
        Self { index, rules }
    }
    pub fn apply(&self, query: &[u8]) -> Correction {
        let Rules {
            algorithm,
            policy,
            query_n,
        } = self.rules;
        let max_edits = u8::from(algorithm != Algorithm::Exact);
        let Some(packed) = Packed::from_ascii(query) else {
            return Correction::no_match();
        };
        if packed.len() != self.index.l() {
            return Correction::no_match();
        }
        let unknown = packed.words()[2];
        let penalty = if query_n == QueryN::Mismatch {
            unknown
        } else {
            0
        };
        if packed.is_all_n()
            || (unknown != 0 && query_n == QueryN::Reject)
            || penalty.count_ones() > max_edits as u32
            || (algorithm == Algorithm::Edit && self.index.n_aware)
        {
            return Correction::no_match();
        }

        let mut best = Best::default();
        let comparison = packed.comparison();
        if let Some(dense) = self.index.prefix_index() {
            let concrete_query = unknown == 0 && algorithm != Algorithm::Edit;
            if concrete_query {
                if dense.contains_concrete(packed) {
                    return Correction {
                        matched: Some(packed.to_ascii()),
                        len: self.index.l(),
                        edit: EditKind::Exact,
                    };
                }
                if algorithm == Algorithm::Exact && !self.index.n_aware {
                    return Correction::no_match();
                }
            }
            let left_mask = low_mask(dense.split());
            let right_mask = low_mask(self.index.l() - dense.split()) << dense.split();

            for half in 0..2 {
                // Every zero-distance candidate is compatible with the left prefix.
                if half == 1
                    && (algorithm == Algorithm::Exact
                        || (algorithm == Algorithm::Substitution
                            && matches!(best.entry, Some((0, _, _)))))
                {
                    break;
                }

                let mask = if half == 0 { left_mask } else { right_mask };
                let score = |entry: Packed| {
                    let (differences, support) = comparison.differences(entry);
                    let differences = differences | penalty;
                    // All supported algorithms allow at most one mismatch.
                    // Reject larger distances before counting support in dense buckets.
                    if differences & differences.wrapping_sub(1) != 0 || differences & mask != 0 {
                        return;
                    }
                    // An exact candidate was already scored in the left traversal.
                    if half == 1 && differences & left_mask == 0 {
                        return;
                    }
                    best.consider(
                        entry,
                        u8::from(differences != 0),
                        support.count_ones() as u8,
                        max_edits,
                        policy,
                    );
                };
                dense.visit_half(half, packed, concrete_query, score);
            }

            if algorithm == Algorithm::Edit
                && unknown == 0
                && !matches!(best.entry, Some((0, _, _)))
            {
                dense.visit_shifts(packed, |entry| {
                    if shift(packed, entry).is_some() {
                        best.consider(entry, 1, (self.index.l() - 1) as u8, 1, policy);
                    }
                });
            }
        } else {
            let shifts = algorithm == Algorithm::Edit && unknown == 0;
            self.index
                .visit_candidates(packed, algorithm == Algorithm::Exact, shifts, |entry| {
                    let (differences, support) = comparison.differences(entry);
                    let differences = differences | penalty;
                    if differences & differences.wrapping_sub(1) == 0 {
                        best.consider(
                            entry,
                            u8::from(differences != 0),
                            support.count_ones() as u8,
                            max_edits,
                            policy,
                        );
                    } else if shifts && shift(packed, entry).is_some() {
                        best.consider(entry, 1, (packed.len() - 1) as u8, 1, policy);
                    }
                });
        }
        match best.outcome() {
            Outcome::Hit(distance, barcode) => {
                let matched = barcode.to_ascii();
                let edit = if distance == 0 {
                    EditKind::Exact
                } else {
                    let differences = barcode.differences(packed).0 | penalty;
                    if differences.count_ones() == 1 {
                        let pos = differences.trailing_zeros() as u8;
                        EditKind::Substitution {
                            pos,
                            base: matched[pos as usize],
                        }
                    } else {
                        shift(packed, barcode).expect("validated shift")
                    }
                };
                Correction {
                    matched: Some(matched),
                    len: self.index.l(),
                    edit,
                }
            }
            Outcome::Ambiguous(_) => Correction::ambiguous(),
            Outcome::NoMatch => Correction::no_match(),
        }
    }
}

// Both sequences are concrete. Before the skipped position they must
// agree, and from that position to L-2 the displaced suffix must agree.
fn shift(query: Packed, reference: Packed) -> Option<EditKind> {
    let first_diff = query.differences(reference).0.trailing_zeros();
    let mask = low_mask(query.len() - 1);
    for (long, short, delete) in [(query, reference, true), (reference, query, false)] {
        let [a, b, _] = long.words();
        let [c, d, _] = short.words();
        let mismatch = (((a >> 1) ^ c) | ((b >> 1) ^ d)) & mask;
        let pos = 32 - mismatch.leading_zeros();
        if pos <= first_diff && pos < query.len() as u32 {
            let base = crate::barcode::codec::ALPHABET[long.base(pos as usize) as usize];
            let pos = pos as u8;
            return Some(if delete {
                EditKind::Deletion { pos, base }
            } else {
                EditKind::Insertion { pos, base }
            });
        }
    }
    None
}
