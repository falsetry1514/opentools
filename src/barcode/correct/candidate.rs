// ------------------
// 1. std
// ------------------
use std::cmp::{Ordering, Reverse};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::AmbiguousPolicy;
use crate::barcode::packed::Packed;

#[derive(Debug, Eq, PartialEq)]
pub(super) enum Outcome {
    Hit(u8, Packed),
    Ambiguous(u8),
    NoMatch,
}

#[derive(Default)]
pub(super) struct Best {
    pub(super) entry: Option<(u8, u8, Packed)>,
    tied: bool,
}

impl Best {
    #[inline(never)]
    pub(super) fn consider(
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

    pub(super) fn outcome(self) -> Outcome {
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
