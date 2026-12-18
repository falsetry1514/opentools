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
use super::{
    Packed, key,
    layout::{HASH_MIN, Plan},
    posting::Posting,
};
use crate::barcode::collection::BarcodeCollection;

pub(super) enum Keys {
    Small(Vec<u32>),
    Long(Vec<u64>),
}
impl Keys {
    pub fn get(&self, id: usize) -> u64 {
        match self {
            Self::Small(v) => v[id] as u64,
            Self::Long(v) => v[id],
        }
    }
}

pub(super) enum Main {
    Direct(Vec<u64>),
    Hash { keys: Keys, halves: [Posting; 2] },
}
pub(crate) struct Adaptive {
    pub(super) main: Main,
    pub(super) ambiguous: Vec<Packed>,
    pub(super) aux: Option<[Posting; 2]>,
}

impl Adaptive {
    pub(super) fn build(plan: Plan, packed: BarcodeCollection, n: usize) -> Self {
        let l = packed.width();
        let mut ambiguous = Vec::with_capacity(n);
        let concrete = packed.iter().filter_map(|p| {
            if p.words()[2] == 0 {
                Some(key::encode(p))
            } else {
                ambiguous.push(p);
                None
            }
        });
        let main = if plan == Plan::Direct {
            let mut bits = vec![0; (1usize << (2 * l)).div_ceil(64)];
            for v in concrete {
                bits[v as usize / 64] |= 1 << (v & 63);
            }
            Main::Direct(bits)
        } else {
            let m = packed.len() - n;
            let keys = if l <= 16 {
                let mut v = Vec::with_capacity(m);
                v.extend(concrete.map(|k| k as u32));
                Keys::Small(v)
            } else {
                let mut v = Vec::with_capacity(m);
                v.extend(concrete);
                Keys::Long(v)
            };
            drop(packed);
            let halves = Posting::pair(l, |i| keys.get(i), m);
            Main::Hash { keys, halves }
        };
        let aux = (n >= HASH_MIN).then(|| Posting::wildcard(l, &ambiguous));
        Self {
            main,
            ambiguous,
            aux,
        }
    }
    pub(super) fn name(&self) -> &'static str {
        let plan = match self.main {
            Main::Direct(_) => Plan::Direct,
            Main::Hash { .. } => Plan::Hash,
        };
        plan.name(!self.ambiguous.is_empty(), self.aux.is_some())
    }

    /// The callback verifies full sequences. A literal concrete hit dominates all other candidates.
    pub(crate) fn visit(
        &self,
        q: Packed,
        exact: bool,
        shifts: bool,
        mut visit: impl FnMut(Packed),
    ) {
        let l = q.len();
        let unknown = q.words()[2];
        let v = key::encode(q);
        let mut literal = false;
        match &self.main {
            Main::Direct(bits) => {
                let mut probe = |k: u64| {
                    if bits[k as usize / 64] & (1 << (k & 63)) != 0 {
                        visit(key::decode(k, l));
                    }
                };
                if unknown.count_ones() > 3 {
                    for (i, &word) in bits.iter().enumerate() {
                        let mut x = word;
                        while x != 0 {
                            visit(key::decode(i as u64 * 64 + x.trailing_zeros() as u64, l));
                            x &= x - 1;
                        }
                    }
                } else {
                    key::variants(v, unknown, &mut |k| {
                        if bits[k as usize / 64] & (1 << (k & 63)) != 0 {
                            literal |= unknown == 0;
                            probe(k);
                        }
                    });
                    if !literal && !exact {
                        key::variants(v, unknown, &mut |k| {
                            for i in 0..l {
                                if unknown & (1 << i) == 0 {
                                    for b in 1..4 {
                                        probe(k ^ (b << (2 * i)))
                                    }
                                }
                            }
                        });
                        if shifts {
                            direct_shifts(v, l, probe)
                        }
                    }
                }
            }
            Main::Hash { keys, halves } => {
                let split = l / 2;
                for (h, half) in halves.iter().enumerate() {
                    if h == 1 && (exact || literal) {
                        break;
                    }
                    let mut bucket = |k| {
                        for &id in half.get(k) {
                            let value = keys.get(id as usize);
                            if unknown == 0 && v == value {
                                literal = true;
                                visit(q);
                                break;
                            }
                            visit(key::decode(value, l));
                        }
                    };
                    // Bound expansion independently for each half. A full scan covers all shifts too.
                    let right = (unknown >> split).count_ones();
                    if (if h == 0 {
                        unknown.count_ones() - right
                    } else {
                        right
                    }) > 3
                    {
                        for &id in &half.ids {
                            visit(key::decode(keys.get(id as usize), l));
                        }
                        break;
                    }
                    key::half(q, h == 1, &mut bucket);
                    if h == 1 && shifts {
                        bucket(v >> (2 * (split - 1)) & ((1u64 << (2 * (l - split))) - 1));
                        for b in 0..4 {
                            bucket((v >> (2 * (split + 1))) | (b << (2 * (l - split - 1))))
                        }
                    }
                }
            }
        }
        if literal || self.ambiguous.is_empty() {
            return;
        }
        if let Some(tables) = &self.aux
            && unknown.count_ones() <= 3
        {
            for (h, half) in tables.iter().enumerate().take(if exact { 1 } else { 2 }) {
                key::half(q, h == 1, |k| {
                    for &id in half.get(k) {
                        visit(self.ambiguous[id as usize])
                    }
                });
            }
        } else {
            for &p in &self.ambiguous {
                visit(p)
            }
        }
    }
}

// Direct keys are at most 14 bp. Preserve the prefix before each possible gap.
fn direct_shifts(v: u64, l: usize, mut visit: impl FnMut(u64)) {
    let mask = (1u64 << (2 * l)) - 1;
    for i in 0..l {
        let shift = 2 * i;
        let low = (1u64 << shift) - 1;
        let head = v & low;
        for b in 0..4 {
            visit(head | ((v >> 2) & !low) | (b << (2 * (l - 1))));
            visit(head | (((v & !low) << 2) & mask) | (b << shift));
        }
    }
}
