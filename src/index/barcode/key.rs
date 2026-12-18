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
use super::Packed;

// Interleave the two OTBC bitplanes. Position zero is the least significant pair.
#[inline]
fn spread(x: u32) -> u64 {
    let mut x = x as u64;
    x = (x | x << 16) & 0x0000ffff0000ffff;
    x = (x | x << 8) & 0x00ff00ff00ff00ff;
    x = (x | x << 4) & 0x0f0f0f0f0f0f0f0f;
    x = (x | x << 2) & 0x3333333333333333;
    (x | x << 1) & 0x5555555555555555
}

#[inline]
fn gather(mut x: u64) -> u32 {
    x &= 0x5555555555555555;
    x = (x | x >> 1) & 0x3333333333333333;
    x = (x | x >> 2) & 0x0f0f0f0f0f0f0f0f;
    x = (x | x >> 4) & 0x00ff00ff00ff00ff;
    x = (x | x >> 8) & 0x0000ffff0000ffff;
    (x | x >> 16) as u32
}

pub(super) fn encode(p: Packed) -> u64 {
    let [a, b, _] = p.words();
    spread(a) | (spread(b) << 1)
}

#[inline]
pub(super) fn decode(v: u64, l: usize) -> Packed {
    Packed::from_words([gather(v), gather(v >> 1), 0], l)
}

pub(super) fn variants(v: u64, unknown: u32, visit: &mut impl FnMut(u64)) {
    if unknown == 0 {
        visit(v);
        return;
    }
    let shift = 2 * unknown.trailing_zeros();
    for b in 0..4 {
        variants(v | (b << shift), unknown & (unknown - 1), visit);
    }
}

/// Enumerate only the unknown bases inside the selected half.
pub(super) fn half(p: Packed, right: bool, mut visit: impl FnMut(u64)) {
    let split = p.len() / 2;
    let mut v = encode(p);
    let mut n = p.words()[2];
    if right {
        v >>= 2 * split;
        n >>= split;
    } else {
        v &= (1u64 << (2 * split)) - 1;
        n &= (1u32 << split) - 1;
    }
    variants(v, n, &mut visit);
}
