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
// (none)

/// Persisted OTBC bitplanes use ATCGN and accept uppercase only.
pub(crate) const ALPHABET: [u8; 5] = *b"ATCGN";

#[inline]
pub(crate) fn plane_digit(base: u8) -> Option<u8> {
    ALPHABET
        .iter()
        .position(|&candidate| candidate == base)
        .map(|d| d as u8)
}

/// OTTILE and sample membership use ACGTN, folding unknown digits to N.
pub(crate) const TILE_ALPHABET: [u8; 5] = *b"ACGTN";
#[inline]
pub(crate) fn digit(base: u8) -> u8 {
    BASES[base as usize]
}

// Two bits per base. Both mask bits are set for A/C/G/T and clear for N.
// Thus a mismatch counts only at positions known on BOTH sides.
#[derive(Clone, Copy)]
pub(crate) struct Masked {
    bases: u128,
    known: u128,
}

const BASES: [u8; 256] = {
    let mut codes = [4; 256];
    codes[b'A' as usize] = 0;
    codes[b'a' as usize] = 0;
    codes[b'C' as usize] = 1;
    codes[b'c' as usize] = 1;
    codes[b'G' as usize] = 2;
    codes[b'g' as usize] = 2;
    codes[b'T' as usize] = 3;
    codes[b't' as usize] = 3;
    codes
};
impl Masked {
    pub(crate) fn pack(seq: &[u8]) -> Self {
        let (mut bases, mut known) = (0, 0);
        for &b in seq {
            let code = digit(b);
            bases = (bases << 2) | u128::from(code & 3);
            known = (known << 2) | if code < 4 { 3 } else { 0 };
        }
        Self { bases, known }
    }
    pub(crate) fn matches(self, other: Self) -> bool {
        ((self.bases ^ other.bases) & self.known & other.known) == 0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn persisted_alphabets_have_distinct_orders_and_input_rules() {
        for (i, b) in b"ATCGN".iter().copied().enumerate() {
            assert_eq!(plane_digit(b), Some(i as u8));
            assert_eq!(plane_digit(b.to_ascii_lowercase()), None);
        }
        for (i, b) in b"ACGTN".iter().copied().enumerate() {
            assert_eq!(digit(b), i as u8);
            assert_eq!(digit(b.to_ascii_lowercase()), i as u8);
        }
        assert_eq!(digit(b'R'), 4);
        assert_eq!(plane_digit(b'R'), None);
    }
}
