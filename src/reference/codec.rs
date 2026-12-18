//! Fixed-width ACGNT in ASCII order. The last group uses only its actual
//! digits, so equal-width keys compare exactly like their input strings.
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
use super::ResultBox;

const BASES: &[u8; 5] = b"ACGNT";
pub(super) const MAX_PACKED: usize = packed_len(64);
pub(super) const fn packed_len(width: usize) -> usize {
    width.div_ceil(3)
}
pub(super) const fn stride(width: usize) -> usize {
    8 + packed_len(width)
}

// Invalid bytes contribute at least 256, outside the valid range 0..125.
const fn weights(place: u16) -> [u16; 256] {
    let mut table = [256; 256];
    let mut i = 0;
    while i < BASES.len() {
        table[BASES[i] as usize] = i as u16 * place;
        i += 1;
    }
    table
}
static HIGH: [u16; 256] = weights(25);
static MIDDLE: [u16; 256] = weights(5);
static LOW: [u16; 256] = weights(1);
static TRIPLETS: [[u8; 3]; 125] = {
    let mut table = [[0; 3]; 125];
    let mut i = 0;
    while i < table.len() {
        table[i] = [BASES[i / 25], BASES[i / 5 % 5], BASES[i % 5]];
        i += 1;
    }
    table
};

pub(super) fn encode<'a>(seq: &[u8], buf: &'a mut [u8; MAX_PACKED]) -> ResultBox<&'a [u8]> {
    let out = &mut buf[..packed_len(seq.len())];
    let mut chunks = seq.chunks_exact(3);
    for (triple, byte) in chunks.by_ref().zip(out.iter_mut()) {
        let value = HIGH[triple[0] as usize] + MIDDLE[triple[1] as usize] + LOW[triple[2] as usize];
        if value >= 125 {
            return Err("invalid barcode in chip".into());
        }
        *byte = value as u8;
    }
    let tail = match chunks.remainder() {
        [x, y] => MIDDLE[*x as usize] + LOW[*y as usize],
        [x] => LOW[*x as usize],
        _ => return Ok(out),
    };
    if tail >= 25 {
        return Err("invalid barcode in chip".into());
    }
    out[out.len() - 1] = tail as u8;
    Ok(out)
}

pub(super) fn decode(key: &[u8], out: &mut [u8]) -> ResultBox<()> {
    if key.len() != packed_len(out.len()) {
        return Err("invalid packed barcode length".into());
    }
    let mut chunks = out.chunks_exact_mut(3);
    for (triple, &digit) in chunks.by_ref().zip(key) {
        triple.copy_from_slice(
            TRIPLETS
                .get(digit as usize)
                .ok_or("invalid packed barcode")?,
        );
    }
    let tail = chunks.into_remainder();
    if !tail.is_empty() {
        let digit = key[key.len() - 1] as usize;
        if digit >= if tail.len() == 1 { 5 } else { 25 } {
            return Err("invalid packed barcode tail".into());
        }
        tail.copy_from_slice(&TRIPLETS[digit][3 - tail.len()..]);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn all_widths_and_ascii_order() {
        for width in 2..=64 {
            let mut seq = vec![b'T'; width];
            for i in 0..width {
                let mut previous = None;
                for &base in BASES {
                    seq[i] = base;
                    let mut buf = [0; MAX_PACKED];
                    let key = encode(&seq, &mut buf).unwrap();
                    let expected: Vec<_> = seq
                        .chunks(3)
                        .map(|q| {
                            q.iter().fold(0u8, |n, c| {
                                5 * n + BASES.iter().position(|x| x == c).unwrap() as u8
                            })
                        })
                        .collect();
                    assert_eq!(key, expected);
                    if let Some(last) = previous {
                        assert!(last < expected);
                    }
                    previous = Some(expected);
                    let mut decoded = vec![0; width];
                    decode(key, &mut decoded).unwrap();
                    assert_eq!(decoded, seq);
                }
            }
        }
    }
    #[test]
    fn malformed_records() {
        for seq in [b"XA".as_slice(), b"ACX", b"ACGTX", b"ACGX"] {
            assert!(encode(seq, &mut [0; MAX_PACKED]).is_err());
        }
        for (key, width) in [
            (&[125][..], 3),
            (&[25][..], 2),
            (&[1, 5][..], 4),
            (&[1][..], 4),
        ] {
            assert!(decode(key, &mut vec![0; width]).is_err());
        }
    }
}
