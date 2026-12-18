// ------------------
// 1. std
// ------------------
use std::io::{Read, Write};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{
    Packed,
    adaptive::{Adaptive, Keys, Main},
    layout::{MAX_DIRECT, MAX_EXPANDED},
    posting::Posting,
};
use crate::{
    barcode::distance::low_mask,
    index::storage::{read_words, write_words},
    utils::error::AppError,
};

// v6 adaptive data. Lengths are inferred from the stored counts and half widths.
// Validate the complete extent before allocating keys, IDs or bitmap words.
fn bad() -> AppError {
    AppError::CommandError("invalid adaptive index payload".into())
}

fn read32(input: &mut impl Read) -> Result<u32, AppError> {
    let mut x = [0; 4];
    input.read_exact(&mut x)?;
    Ok(u32::from_le_bytes(x))
}
fn words(input: &mut impl Read, n: usize) -> Result<Vec<u32>, AppError> {
    let mut v = Vec::with_capacity(n);
    read_words(input, n, |x| v.push(x))?;
    Ok(v)
}

fn emit64(out: &mut impl Write, v: &[u64]) -> Result<(), AppError> {
    for chunk in v.chunks(4096) {
        let mut buf = [0; 32768];
        for (bytes, x) in buf.chunks_exact_mut(8).zip(chunk) {
            bytes.copy_from_slice(&x.to_le_bytes())
        }
        out.write_all(&buf[..chunk.len() * 8])?;
    }
    Ok(())
}
fn read64(input: &mut impl Read, n: usize) -> Result<Vec<u64>, AppError> {
    let mut v = vec![0u64; n];
    for chunk in v.chunks_mut(4096) {
        let mut buf = [0; 32768];
        input.read_exact(&mut buf[..chunk.len() * 8])?;
        for (x, bytes) in chunk.iter_mut().zip(buf.chunks_exact(8)) {
            *x = u64::from_le_bytes(bytes.try_into().unwrap());
        }
    }
    Ok(v)
}

fn write_pair(out: &mut impl Write, pair: &[Posting; 2]) -> Result<(), AppError> {
    for p in pair {
        write_words(out, p.offsets.iter().copied())?;
        write_words(out, p.ids.iter().copied())?;
    }
    Ok(())
}
fn pair_size(l: usize, counts: [usize; 2]) -> u64 {
    [l / 2, l - l / 2]
        .into_iter()
        .zip(counts)
        .map(|(width, n)| 4 * (1 + Posting::buckets(n, width) as u64 + n as u64))
        .sum()
}
fn read_pair(
    input: &mut impl Read,
    l: usize,
    counts: [usize; 2],
    limit: usize,
) -> Result<[Posting; 2], AppError> {
    let mut read = |width, n| {
        let offsets = words(input, Posting::buckets(n, width) + 1)?;
        if offsets[0] != 0
            || offsets.last() != Some(&(n as u32))
            || offsets.windows(2).any(|x| x[0] > x[1])
        {
            return Err(bad());
        }
        let ids = words(input, n)?;
        if ids.iter().any(|&id| id as usize >= limit) {
            return Err(bad());
        }
        Ok(Posting { offsets, ids })
    };
    Ok([read(l / 2, counts[0])?, read(l - l / 2, counts[1])?])
}

impl Adaptive {
    pub(super) fn write(&self, out: &mut impl Write) -> Result<(), AppError> {
        out.write_all(&(self.ambiguous.len() as u32).to_le_bytes())?;
        for h in 0..2 {
            let size = self.aux.as_ref().map_or(0, |a| a[h].ids.len() as u32);
            out.write_all(&size.to_le_bytes())?;
        }
        match &self.main {
            Main::Direct(bits) => emit64(out, bits)?,
            Main::Hash { keys, halves } => {
                match keys {
                    Keys::Small(v) => write_words(out, v.iter().copied())?,
                    Keys::Long(v) => emit64(out, v)?,
                }
                write_pair(out, halves)?;
            }
        }
        write_words(out, self.ambiguous.iter().flat_map(|x| x.words()))?;
        if let Some(aux) = &self.aux {
            write_pair(out, aux)?;
        }
        Ok(())
    }

    pub(super) fn read(
        input: &mut impl Read,
        l: usize,
        total: usize,
        bytes: u64,
        direct: bool,
        aware: bool,
        hashed: bool,
    ) -> Result<Self, AppError> {
        let n = read32(input)? as usize;
        let counts = [read32(input)? as usize, read32(input)? as usize];
        let m = total.checked_sub(n).ok_or_else(bad)?;
        if (n > 0 && !aware)
            || (direct && l > MAX_DIRECT)
            || (hashed && (n == 0 || counts.iter().any(|&x| x < n)))
            || (!hashed && counts != [0, 0])
            || counts[0] as u64 + counts[1] as u64 > MAX_EXPANDED
        {
            return Err(bad());
        }
        let main_bytes = if direct {
            (1u64 << (2 * l)).div_ceil(64) * 8
        } else {
            m as u64 * if l <= 16 { 4 } else { 8 } + pair_size(l, [m, m])
        };
        let expected =
            12 + main_bytes + 12 * n as u64 + if hashed { pair_size(l, counts) } else { 0 };
        if bytes != expected {
            return Err(bad());
        }
        let main = if direct {
            let bits = read64(input, (main_bytes / 8) as usize)?;
            if (l == 2 && bits[0] >> 16 != 0)
                || bits.iter().map(|x| x.count_ones() as usize).sum::<usize>() != m
            {
                return Err(bad());
            }
            Main::Direct(bits)
        } else {
            let keys = if l <= 16 {
                let v = words(input, m)?;
                if l < 16 && v.iter().any(|k| k >> (2 * l) != 0) {
                    return Err(bad());
                }
                Keys::Small(v)
            } else {
                let v = read64(input, m)?;
                if l < 32 && v.iter().any(|k| k >> (2 * l) != 0) {
                    return Err(bad());
                }
                Keys::Long(v)
            };
            Main::Hash {
                keys,
                halves: read_pair(input, l, [m, m], m)?,
            }
        };
        let mut ambiguous = Vec::with_capacity(n);
        let mask = low_mask(l);
        let mut actual = [0u64; 2];
        for _ in 0..n {
            let a = read32(input)?;
            let b = read32(input)?;
            let u = read32(input)?;
            if u == 0 || (a | b) & u != 0 || (a | b | u) & !mask != 0 {
                return Err(bad());
            }
            if hashed {
                let right = (u >> (l / 2)).count_ones();
                actual[0] += 1u64 << (2 * (u.count_ones() - right));
                actual[1] += 1u64 << (2 * right);
                if actual[0] + actual[1] > MAX_EXPANDED {
                    return Err(bad());
                }
            }
            ambiguous.push(Packed::from_words([a, b, u], l));
        }
        if counts.map(|v| v as u64) != actual {
            return Err(bad());
        }
        let aux = if hashed {
            Some(read_pair(input, l, counts, n)?)
        } else {
            None
        };
        Ok(Self {
            main,
            ambiguous,
            aux,
        })
    }
}
