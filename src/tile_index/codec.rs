// ------------------
// 1. std
// ------------------
use std::ops::Range;

// ------------------
// 2. external crates
// ------------------
use serde::{Deserialize, Serialize};

// ------------------
// 3. inner crate
// ------------------
use crate::barcode::codec::{TILE_ALPHABET, digit};

/// Stored in the header. n_spots is available before any barcode I/O.
/// Target 12–47 input rows per concrete bin, subject to seed length limits.
#[derive(Clone, Copy, Serialize, Deserialize, PartialEq, Debug)]
pub(super) struct Parameters {
    pub prefix: usize,
    pub window: usize,
    pub tile_bits: usize,
}

impl Parameters {
    pub fn choose(width: usize, spots: u64, tiles: usize) -> Self {
        let prefix = ((spots / 12).max(1).ilog(4) as usize).clamp(1, width.min(14));
        let window = prefix.min(10).min((width / 3).max(1));
        let tile_bits = ((usize::BITS - (tiles - 1).leading_zeros()) as usize).max(1);
        Self {
            prefix,
            window,
            tile_bits,
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct Layout {
    pub params: Parameters,
    pub width: usize,
    pub main: u32,
    pub windows: u32,
    pub tail: u32,
    pub sizes: [usize; 5],
    // Separate arithmetic blocks keep a 64-base barcode within two u128s.
    low: [usize; 5],
    pub shards: usize,
    pub legacy: bool,
}

fn bits(n: usize, radix: u128) -> usize {
    if n == 0 {
        0
    } else {
        (radix.pow(n as u32) - 1).ilog2() as usize + 1
    }
}

impl Layout {
    pub fn new(width: usize, params: Option<Parameters>, spots: u64) -> Self {
        let p = params.unwrap_or(Parameters {
            prefix: 14,
            window: 10,
            tile_bits: 12,
        });
        let main = 1 << (2 * p.prefix);
        let windows = 1 << (2 * p.window);
        let mut sizes = [0; 5];
        let mut low = [0; 5];
        for i in 0..5 {
            let (n, radix) = match i {
                0 => (width.saturating_sub(p.prefix), 4),
                4 => (width, 5),
                _ => (width.saturating_sub(p.window), 5),
            };
            low[i] = (bits(n.min(32), radix) + p.tile_bits).div_ceil(8);
            sizes[i] = low[i] + bits(n.saturating_sub(32), radix).div_ceil(8);
        }
        if params.is_none() {
            sizes = [6, 8, 8, 8, 11];
            low = sizes;
        }
        // Roughly 100M input rows per main scratch file. Tiny chips use one.
        let shards = spots
            .div_ceil(100_000_000)
            .clamp(1, 128)
            .next_power_of_two() as usize;
        Self {
            params: p,
            width,
            main,
            windows,
            tail: main + 3 * windows,
            sizes,
            low,
            shards,
            legacy: params.is_none(),
        }
    }

    pub fn parts(&self) -> usize {
        self.shards + 3 * self.shards.min(4) + 1
    }

    pub fn record_size(&self) -> usize {
        let need = (4 + self.sizes[0].max(self.sizes[1])).max(1 + self.sizes[4]);
        if need <= 12 {
            12
        } else if need <= 16 {
            16
        } else {
            28
        }
    }

    pub fn base(&self, class: usize) -> u32 {
        if class == 0 {
            0
        } else {
            self.main + (class as u32 - 1) * self.windows
        }
    }

    pub fn seed(&self, class: usize) -> Range<usize> {
        match class {
            0 => 0..self.params.prefix,
            4 => 0..0,
            k => (k - 1) * self.params.window..k * self.params.window,
        }
    }

    pub fn class(&self, key: u32) -> usize {
        if key < self.main {
            0
        } else {
            1 + ((key - self.main) / self.windows) as usize
        }
    }

    pub fn bin(&self, row: &[u8]) -> u32 {
        let n = u32::from_be_bytes(row[..4].try_into().unwrap());
        let class = (n >> 28) as usize;
        self.base(class) + if class == 4 { 0 } else { n & 0xfffffff }
    }

    pub fn part(&self, row: &[u8]) -> usize {
        let class = (row[0] >> 4) as usize;
        let key = (self.bin(row) - self.base(class)) as usize;
        let extra = self.shards.min(4);
        match class {
            0 => key * self.shards / self.main as usize,
            4 => self.parts() - 1,
            k => self.shards + (k - 1) * extra + key * extra / self.windows as usize,
        }
    }

    /// Each pair has one canonical seed. Fixed-width big-endian records sort
    /// by class, seed, payload and ordinal. The unseeded class needs one tag byte.
    pub fn encode<const N: usize>(&self, bc: &[u8], tile: usize) -> [u8; N] {
        let mut raw = 0u128;
        let mut unknown = 0u64;
        for &b in bc {
            let d = digit(b);
            raw = (raw << 2) | u128::from(d & 3);
            unknown = (unknown << 1) | u64::from(d == 4);
        }
        let mut row = [0; N];
        let class = if unknown == 0 {
            0
        } else {
            (1..=3)
                .find(|&c| {
                    let end = c * self.params.window;
                    end <= self.width
                        && (unknown >> (self.width - end)) & ((1 << self.params.window) - 1) == 0
                })
                .unwrap_or(4)
        };
        let seed = self.seed(class);
        if class == 4 {
            row[0] = 0x40
        } else {
            let key = (raw >> (2 * (self.width - seed.end))) & ((1 << (2 * seed.len())) - 1);
            row[..4].copy_from_slice(&(((class as u32) << 28) | key as u32).to_be_bytes());
        }
        let (mut hi, mut lo) = (0u128, 0u128);
        if class == 0 {
            let n = self.width - seed.end;
            let suffix = raw & ((1u128 << (2 * n)) - 1);
            hi = suffix >> 64;
            lo = suffix & u128::from(u64::MAX);
        } else {
            let split = (self.width - seed.len()).saturating_sub(32);
            for (i, &b) in bc[..seed.start].iter().chain(&bc[seed.end..]).enumerate() {
                let dest = if i < split { &mut hi } else { &mut lo };
                *dest = *dest * 5 + u128::from(digit(b));
            }
        }
        let low = self.low[class];
        let high = self.sizes[class] - low;
        row[N - low..].copy_from_slice(
            &((lo << self.params.tile_bits) | tile as u128).to_be_bytes()[16 - low..],
        );
        if high > 0 {
            row[N - low - high..N - low].copy_from_slice(&hi.to_be_bytes()[16 - high..]);
        }
        row
    }

    pub fn decoder(&self, key: u32) -> Decoder {
        let class = self.class(key);
        let seed = self.seed(class);
        let mut seq = [b'A'; 64];
        let mut value = key - self.base(class);
        for i in seed.clone().rev() {
            seq[i] = TILE_ALPHABET[(value & 3) as usize];
            value >>= 2
        }
        Decoder {
            seq,
            seed,
            class,
            width: self.width,
            low: self.low[class],
            tile_bits: self.params.tile_bits,
            legacy_pad: if class == 0 && self.legacy {
                32usize.saturating_sub(self.width)
            } else {
                0
            },
        }
    }
}

pub(super) struct Decoder {
    seq: [u8; 64],
    seed: Range<usize>,
    class: usize,
    width: usize,
    low: usize,
    tile_bits: usize,
    legacy_pad: usize,
}

impl Decoder {
    pub fn decode(&mut self, row: &[u8]) -> Result<(usize, &str), String> {
        let unpack = |bytes: &[u8]| bytes.iter().fold(0u128, |v, &b| (v << 8) | u128::from(b));
        let (a, b) = row.split_at(row.len() - self.low);
        let mut value = unpack(b);
        let tile = (value & ((1 << self.tile_bits) - 1)) as usize;
        value >>= self.tile_bits;
        if self.class == 0 {
            value >>= 2 * self.legacy_pad;
            for (j, i) in (self.seed.end..self.width).rev().enumerate() {
                if j == 32 {
                    value = unpack(a)
                }
                self.seq[i] = TILE_ALPHABET[(value & 3) as usize];
                value >>= 2;
            }
        } else {
            let mut n = 0;
            for i in (0..self.width).rev() {
                if self.seed.contains(&i) {
                    continue;
                }
                if n == 32 {
                    if value != 0 {
                        return Err("invalid barcode block".into());
                    }
                    value = unpack(a)
                }
                self.seq[i] = TILE_ALPHABET[(value % 5) as usize];
                value /= 5;
                n += 1;
            }
        }
        if value != 0 {
            return Err("invalid packed barcode".into());
        }
        Ok((
            tile,
            std::str::from_utf8(&self.seq[..self.width]).expect("nucleotide alphabet"),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn check<const N: usize>(layout: Layout, seq: &[u8], tile: usize) {
        let row = layout.encode::<N>(seq, tile);
        let key = layout.bin(&row);
        assert!(layout.part(&row) < layout.parts());
        let n = layout.sizes[layout.class(key)];
        let mut decoder = layout.decoder(key);
        let (ordinal, bc) = decoder.decode(&row[N - n..]).unwrap();
        assert_eq!(ordinal, tile);
        assert_eq!(bc.as_bytes(), seq);
    }

    #[test]
    fn adaptive_layout_round_trips() {
        for width in 2..=64 {
            for (spots, tiles) in [
                (1, 1),
                (20000000, 315),
                (12092900200, 3744),
                (4097, 4097),
                (1 << 30, 1 << 20),
            ] {
                let p = Parameters::choose(width, spots, tiles);
                let layout = Layout::new(width, Some(p), spots);
                for step in 0..6 {
                    let mut seq = vec![b'T'; width];
                    if step == 5 {
                        seq.fill(b'N')
                    } else if step > 0 {
                        for i in (step - 1..width).step_by(7) {
                            seq[i] = b'N'
                        }
                    }
                    match layout.record_size() {
                        12 => check::<12>(layout, &seq, tiles - 1),
                        16 => check::<16>(layout, &seq, tiles - 1),
                        _ => check::<28>(layout, &seq, tiles - 1),
                    }
                }
            }
        }
    }
    #[test]
    fn chooses_prefix_and_ordinal_by_cardinality() {
        let gm = Parameters::choose(32, 21205987, 279);
        assert_eq!((gm.prefix, gm.window, gm.tile_bits), (10, 10, 9));
        let s4 = Parameters::choose(32, 12092900200, 3744);
        assert_eq!((s4.prefix, s4.window, s4.tile_bits), (14, 10, 12));
        assert_eq!(Parameters::choose(8, 12092900200, 4097).prefix, 8);
        assert_eq!(Parameters::choose(8, 12092900200, 4097).tile_bits, 13);
    }
}
