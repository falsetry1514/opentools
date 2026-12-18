//! OTBC10v6: signature, width/prefix/count (u32 LE), layout flags, payload, CRC32.
//! The checksum covers all bytes between the signature and the checksum.
// ------------------
// 1. std
// ------------------
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::entries::Entries;
use super::{
    Backend, BarcodeIndex, Half,
    adaptive::{Adaptive, Main},
};
use crate::barcode::packed::{MAX_BARCODE_LEN, MAX_PREFIX_LEN};
use crate::index::{
    directory::Dense,
    storage::{self, read_words, write_words},
};
use crate::utils::error::AppError;

const V6: &[u8; 8] = b"OTBC10v6";
struct Checked<T>(T, crc32fast::Hasher);
impl<T: Read> Read for Checked<T> {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        let n = self.0.read(dst)?;
        self.1.update(&dst[..n]);
        Ok(n)
    }
}
impl<T: Write> Write for Checked<T> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let n = self.0.write(data)?;
        self.1.update(&data[..n]);
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}
impl BarcodeIndex {
    pub fn save(&self, path: &Path) -> Result<(), AppError> {
        let mut file = File::create_new(path)?;
        let result = (|| -> Result<(), AppError> {
            file.write_all(V6)?;
            let mut out =
                BufWriter::with_capacity(1 << 20, Checked(file, crc32fast::Hasher::new()));
            for v in [self.l(), self.prefix_len(), self.len()] {
                out.write_all(&(v as u32).to_le_bytes())?;
            }
            let flags = match &self.backend {
                Backend::Dense(d) => [0, self.n_aware as u8, 0, d.powers[1] as u8],
                Backend::Adaptive(a) => [
                    if matches!(a.main, Main::Direct(_)) {
                        1
                    } else {
                        2
                    },
                    self.n_aware as u8,
                    a.aux.is_some() as u8,
                    0,
                ],
            };
            out.write_all(&flags)?;
            match &self.backend {
                Backend::Adaptive(a) => a.write(&mut out)?,
                Backend::Dense(dense) => {
                    for half in &dense.halves {
                        write_words(&mut out, half.offsets.iter().copied())?;
                        match &half.entries {
                            Entries::Short2(v) => out.write_all(v.as_flattened())?,
                            Entries::Medium2(v) => {
                                for chunk in v.as_flattened().chunks(8192) {
                                    let mut bytes = [0u8; 16384];
                                    for (word, dst) in chunk.iter().zip(bytes.chunks_exact_mut(2)) {
                                        dst.copy_from_slice(&word.to_le_bytes());
                                    }
                                    out.write_all(&bytes[..chunk.len() * 2])?;
                                }
                            }
                            Entries::Long2(v) => {
                                write_words(&mut out, v.as_flattened().iter().copied())?
                            }
                            Entries::Short(v) => out.write_all(v.as_flattened())?,
                            Entries::Medium(v) => {
                                for chunk in v.as_flattened().chunks(8192) {
                                    let mut bytes = [0u8; 16384];
                                    for (word, dst) in chunk.iter().zip(bytes.chunks_exact_mut(2)) {
                                        dst.copy_from_slice(&word.to_le_bytes());
                                    }
                                    out.write_all(&bytes[..chunk.len() * 2])?;
                                }
                            }
                            Entries::Long(v) => {
                                write_words(&mut out, v.as_flattened().iter().copied())?
                            }
                        }
                    }
                }
            }
            let Checked(mut file, hash) = out.into_inner().map_err(|e| e.into_error())?;
            file.write_all(&hash.finalize().to_le_bytes())?;
            file.sync_all()?;
            Ok(())
        })();
        if result.is_err() {
            let _ = std::fs::remove_file(path);
        }
        result
    }

    pub fn load(path: &Path) -> Result<Self, AppError> {
        let mut file = File::open(path)?;
        let length = file.metadata()?.len();
        let magic = storage::read_prefix::<8>(&mut file)?;
        if &magic != V6 {
            return Err(invalid(
                "expected OTBC10v6 barcode.index. Rebuild with build-index or build-reference",
            ));
        }
        let payload = length
            .checked_sub(28)
            .ok_or_else(|| invalid("truncated v6 index"))?;
        // Bound scratch space for small bitmaps. Read the checksum sequentially.
        let mut reader = BufReader::with_capacity(
            (length - 12).min(64 * 1024) as usize,
            Checked(file.take(length - 12), crc32fast::Hasher::new()),
        );
        let index = Self::read_data(&mut reader, payload)?;
        if !reader.buffer().is_empty() {
            return Err(invalid("unexpected data in index"));
        }
        let Checked(take, hash) = reader.into_inner();
        let crc = u32::from_le_bytes(storage::read_prefix(&mut take.get_ref())?);
        if take.limit() != 0 || crc != hash.finalize() {
            return Err(invalid("index checksum mismatch"));
        }
        Ok(index)
    }

    fn read_data(mut input: impl Read, bytes: u64) -> Result<Self, AppError> {
        let barcode_len = u32::from_le_bytes(storage::read_prefix(&mut input)?) as usize;
        let prefix_len = u32::from_le_bytes(storage::read_prefix(&mut input)?) as usize;
        let count = u32::from_le_bytes(storage::read_prefix(&mut input)?);
        if !(2..=MAX_BARCODE_LEN).contains(&barcode_len) || count == 0 {
            return Err(invalid("invalid index width or count"));
        }
        let concrete = match storage::read_prefix::<4>(&mut input)? {
            [0, 0, 0, 4] => true,
            [0, 1, 0, 5] => false,
            [kind @ (1 | 2), aware @ 0..=1, aux @ 0..=1, 0] if prefix_len == 0 => {
                let a = Adaptive::read(
                    &mut input,
                    barcode_len,
                    count as usize,
                    bytes,
                    kind == 1,
                    aware == 1,
                    aux == 1,
                )?;
                return Ok(Self {
                    len: barcode_len,
                    count: count as usize,
                    n_aware: aware == 1,
                    backend: Backend::Adaptive(a),
                });
            }
            _ => return Err(invalid("invalid index layout flags")),
        };
        if prefix_len == 0 || prefix_len > MAX_PREFIX_LEN || prefix_len > barcode_len / 2 {
            return Err(invalid("invalid index prefix length"));
        }
        let planes = if concrete { 2 } else { 3 };

        let radix = if concrete { 4usize } else { 5usize };
        let buckets = radix.pow(prefix_len as u32);
        let bytes_per_plane = match barcode_len {
            2..=8 => 1,
            9..=16 => 2,
            _ => 4,
        };
        let expected = 2 * (4 * (buckets as u64 + 1) + planes * bytes_per_plane * u64::from(count));
        if bytes != expected {
            return Err(invalid("invalid index file size"));
        }

        let mut read_half = || -> Result<Half, AppError> {
            let mut offsets = Vec::with_capacity(buckets + 1);
            read_words(&mut input, buckets + 1, |word| offsets.push(word))?;
            let offsets = Dense::from_offsets(offsets, count)
                .ok_or_else(|| invalid("invalid index bucket offsets"))?;

            let mut entries = Entries::new(barcode_len, count as usize, concrete);

            let mask = u32::MAX >> (32 - barcode_len);
            match &mut entries {
                Entries::Short2(v) => read_planes::<1, 2, _>(&mut input, v, mask, |w| w as u8)?,
                Entries::Medium2(v) => read_planes::<2, 2, _>(&mut input, v, mask, |w| w as u16)?,
                Entries::Long2(v) => read_planes::<4, 2, _>(&mut input, v, mask, |w| w)?,
                Entries::Short(v) => read_planes::<1, 3, _>(&mut input, v, mask, |w| w as u8)?,
                Entries::Medium(v) => read_planes::<2, 3, _>(&mut input, v, mask, |w| w as u16)?,
                Entries::Long(v) => read_planes::<4, 3, _>(&mut input, v, mask, |w| w)?,
            };
            Ok(Half {
                offsets,
                entries,
                len: barcode_len,
            })
        };

        Ok(Self::from_parts(
            barcode_len,
            prefix_len,
            [read_half()?, read_half()?],
            radix,
            !concrete,
        ))
    }
}

// Dispatch once per half. Check width and disjoint bitplanes.
fn read_planes<const WIDTH: usize, const PLANES: usize, T>(
    input: &mut impl Read,
    entries: &mut [[T; PLANES]],
    mask: u32,
    narrow: impl Fn(u32) -> T,
) -> Result<(), AppError> {
    let stride = WIDTH * PLANES;
    let mut buf = vec![0; 4096 * stride];
    let mut used = 0u32;
    let mut overlap = 0u32;

    for block in entries.chunks_mut(4096) {
        let chunk = &mut buf[..block.len() * stride];
        input.read_exact(chunk)?;
        for (entry, row) in block.iter_mut().zip(chunk.chunks_exact(stride)) {
            let words: [u32; PLANES] = std::array::from_fn(|i| {
                let mut bytes = [0; 4];
                bytes[..WIDTH].copy_from_slice(&row[i * WIDTH..(i + 1) * WIDTH]);
                u32::from_le_bytes(bytes)
            });
            let bases = words[0] | words[1];
            let n = words.get(2).copied().unwrap_or(0);
            used |= bases | n;
            overlap |= bases & n;

            *entry = words.map(&narrow);
        }
        if used & !mask != 0 || overlap != 0 {
            return Err(invalid("invalid barcode bitplanes"));
        }
    }
    Ok(())
}

fn invalid(message: impl Into<String>) -> AppError {
    AppError::CommandError(message.into())
}

#[cfg(test)]
mod tests {
    // ------------------
    // 1. std
    // ------------------
    use std::time::{SystemTime, UNIX_EPOCH};

    // ------------------
    // 2. external crates
    // ------------------
    // (none)

    // ------------------
    // 3. inner crate
    // ------------------
    use super::*;
    use crate::barcode::correct::Whitelist;

    fn temp_path() -> std::path::PathBuf {
        std::env::temp_dir().join(format!(
            "opentools-correct-index-{}-{}.idx",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ))
    }

    #[test]
    fn rejects_previous_versions() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("old.index");
        for v in 1..=5 {
            std::fs::write(&path, format!("OTBC10v{v}")).unwrap();
            assert!(
                matches!(BarcodeIndex::load(&path),Err(AppError::CommandError(m)) if m.contains("Rebuild"))
            );
        }
    }

    #[test]
    fn saves_and_loads_a_32bp_index() {
        let whitelist = Whitelist::from_ascii(&["AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"]).unwrap();
        let index = BarcodeIndex::build(whitelist, 10).unwrap();
        let path = temp_path();

        index.save(&path).unwrap();
        let loaded = BarcodeIndex::load(&path).unwrap();
        let correction = loaded.correct(
            b"CAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA",
            1,
            crate::barcode::correct::AmbiguousPolicy::PreferConcrete,
        );
        assert_eq!(
            correction
                .matched
                .map(|matched| matched[..correction.len].to_vec()),
            Some(b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA".to_vec())
        );
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn saves_and_loads_a_28bp_index_with_prefix_8() {
        let whitelist = Whitelist::from_ascii(&["ACGTACGTACGTACGTACGTACGTACGT"]).unwrap();
        let index = BarcodeIndex::build(whitelist, 8).unwrap();
        let path = temp_path();

        index.save(&path).unwrap();
        let loaded = BarcodeIndex::load(&path).unwrap();
        assert_eq!(loaded.l(), 28);
        assert_eq!(loaded.prefix_len(), 8);
        let correction = loaded.correct(
            b"ACGTACGTACGTACGTACGTACGTACGA",
            1,
            crate::barcode::correct::AmbiguousPolicy::PreferConcrete,
        );
        assert_eq!(
            correction
                .matched
                .map(|matched| matched[..correction.len].to_vec()),
            Some(b"ACGTACGTACGTACGTACGTACGTACGT".to_vec())
        );
        std::fs::remove_file(path).unwrap();
    }
}
