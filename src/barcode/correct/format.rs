//! On-disk format for the indexed correction.
//!
//! Format `OTBC10v2`:
//!
//! ```text
//! magic:      "OTBC10v2" (8 bytes)
//! length:     u32 LE
//! prefix_len: u32 LE
//! count:      u32 LE
//! per half:
//!   offsets: (5^prefix_len + 1) u32 LE
//!   entries: count * 3 u32 LE
//! ```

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
use crate::utils::error::AppError;
use super::index::BarcodeIndex;
use super::index::Half;
use super::packed::{MAX_BARCODE_LEN, MAX_PREFIX_LEN, Packed};

const INDEX_MAGIC: &[u8; 8] = b"OTBC10v2";

impl BarcodeIndex {
    pub fn save(&self, path: &Path) -> Result<(), AppError> {
        let file = File::create_new(path)?;
        let result = (|| -> Result<(), AppError> {
            let mut out = BufWriter::with_capacity(1 << 20, file);
            out.write_all(INDEX_MAGIC)?;
            out.write_all(&(self.l() as u32).to_le_bytes())?;
            out.write_all(&(self.prefix_len() as u32).to_le_bytes())?;
            out.write_all(&(self.len() as u32).to_le_bytes())?;
            for half in &self.halves {
                write_words(&mut out, half.offsets.iter().copied())?;
                write_words(
                    &mut out,
                    half.entries.iter().flat_map(|entry| entry.words()),
                )?;
            }
            out.flush()?;
            out.get_ref().sync_all()?;
            Ok(())
        })();

        if result.is_err() {
            let _ = std::fs::remove_file(path);
        }
        result
    }

    /// Load an `OTBC10v2` index. Other format versions are rejected.
    pub fn load(path: &Path) -> Result<Self, AppError> {
        let file = File::open(path)?;
        let length = file.metadata()?.len();
        let mut input = BufReader::with_capacity(1 << 20, file);

        let mut magic = [0u8; 8];
        input.read_exact(&mut magic)?;

        if &magic != INDEX_MAGIC {
            return Err(invalid("invalid index magic or format version"));
        }

        let mut header = [0u8; 12];
        input.read_exact(&mut header)?;
        let barcode_len = u32::from_le_bytes(header[0..4].try_into().expect("4 bytes")) as usize;
        let prefix_len = u32::from_le_bytes(header[4..8].try_into().expect("4 bytes")) as usize;
        let count = u32::from_le_bytes(header[8..12].try_into().expect("4 bytes"));

        if !(2..=MAX_BARCODE_LEN).contains(&barcode_len) {
            return Err(invalid(format!(
                "invalid index barcode length {barcode_len}"
            )));
        }
        if prefix_len == 0 || prefix_len > MAX_PREFIX_LEN || prefix_len > barcode_len / 2 {
            return Err(invalid(format!(
                "invalid index prefix length {prefix_len} for {barcode_len} bp barcode"
            )));
        }
        if count == 0 {
            return Err(invalid("invalid index: zero barcodes"));
        }

        let buckets = 5usize.pow(prefix_len as u32);
        let expected = (magic.len() + header.len()) as u64 + 2 * (4 * (buckets as u64 + 1) + 12 * u64::from(count));
        if length != expected {
            return Err(invalid("invalid index file size"));
        }

        let mut read_half = || -> Result<Half, AppError> {
            let mut offsets = Vec::with_capacity(buckets + 1);
            read_words(&mut input, buckets + 1, |word| offsets.push(word))?;
            if offsets[0] != 0
                || offsets[buckets] != count
                || offsets.windows(2).any(|pair| pair[0] > pair[1])
            {
                return Err(invalid("invalid index bucket offsets"));
            }

            let mut entries = Vec::with_capacity(count as usize);
            let mut words = [0u32; 3];
            let mut plane = 0usize;
            read_words(&mut input, count as usize * 3, |word| {
                words[plane] = word;
                plane += 1;
                if plane == 3 {
                    entries.push(Packed::from_words(words, barcode_len));
                    plane = 0;
                }
            })?;

            Ok(Half { offsets, entries })
        };

        Ok(Self::from_parts(
            barcode_len,
            prefix_len,
            [read_half()?, read_half()?],
        ))
    }
}

fn invalid(message: impl Into<String>) -> AppError {
    AppError::CommandError(message.into())
}

fn write_words(out: &mut impl Write, words: impl Iterator<Item = u32>) -> io::Result<()> {
    let mut bytes = Vec::with_capacity(65536);
    for word in words {
        bytes.extend_from_slice(&word.to_le_bytes());
        if bytes.len() == bytes.capacity() {
            out.write_all(&bytes)?;
            bytes.clear();
        }
    }
    out.write_all(&bytes)
}

fn read_words(
    input: &mut impl Read,
    mut count: usize,
    mut visit: impl FnMut(u32),
) -> io::Result<()> {
    let mut bytes = vec![0u8; 65536];
    while count > 0 {
        let items = count.min(bytes.len() / 4);
        let chunk = &mut bytes[..items * 4];
        input.read_exact(chunk)?;
        for word in chunk.chunks_exact(4) {
            visit(u32::from_le_bytes(
                word.try_into().expect("chunk is 4 bytes"),
            ));
        }
        count -= items;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::barcode::correct::reader::Whitelist;
    use std::time::{SystemTime, UNIX_EPOCH};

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
    fn rejects_v1_index() {
        let path = temp_path();
        std::fs::write(&path, b"OTBC10v1\x01\0\0\0").unwrap();
        let result = BarcodeIndex::load(&path);
        std::fs::remove_file(path).unwrap();
        assert!(matches!(result, Err(AppError::CommandError(message))
            if message == "invalid index magic or format version"));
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
