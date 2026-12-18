//! Directory offsets refer to the logical record stream, excluding checksums.
// ------------------
// 1. std
// ------------------
use std::io::{Read, Seek, SeekFrom, Write};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::ResultBox;

const BLOCK: usize = 4096;
const DATA: usize = BLOCK - 4;

#[derive(Default)]
pub(super) struct Block(Vec<u8>);
impl Block {
    pub(super) fn append(&mut self, out: &mut impl Write, mut bytes: &[u8]) -> std::io::Result<()> {
        while !bytes.is_empty() {
            let n = bytes.len().min(DATA - self.0.len());
            self.0.extend_from_slice(&bytes[..n]);
            bytes = &bytes[n..];
            if self.0.len() == DATA {
                self.flush(out)?;
            }
        }
        Ok(())
    }

    pub(super) fn flush(&mut self, out: &mut impl Write) -> std::io::Result<()> {
        if !self.0.is_empty() {
            out.write_all(&self.0)?;
            out.write_all(&crc32fast::hash(&self.0).to_le_bytes())?;
            self.0.clear();
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
pub(super) struct Payload {
    start: u64,
    physical: u64,
    pub(super) len: u64,
}
impl Payload {
    pub(super) fn new(start: u64, physical: u64) -> ResultBox<Self> {
        if matches!(physical % BLOCK as u64, 1..=4) {
            return Err("truncated tiles.index checksum block".into());
        }
        Ok(Self {
            start,
            physical,
            len: physical - 4 * physical.div_ceil(BLOCK as u64),
        })
    }

    /// Read one coalesced range and compact verified blocks in place.
    pub(super) fn read(
        &self,
        file: &mut (impl Read + Seek),
        first: u64,
        end: u64,
        buf: &mut Vec<u8>,
    ) -> ResultBox<(u64, u64)> {
        let block = first / DATA as u64;
        let begin = block * BLOCK as u64;
        let stop = (end.div_ceil(DATA as u64) * BLOCK as u64).min(self.physical);
        file.seek(SeekFrom::Start(self.start + begin))?;
        buf.resize((stop - begin).try_into()?, 0);
        file.read_exact(buf)?;
        let mut used = 0;
        for offset in (0..buf.len()).step_by(BLOCK) {
            let limit = (offset + BLOCK).min(buf.len());
            let data_end = limit - 4;
            if crc32fast::hash(&buf[offset..data_end]).to_le_bytes() != buf[data_end..limit] {
                return Err(format!(
                    "corrupt tiles.index block {}; rebuild with build-tile-index or use --full",
                    block + (offset / BLOCK) as u64
                )
                .into());
            }
            if used != offset {
                buf.copy_within(offset..data_end, used);
            }
            used += data_end - offset;
        }
        buf.truncate(used);
        Ok((block * DATA as u64, stop - begin))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn verify_partial_full_and_crossing_records() {
        for size in [1, DATA, DATA + 1, DATA * 2, DATA * 3 + 7] {
            let input: Vec<_> = (0..size).map(|i| i as u8).collect();
            let mut file = Cursor::new(vec![123; 13]);
            let mut block = Block::default();
            for part in input.chunks(11) {
                block.append(file.get_mut(), part).unwrap();
            }
            block.flush(file.get_mut()).unwrap();
            let payload = Payload::new(13, (file.get_ref().len() - 13) as u64).unwrap();
            assert_eq!(payload.len, size as u64);
            let mut buf = Vec::new();
            for start in [0, size.saturating_sub(15), size - 1] {
                let (base, _) = payload
                    .read(&mut file, start as u64, size as u64, &mut buf)
                    .unwrap();
                assert_eq!(&input[start..], &buf[start - base as usize..]);
            }
            file.get_mut()[13] ^= 1;
            assert!(payload.read(&mut file, 0, 1, &mut buf).is_err());
            if size > DATA {
                assert!(
                    payload
                        .read(&mut file, DATA as u64, size as u64, &mut buf)
                        .is_ok()
                );
            }
        }
    }
}
