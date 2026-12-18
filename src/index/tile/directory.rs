// ------------------
// 1. std
// ------------------
use std::{
    fs::File,
    io::{Read, Seek, SeekFrom},
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{ResultBox, codec::Layout, query::Selection};
use crate::barcode::membership::NMatcher;

pub(super) struct Directory {
    layout: Layout,
    data: Vec<u8>,
    pub(super) payload: super::blocks::Payload,
}

impl Directory {
    pub(super) fn read(file: &mut File, layout: Layout, magic: &[u8; 8]) -> ResultBox<Self> {
        let start = file.stream_position()?;
        let footer = file.seek(SeekFrom::End(-20))?;
        let mut tail = [0; 20];
        file.read_exact(&mut tail)?;
        if &tail[12..] != magic {
            return Err("incomplete tiles.index".into());
        }
        let n = u64::from_le_bytes(tail[4..12].try_into()?);
        let end = footer
            .checked_sub(n)
            .ok_or("invalid tile directory offset")?;
        if end < start || n > 9 * (u64::from(layout.tail) + 1) {
            return Err("invalid tile directory length".into());
        }
        let mut data = vec![0; n.try_into()?];
        file.seek(SeekFrom::Start(end))?;
        file.read_exact(&mut data)?;
        if crc32fast::hash(&data) != u32::from_le_bytes(tail[..4].try_into()?) {
            return Err("corrupt tiles.index directory".into());
        }
        Ok(Self {
            layout,
            data,
            payload: super::blocks::Payload::new(start, end - start)?,
        })
    }

    pub(super) fn visit(
        &self,
        selection: &Selection,
        mut handle: impl FnMut(Span) -> ResultBox<()>,
    ) -> ResultBox<()> {
        let mut key = 0u32;
        let mut p = 0u64;
        let mut input = self.data.as_slice();
        while let Some(count) =
            crate::index::directory::next_bin(&mut input, &mut key, self.layout.tail + 1)?
        {
            let class = self.layout.class(key);
            let size = self.layout.sizes[class] as u64;
            if count > (self.payload.len - p) / size {
                return Err("truncated tile bin".into());
            }
            if selection.contains(key) {
                let mut left = count;
                while left > 0 {
                    let n = left.min(16384);
                    handle(Span {
                        key,
                        offset: p,
                        len: (size * n) as usize,
                        class,
                    })?;
                    p += size * n;
                    left -= n
                }
            } else {
                p += count * size
            }
            key += 1;
        }
        if key != self.layout.tail + 1 || p != self.payload.len {
            return Err("inconsistent tiles.index extent".into());
        }
        Ok(())
    }
}

pub(super) struct Span {
    pub(super) key: u32,
    pub(super) offset: u64,
    len: usize,
    class: usize,
}

impl Span {
    pub(super) fn end(&self) -> u64 {
        self.offset + self.len as u64
    }

    pub(super) fn count(
        &self,
        buf: &[u8],
        base: u64,
        matcher: &NMatcher,
        layout: Layout,
        counts: &mut [usize],
    ) -> Result<(), String> {
        let start = (self.offset - base) as usize;
        let mut decoder = layout.decoder(self.key);
        for row in buf[start..start + self.len].chunks_exact(layout.sizes[self.class]) {
            let (tile, bc) = decoder.decode(row)?;
            let count = counts.get_mut(tile).ok_or("invalid tile ordinal")?;
            if matcher.contains(bc) {
                *count += 1
            }
        }
        Ok(())
    }
}
