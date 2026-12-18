// ------------------
// 1. std
// ------------------
use std::{
    fs::File,
    io::{BufWriter, Write},
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{Header, MAGIC, ResultBox, codec::Layout};
use crate::index::{directory::SparseWriter, storage};

pub(super) struct IndexWriter<const N: usize> {
    layout: Layout,
    out: BufWriter<File>,
    block: super::blocks::Block,
    dir: SparseWriter,
    previous: Option<[u8; N]>,
    totals: [u64; 5],
}

impl<const N: usize> IndexWriter<N> {
    pub(super) fn new(file: File, header: &Header, layout: Layout) -> ResultBox<Self> {
        let mut out = BufWriter::with_capacity(4 << 20, file);
        let bytes = serde_json::to_vec(header)?;
        out.write_all(MAGIC)?;
        out.write_all(&(bytes.len() as u32).to_le_bytes())?;
        out.write_all(&bytes)?;
        Ok(Self {
            layout,
            out,
            block: Default::default(),
            dir: SparseWriter::default(),
            previous: None,
            totals: [0; 5],
        })
    }
    pub(super) fn push(&mut self, r: [u8; N]) -> ResultBox<()> {
        if self.previous == Some(r) {
            return Ok(());
        }
        let key = self.layout.bin(&r);
        self.dir.record(key)?;
        self.previous = Some(r);
        let class = (r[0] >> 4) as usize;
        self.totals[class] += 1;
        self.block
            .append(&mut self.out, &r[N - self.layout.sizes[class]..])?;
        Ok(())
    }

    pub(super) fn finish(mut self) -> ResultBox<[u64; 5]> {
        self.block.flush(&mut self.out)?;
        self.dir
            .finish(self.layout.tail + 1, &mut self.out, MAGIC)?;
        storage::finish(&mut self.out)?;
        Ok(self.totals)
    }
}
