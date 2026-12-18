// ------------------
// 1. std
// ------------------
use std::{
    collections::HashSet,
    path::{Path, PathBuf},
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::{
    barcode::membership::NMatcher,
    chip::table::{ChipReader, barcode},
};

use crate::utils::error::ResultBox;

/// Read-only search inputs shared by all workers.
pub struct Scanner {
    pub path: PathBuf,
    pub matcher: NMatcher,
    pub width: usize,
}
pub(super) struct TileScanner {
    reader: ChipReader,
    hits: HashSet<Box<[u8]>>,
}
impl TileScanner {
    pub(super) fn new(reader: ChipReader) -> Self {
        Self {
            reader,
            hits: HashSet::new(),
        }
    }
    pub(super) fn open(path: &Path) -> ResultBox<Self> {
        Ok(Self::new(ChipReader::open(path)?))
    }
    pub(super) fn score(
        &mut self,
        tile: &str,
        matcher: &NMatcher,
        width: usize,
    ) -> ResultBox<(usize, usize)> {
        self.reader.fetch(tile)?;
        self.hits.clear();
        let mut total = 0;
        while let Some(row) = self.reader.next_row()? {
            let bc = barcode(row, tile, width)?;
            total += 1;
            if matcher.contains(bc) && !self.hits.contains(bc.as_bytes()) {
                self.hits.insert(bc.as_bytes().into());
            }
        }
        Ok((self.hits.len(), total))
    }
}
