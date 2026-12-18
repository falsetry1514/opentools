//! Write the chip BGZF and its zero-based Tabix index in one pass.

// ------------------
// 1. std
// ------------------
use std::collections::VecDeque;
use std::ffi::CString;
use std::fs::File;
use std::io::{self, Write};
use std::path::Path;
use std::ptr::NonNull;
use std::sync::mpsc::{self, Receiver};

// ------------------
// 2. external crates
// ------------------
use rayon::{ThreadPool, ThreadPoolBuilder};
use rust_htslib::htslib as hts;

// ------------------
// 3. inner crate
// ------------------
use crate::chip::spot_id::UniqueXY;

const RAW: usize = hts::BGZF_BLOCK_SIZE as usize;
const COMPRESSED: usize = hts::BGZF_MAX_BLOCK_SIZE as usize;
const TBI: i32 = hts::HTS_FMT_TBI as i32;

struct RecordEnd {
    tid: i32,
    y: u32,
    offset: usize,
}

struct Block {
    raw: Vec<u8>,
    compressed: Vec<u8>,
    ends: Vec<RecordEnd>,
}

impl Block {
    fn new() -> Self {
        Self {
            raw: Vec::with_capacity(RAW),
            compressed: vec![0; COMPRESSED],
            ends: Vec::new(),
        }
    }

    fn compress(mut self) -> io::Result<Self> {
        let mut len = COMPRESSED;
        // SAFETY: disjoint buffers, bounded input and a full BGZF output block.
        let status = unsafe {
            hts::bgzf_compress(
                self.compressed.as_mut_ptr().cast(),
                &mut len,
                self.raw.as_ptr().cast(),
                self.raw.len(),
                -1,
            )
        };
        if status != 0 || len > COMPRESSED {
            return Err(io::Error::other("BGZF compression failed"));
        }
        self.compressed.truncate(len);
        Ok(self)
    }
}

/// Only the writer thread touches the index. Compression workers own their buffers.
struct Tabix(NonNull<hts::hts_idx_t>);

impl Drop for Tabix {
    fn drop(&mut self) {
        // SAFETY: sole owner of the pointer returned by hts_idx_init.
        unsafe { hts::hts_idx_destroy(self.0.as_ptr()) }
    }
}

impl Tabix {
    fn new() -> io::Result<Self> {
        // Standard TBI binning, no header preceding the first record.
        let ptr = unsafe { hts::hts_idx_init(0, TBI, 0, 14, 5) };
        NonNull::new(ptr)
            .map(Self)
            .ok_or_else(|| io::Error::other("cannot allocate Tabix index"))
    }

    fn push(&mut self, record: &RecordEnd, virtual_end: u64) -> io::Result<()> {
        let y = i64::from(record.y);
        // TBX_UCSC with begin and end both in column 3 represents [Y, Y+1).
        // SAFETY: the index is live and accessed exclusively in file order.
        if unsafe { hts::hts_idx_push(self.0.as_ptr(), record.tid, y, y + 1, virtual_end, 1) } < 0 {
            return Err(io::Error::other(format!(
                "cannot index tile ID {} at Y={y}",
                record.tid
            )));
        }
        Ok(())
    }

    fn save(self, path: &CString, names: &[u8], end: u64) -> io::Result<()> {
        // TBI metadata: preset, sequence/begin/end columns, comment, skip, dictionary size.
        let size = u32::try_from(names.len()).map_err(io::Error::other)?;
        let mut meta = Vec::new();
        for n in [hts::TBX_UCSC, 1, 3, 3, u32::from(b'#'), 0, size] {
            meta.extend_from_slice(&n.to_le_bytes());
        }
        meta.extend_from_slice(names);
        let len = u32::try_from(meta.len()).map_err(io::Error::other)?;
        let idx = self.0.as_ptr();
        // SAFETY: HTSlib copies the metadata (is_copy=1). The path and index
        // remain valid until the synchronous save completes.
        unsafe {
            if hts::hts_idx_finish(idx, end) < 0
                || hts::hts_idx_set_meta(idx, len, meta.as_mut_ptr(), 1) < 0
                || hts::hts_idx_save(idx, path.as_ptr(), TBI) < 0
            {
                return Err(io::Error::other("cannot finalize Tabix index"));
            }
        }
        Ok(())
    }
}

pub(crate) struct IndexedBgzfWriter {
    path: CString,
    file: File,
    pool: ThreadPool,
    pending: VecDeque<Receiver<io::Result<Block>>>,
    block: Block,
    row: Vec<u8>,
    written: u64,
    index: Tabix,
    names: Vec<u8>,
    name_start: usize,
    unique: UniqueXY,
    tid: i32,
}

impl IndexedBgzfWriter {
    pub(crate) fn create(path: &Path, threads: u32) -> io::Result<Self> {
        let name = CString::new(path.as_os_str().as_encoded_bytes()).map_err(io::Error::other)?;
        Ok(Self {
            path: name,
            file: File::create(path)?,
            pool: ThreadPoolBuilder::new()
                .num_threads(threads as usize)
                .build()
                .map_err(io::Error::other)?,
            pending: VecDeque::new(),
            block: Block::new(),
            row: Vec::with_capacity(160),
            written: 0,
            index: Tabix::new()?,
            names: Vec::new(),
            name_start: 0,
            unique: UniqueXY::default(),
            tid: -1,
        })
    }

    /// Both callers provide a single contiguous run per tile, in ascending Y order.
    pub(crate) fn start_tile(&mut self, key: &str) -> io::Result<()> {
        if key.is_empty() || key.as_bytes().contains(&0) {
            return Err(io::Error::other("invalid Tabix tile name"));
        }
        self.tid = self
            .tid
            .checked_add(1)
            .ok_or_else(|| io::Error::other("too many tiles"))?;
        self.unique.reset();
        self.name_start = self.names.len();
        self.names.extend_from_slice(key.as_bytes());
        self.names.push(0);
        Ok(())
    }

    pub(crate) fn write_record(&mut self, x: u32, y: u32, barcode: &str) -> io::Result<()> {
        if self.tid < 0 {
            return Err(io::Error::other("missing tile"));
        }
        self.unique.check(x, y).map_err(|e| {
            io::Error::new(
                e.kind(),
                format!(
                    "tile {}: {e}",
                    String::from_utf8_lossy(&self.names[self.name_start..self.names.len() - 1])
                ),
            )
        })?;
        self.row.clear();
        self.row
            .extend_from_slice(&self.names[self.name_start..self.names.len() - 1]);
        write!(self.row, "\t{x}\t{y}\t{barcode}")?;
        self.row.push(b'\n');
        let mut start = 0;
        while start < self.row.len() {
            if self.block.raw.len() == RAW {
                self.enqueue()?;
            }
            let end = self.row.len().min(start + RAW - self.block.raw.len());
            self.block.raw.extend_from_slice(&self.row[start..end]);
            start = end;
        }
        self.block.ends.push(RecordEnd {
            tid: self.tid,
            y,
            offset: self.block.raw.len(),
        });
        Ok(())
    }

    fn enqueue(&mut self) -> io::Result<()> {
        // Bound memory even when compression or disk writes fall behind.
        let next = if self.pending.len() >= 2 * self.pool.current_num_threads() {
            self.commit()?
        } else {
            Block::new()
        };
        let block = std::mem::replace(&mut self.block, next);
        let (tx, rx) = mpsc::channel();
        self.pool.spawn_fifo(move || {
            let _ = tx.send(block.compress());
        });
        self.pending.push_back(rx);
        Ok(())
    }

    fn commit(&mut self) -> io::Result<Block> {
        let mut block = self
            .pending
            .pop_front()
            .expect("queued block")
            .recv()
            .map_err(io::Error::other)??;
        let next = self.written + block.compressed.len() as u64;
        if next >= 1 << 48 {
            return Err(io::Error::other("BGZF virtual offset overflow"));
        }
        self.file.write_all(&block.compressed)?;
        for record in &block.ends {
            // Tabix consumes the offset immediately AFTER each record. At a block
            // boundary this is byte zero of the next block, including the EOF block.
            let end = if record.offset == block.raw.len() {
                next << 16
            } else {
                (self.written << 16) | record.offset as u64
            };
            self.index.push(record, end)?;
        }
        self.written = next;
        block.raw.clear();
        block.ends.clear();
        block.compressed.resize(COMPRESSED, 0);
        Ok(block)
    }

    pub(crate) fn finish(mut self) -> io::Result<()> {
        if !self.block.raw.is_empty() {
            self.enqueue()?;
        }
        while !self.pending.is_empty() {
            self.commit()?;
        }
        let eof = self.block.compress()?;
        self.file.write_all(&eof.compressed)?;
        self.file.flush()?;
        self.index.save(&self.path, &self.names, self.written << 16)
    }
}
