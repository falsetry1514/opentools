// ------------------
// 1. std
// ------------------
use std::{collections::HashSet, fs::File, io::Read};

// ------------------
// 2. external crates
// ------------------
use rayon::prelude::*;

// ------------------
// 3. inner crate
// ------------------
use super::{
    Header, MAGIC, ResultBox,
    codec::Layout,
    directory::{Directory, Span},
    path, validate,
};
use crate::barcode::codec::digit;
use crate::utils::progress;
use crate::{
    barcode::membership::NMatcher,
    chip::table::{ChipTable, TileCounts},
    utils::time::{timed, timing_enabled},
};

/// One bit per bin, independent of sample size. Enumerate only the bases
/// inside the seed. Incompatible suffixes are rejected by the full matcher.
pub(super) struct Selection {
    bits: Vec<u64>,
}

impl Selection {
    pub(super) fn contains(&self, key: u32) -> bool {
        self.bits[key as usize / 64] & (1 << (key % 64)) != 0
    }

    fn mark(&mut self, key: u32) {
        self.bits[key as usize / 64] |= 1 << (key % 64);
    }

    fn add(&mut self, base: u32, key: u32, seed: &[u8], padding: usize) {
        let Some((&b, rest)) = seed.split_first() else {
            self.mark(base + (key << padding));
            return;
        };
        let d = digit(b);
        if d == 4 {
            for i in 0..4 {
                self.add(base, (key << 2) | i, rest, padding);
            }
        } else {
            self.add(base, (key << 2) | u32::from(d), rest, padding);
        }
    }

    fn new(samples: &HashSet<String>, layout: Layout) -> Self {
        let width = layout.width;
        let mut result = Self {
            bits: vec![0; layout.tail as usize / 64 + 1],
        };
        result.mark(layout.tail);
        for class in 0..4 {
            let base = layout.base(class);
            let range = layout.seed(class);
            let start = range.start;
            let size = range.len();
            if class != 0 && width < start + size {
                continue;
            }
            let end = (start + size).min(width);
            let bins = if base == 0 {
                layout.main
            } else {
                layout.windows
            };
            let mut budget = bins;
            for s in samples {
                let seed = &s.as_bytes()[start..end];
                let n = seed.iter().filter(|&&b| digit(b) == 4).count();
                let cost = 1u32 << (2 * n);
                // A badly damaged read can touch an entire class. Fall back to
                // scanning the class, never drop the read or truncate its variants.
                if cost > 65536 || cost >= budget {
                    if bins < 64 {
                        for i in 0..bins {
                            result.mark(base + i)
                        }
                    } else {
                        result.bits[base as usize / 64..(base + bins) as usize / 64].fill(u64::MAX);
                    }
                    break;
                }
                budget -= cost;
                result.add(base, 0, seed, 2 * (start + size - end));
            }
        }
        result
    }
}

fn read_header(file: &mut File, table: &ChipTable) -> ResultBox<(Vec<TileCounts>, Layout)> {
    validate(table)?;
    let prefix = crate::index::storage::read_prefix::<12>(file)?;
    if &prefix[..8] != MAGIC {
        return Err(
            "unsupported tiles.index version; rebuild with build-tile-index or use --full".into(),
        );
    }
    let size = u32::from_le_bytes(prefix[8..].try_into()?) as usize;
    if size > 128 << 20 {
        return Err("invalid tiles.index header length".into());
    }
    let mut data = vec![0; size];
    file.read_exact(&mut data)?;
    let header: Header = serde_json::from_slice(&data)?;
    let names = header
        .tiles
        .iter()
        .map(|(name, _)| name.clone())
        .collect::<Vec<_>>();
    if names.iter().collect::<HashSet<_>>().len() != names.len() {
        return Err("duplicate tile name in tiles.index".into());
    }
    let tiles = table.tiles_from_names(names, None)?;
    let expected = Header::new(table, &tiles);
    if expected != header {
        return Err("tiles.index does not match chip.json".into());
    }
    let layout = Layout::new(header.width, header.params, table.info.n_spots);
    let counts = tiles
        .into_iter()
        .zip(header.tiles)
        .map(|(tile, (_, reads))| {
            Ok(TileCounts {
                tile,
                matched: 0,
                total: reads.try_into()?,
            })
        })
        .collect::<ResultBox<Vec<_>>>()?;
    Ok((counts, layout))
}

/// Accumulate once per worker, so single-range reads don't allocate
/// or reduce one counter array per I/O operation.
struct Batch<'a> {
    payload: super::blocks::Payload,
    file: File,
    layout: Layout,
    matcher: &'a NMatcher,
    pool: rayon::ThreadPool,
    counts: Vec<Vec<usize>>,
    spans: Vec<Span>,
    buffer: Vec<u8>,
    reads: usize,
    bytes: u64,
}

impl Batch<'_> {
    fn push(&mut self, s: Span) -> ResultBox<()> {
        if let (Some(first), Some(last)) = (self.spans.first(), self.spans.last()) {
            if s.offset - last.end() > 16384
                || s.end() - first.offset > 4 << 20
                || self.spans.len() >= 8192
            {
                self.flush()?;
            }
        }
        self.spans.push(s);
        Ok(())
    }
    fn flush(&mut self) -> ResultBox<()> {
        let (Some(first), Some(last)) = (self.spans.first(), self.spans.last()) else {
            return Ok(());
        };
        let (base, bytes) =
            self.payload
                .read(&mut self.file, first.offset, last.end(), &mut self.buffer)?;
        self.bytes += bytes;
        let size = self.buffer.len();
        self.reads += 1;
        let buffer = &self.buffer;
        let layout = self.layout;
        let matcher = self.matcher;
        let score = |(spans, counts): (&[Span], &mut Vec<usize>)| -> Result<(), String> {
            for span in spans {
                span.count(buffer, base, matcher, layout, counts)?
            }
            Ok(())
        };
        if size >= 65536 && self.spans.len() > 1 {
            let chunk = self.spans.len().div_ceil(self.counts.len());
            self.pool.install(|| {
                self.spans
                    .par_chunks(chunk)
                    .zip(self.counts.par_iter_mut())
                    .try_for_each(score)
            })?;
        } else {
            score((&self.spans, &mut self.counts[0]))?
        }
        self.spans.clear();
        Ok(())
    }
}

pub(crate) fn lookup(
    table: &ChipTable,
    keys: &HashSet<String>,
    matcher: &NMatcher,
    threads: usize,
    quiet: bool,
    requested: Option<&HashSet<String>>,
) -> ResultBox<Vec<TileCounts>> {
    let mut file = File::open(path(table))?;
    let (mut counts, layout) = timed("index_header", || read_header(&mut file, table))?;
    let wanted = ChipTable::selection_mask(&counts, requested)?;
    let selected = timed("index_bins", || Selection::new(keys, layout));
    let directory = timed("index_directory", || {
        Directory::read(&mut file, layout, MAGIC)
    })?;
    let threads = threads.min(counts.len());
    let mut batch = Batch {
        payload: directory.payload,
        file,
        layout,
        matcher,
        pool: rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?,
        counts: vec![vec![0; counts.len()]; threads],
        spans: Vec::new(),
        buffer: Vec::new(),
        bytes: 0,
        reads: 0,
    };
    let bar = progress::search("Search tile index", layout.tail as usize + 1, quiet);
    let mut bins = 0usize;
    timed("index_lookup", || -> ResultBox<()> {
        directory.visit(&selected, |s| {
            bins += 1;
            if bins % 1024 == 0 {
                bar.set_position(u64::from(s.key))
            }
            batch.push(s)
        })?;
        batch.flush()
    })?;
    bar.finish_and_clear();
    if timing_enabled() {
        eprintln!(
            "index lookup: {bins} spans, {} reads, {} payload bytes",
            batch.reads, batch.bytes
        );
    }
    for partial in batch.counts {
        for (s, n) in counts.iter_mut().zip(partial) {
            s.matched += n
        }
    }
    if counts.iter().any(|s| s.matched > s.total) {
        return Err("invalid tile hit count".into());
    }
    Ok(counts
        .into_iter()
        .zip(wanted)
        .filter_map(|(s, keep)| keep.then_some(s))
        .collect())
}
