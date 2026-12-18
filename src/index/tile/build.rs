// ------------------
// 1. std
// ------------------
use std::{
    fs::{self, File},
    io::Write,
    path::Path,
    sync::Mutex,
    time::Instant,
};

// ------------------
// 2. external crates
// ------------------
use rayon::prelude::*;

// ------------------
// 3. inner crate
// ------------------
use super::{Header, ResultBox, codec::Layout, path, sort, writer::IndexWriter};
use crate::chip::table::{ChipReader, ChipTable, barcode};
use crate::{
    io::partition::Partition,
    utils::{progress, resources},
};

fn flush<const N: usize>(target: &Mutex<Partition>, buf: &mut Vec<[u8; N]>) -> ResultBox<()> {
    if !buf.is_empty() {
        target
            .lock()
            .map_err(|_| "partition write poisoned")?
            .write_all(buf.as_flattened())?;
        buf.clear();
    }
    Ok(())
}

fn partition<const N: usize>(
    layout: Layout,
    table: &ChipTable,
    header: &Header,
    dir: &Path,
    workers: usize,
) -> ResultBox<()> {
    let keep = resources::file_budget().saturating_sub(2 * workers);
    let files = (0..layout.parts())
        .map(|i| Partition::create(dir.join(i.to_string()), i < keep).map(Mutex::new))
        .collect::<std::io::Result<Vec<_>>>()?;
    let bar = progress::search("Partition tiles", header.tiles.len(), false);
    let chunk = header.tiles.len().div_ceil(workers);
    header
        .tiles
        .par_chunks(chunk)
        .enumerate()
        .try_for_each(|(group, tiles)| {
            let scan = || -> ResultBox<()> {
                let mut reader = ChipReader::open(&table.path)?;
                let mut buffers: Vec<Vec<[u8; N]>> = (0..layout.parts())
                    .map(|_| Vec::with_capacity(4096))
                    .collect();
                for (index, (name, expected)) in tiles.iter().enumerate() {
                    let id = group * chunk + index;
                    reader.fetch(name)?;
                    let mut count = 0u64;
                    while let Some(row) = reader.next_row()? {
                        let bc = barcode(row, name, header.width)?;
                        let record = layout.encode::<N>(bc.as_bytes(), id);
                        let slot = layout.part(&record);
                        let buf = &mut buffers[slot];
                        buf.push(record);
                        if buf.len() == 4096 {
                            flush(&files[slot], buf)?
                        }
                        count += 1;
                    }
                    if count != *expected {
                        return Err(
                            format!("tile {name} has {count} rows, expected {expected}").into()
                        );
                    }
                    bar.inc(1);
                }
                for (file, buf) in files.iter().zip(buffers.iter_mut()) {
                    flush(file, buf)?
                }
                Ok(())
            };
            scan().map_err(|e| e.to_string())
        })?;
    bar.finish();
    Ok(())
}

pub(crate) fn build(
    table: &ChipTable,
    temp: Option<&Path>,
    memory: usize,
    threads: usize,
) -> ResultBox<()> {
    let start = Instant::now();
    let mut reader = ChipReader::open(&table.path)?;
    let tiles = table.select_tiles(&mut reader, None)?;
    drop(reader);
    let header = Header::new(table, &tiles);
    let workers =
        resources::scan_workers(threads.min(tiles.len())).min((memory / (16 << 20)).max(1));
    let layout = Layout::new(header.width, header.params, table.info.n_spots);
    eprintln!(
        "Tile index: {} spots, {} tiles, {} bp, prefix {}, N seed {}, tile bits {}, scratch bytes per spot {}",
        table.info.n_spots,
        tiles.len(),
        header.width,
        layout.params.prefix,
        layout.params.window,
        layout.params.tile_bits,
        layout.record_size()
    );
    let settings = Build {
        table,
        temp,
        memory,
        workers,
        header,
        layout,
        start,
    };
    match layout.record_size() {
        12 => settings.run::<12>(),
        16 => settings.run::<16>(),
        _ => settings.run::<28>(),
    }
}
struct Build<'a> {
    table: &'a ChipTable,
    temp: Option<&'a Path>,
    memory: usize,
    workers: usize,
    header: Header,
    layout: Layout,
    start: Instant,
}
impl Build<'_> {
    fn run<const N: usize>(self) -> ResultBox<()> {
        let Self {
            table,
            temp,
            memory,
            workers,
            header,
            layout,
            start,
        } = self;

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()?;
        let target = path(table);
        let dest = resources::parent(&target);
        // Each tile with records needs at least one entry. The exact number of
        // unique pairs (and hence the output size) is only known after sorting.
        let per_tile = *layout.sizes.iter().min().unwrap() as u64;
        let minimum = serde_json::to_vec(&header)?.len() as u64
            + 32
            + per_tile * header.tiles.iter().filter(|(_, n)| *n > 0).count() as u64;
        resources::require_space(dest, minimum)?;
        let bytes = table
            .info
            .n_spots
            .checked_mul(N as u64)
            .ok_or("scratch size overflow")?;
        let scratch = resources::scratch(dest, temp, bytes, ".opentools-tiles-")?;
        eprintln!(
            "Scratch: {bytes} bytes in {}, sort budget {memory} bytes, {workers} workers",
            scratch.path().display()
        );
        let dir = scratch.path();
        let stage = crate::io::staging::Staging::new(&target, ".tiles.index.")?;
        let pending = stage.path().join("tiles.index");
        let file = File::create_new(&pending)?;
        let mut out = IndexWriter::<N>::new(file, &header, layout)?;
        pool.install(|| {
            partition::<N>(layout, table, &header, dir, workers).map_err(|e| e.to_string())
        })?;
        let split = start.elapsed();
        eprintln!(
            "Partitioned {} spots in {:.3}s",
            table.info.n_spots,
            split.as_secs_f64()
        );
        let bar = progress::search("Sort / tiles.index", layout.parts(), false);
        pool.install(|| {
            let mut emit = || -> ResultBox<()> {
                let limit = memory / N;
                let mut buffer = Vec::new();
                for i in 0..layout.parts() {
                    let p = dir.join(i.to_string());
                    sort::emit(&p, &mut buffer, limit, &mut out)?;
                    fs::remove_file(p)?;
                    bar.inc(1);
                }
                Ok(())
            };
            emit().map_err(|e| e.to_string())
        })?;
        bar.finish();
        let counts = out.finish()?;
        fs::hard_link(&pending, &target)?;
        eprintln!(
            "Wrote {} pairs (concrete, N windows, fallback: {:?}) in {:.3}s to {}",
            counts.iter().sum::<u64>(),
            counts,
            start.elapsed().as_secs_f64(),
            target.display()
        );
        Ok(())
    }
}
