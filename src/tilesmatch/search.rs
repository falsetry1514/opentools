// ------------------
// 1. std
// ------------------
use std::sync::Mutex;

// ------------------
// 2. external crates
// ------------------
use rayon::prelude::*;

// ------------------
// 3. inner crate
// ------------------
use super::{
    ResultBox,
    scanner::{Scanner, TileScanner},
};
use crate::chip::{
    geometry::Tile,
    table::{ChipReader, TileCounts},
};
use crate::utils::{progress, time::timed};

pub(crate) struct TileSearch {
    pool: rayon::ThreadPool,
    workers: Vec<Option<TileScanner>>,
    scanner: Scanner,
    quiet: bool,
}
impl TileSearch {
    pub(crate) fn new(
        reader: ChipReader,
        scanner: Scanner,
        threads: usize,
        quiet: bool,
    ) -> ResultBox<Self> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?;
        let mut workers: Vec<_> = (0..threads).map(|_| None).collect();
        workers[0] = Some(TileScanner::new(reader));
        Ok(Self {
            pool,
            workers,
            scanner,
            quiet,
        })
    }
    pub(crate) fn count_tiles(&mut self, tiles: Vec<Tile>) -> ResultBox<Vec<TileCounts>> {
        let mut counts = tiles
            .into_iter()
            .map(|tile| TileCounts {
                tile,
                matched: 0,
                total: 0,
            })
            .collect::<Vec<_>>();
        let label = "Scan tiles";
        let count = counts.len();
        let bar = progress::search(label, count, self.quiet);
        let scanner = &self.scanner;
        {
            let jobs = Mutex::new(counts.iter_mut());
            let n = self.workers.len().min(count);
            let result = timed(label, || {
                self.pool.install(|| {
                    self.workers[..n]
                        .par_iter_mut()
                        .try_for_each(|worker| -> Result<(), String> {
                            loop {
                                // Pop one job under the lock. All I/O and counting is independent.
                                let job = jobs.lock().map_err(|e| e.to_string())?.next();
                                let Some(job) = job else { return Ok(()) };
                                let worker = match worker {
                                    Some(w) => w,
                                    None => worker.insert(
                                        TileScanner::open(&scanner.path)
                                            .map_err(|e| e.to_string())?,
                                    ),
                                };
                                (job.matched, job.total) = worker
                                    .count(&job.tile.id, &scanner.matcher, scanner.width)
                                    .map_err(|e| e.to_string())?;
                                bar.inc(1);
                            }
                        })
                })
            });
            bar.finish_and_clear();
            result?;
        }
        Ok(counts)
    }
}
