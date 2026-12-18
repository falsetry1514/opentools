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
    regions::Score,
    scanner::{Scanner, TileScanner},
    timed,
};
use crate::chip::{geometry::Tile, table::ChipReader};
use crate::utils::progress;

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
    pub(crate) fn score_tiles(&mut self, tiles: Vec<Tile>) -> ResultBox<Vec<Score>> {
        let mut scores = tiles
            .into_iter()
            .map(|tile| Score {
                tile,
                matched: 0,
                total: 0,
            })
            .collect::<Vec<_>>();
        let label = "Scan tiles";
        let count = scores.len();
        let bar = progress::search(label, count, self.quiet);
        let scanner = &self.scanner;
        {
            let jobs = Mutex::new(scores.iter_mut());
            let n = self.workers.len().min(count);
            let result = timed(label, || {
                self.pool.install(|| {
                    self.workers[..n]
                        .par_iter_mut()
                        .try_for_each(|worker| -> Result<(), String> {
                            loop {
                                // Pop one job under the lock. All I/O and scoring is independent.
                                let job = jobs.lock().map_err(|e| e.to_string())?.next();
                                let Some(score) = job else { return Ok(()) };
                                let worker = match worker {
                                    Some(w) => w,
                                    None => worker.insert(
                                        TileScanner::open(&scanner.path)
                                            .map_err(|e| e.to_string())?,
                                    ),
                                };
                                (score.matched, score.total) = worker
                                    .score(&score.tile.id, &scanner.matcher, scanner.width)
                                    .map_err(|e| e.to_string())?;
                                bar.inc(1);
                            }
                        })
                })
            });
            bar.finish();
            result?;
        }
        Ok(scores)
    }
}
