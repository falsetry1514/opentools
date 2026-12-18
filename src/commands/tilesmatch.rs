// ------------------
// 1. std
// ------------------
use std::{collections::HashSet, path::PathBuf};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::{
    argparse::tilesmatch::{ReportMode, TilesMatchArgs},
    barcode::{membership::NMatcher, sample::sample},
    chip::table::{ChipReader, ChipTable, TileCounts},
    index::tile as tile_index,
    io::output::Outputs,
    preset::Preset,
    preset::registry::protect_preset,
    tilesmatch::{
        ResultBox,
        regions::blocks,
        report::{MatchParameters, MatchRun, TilesMatchReport},
        scanner::Scanner,
        search::TileSearch,
    },
    utils::time::timed,
    utils::{cores::resolve_cores, error::AppError, position::Position},
};

pub struct InitTilesMatchArgs {
    table: ChipTable,
    fastq: [Option<PathBuf>; 4],
    positions: Vec<Position>,
    limit: usize,
    threshold: f64,
    minimum: usize,
    threads: usize,
    requested: Option<HashSet<String>>,
    full: bool,
    report: TilesMatchReport,
}

fn default_threshold(limit: usize) -> f64 {
    if limit == 0 {
        0.1
    } else {
        limit as f64 / 1_000_000_000.0
    }
}

impl TilesMatchArgs {
    pub fn init(self) -> Result<InitTilesMatchArgs, AppError> {
        let invalid = |s: &str| AppError::InvalidInput(s.into());
        let table =
            ChipTable::open(&self.reference).map_err(|e| AppError::InvalidInput(e.to_string()))?;
        let positions = Preset::load(self.preset.as_deref())?
            .sample_layout()?
            .barcode
            .clone();
        let fastq = self.fastq.paths(&positions)?;
        let mut files = Outputs::new(self.force);
        if let Some(path) = &self.output {
            files.protect_inputs(table.input_paths());
            files.protect(tile_index::path(&table));
            files.protect_inputs(fastq.iter().flatten());
            protect_preset(&mut files, self.preset.as_deref())?;
            files.check(path)?;
        }
        if let Some(width) = positions
            .iter()
            .try_fold(0usize, |n, p| n.checked_add(p.length()?))
        {
            if table.info.barcode_length != width {
                return Err(invalid(
                    "sample barcode width differs from chip. Default is openst32bc. Specify --preset openst28bc or a custom TOML file",
                ));
            }
        }
        let limit = self.num_barcode.unwrap_or(100_000);
        if limit > 1_000_000_000 && self.threshold.is_none() {
            return Err(invalid(
                "automatic threshold exceeds 1 for -n above 1000000000. Set --threshold explicitly or reduce -n",
            ));
        }
        let threshold = self.threshold.unwrap_or_else(|| default_threshold(limit));
        let minimum = self.min_block_tiles.unwrap_or(4);
        if !(0.0..=1.0).contains(&threshold) || minimum == 0 || self.cores == Some(0) {
            return Err(invalid(
                "threshold must be in [0,1] and minimum tile count and cores must be positive",
            ));
        }
        Ok(InitTilesMatchArgs {
            table,
            fastq,
            positions,
            limit,
            threshold,
            minimum,
            threads: resolve_cores(self.cores),
            requested: self.tile_list.map(|v| v.into_iter().collect()),
            full: self.full,
            report: TilesMatchReport {
                files,
                output: self.output,
                json: self.json,
                quiet: self.quiet,
                report: self.report.unwrap_or(ReportMode::Minimal),
            },
        })
    }
}

impl InitTilesMatchArgs {
    pub fn run(self) -> Result<(), AppError> {
        self.search()
            .map_err(|e| AppError::CommandError(e.to_string()))
    }

    fn search(self) -> ResultBox<()> {
        let (keys, width) = timed("sample", || {
            sample(&self.fastq, &self.positions, self.limit)
        })?;
        if keys.is_empty() {
            return Err("no usable sample barcodes (empty input or all N)".into());
        }
        if self.table.info.barcode_length != width {
            return Err("sample barcode width differs from chip".into());
        }
        let sampled = keys.len();
        let matcher = timed("matcher", || NMatcher::from_barcodes(&keys))?;
        let indexed = !self.full && tile_index::path(&self.table).try_exists()?;
        let counts = if indexed {
            tile_index::lookup(
                &self.table,
                &keys,
                &matcher,
                self.threads,
                self.report.quiet || self.report.json,
                self.requested.as_ref(),
            )?
        } else {
            drop(keys);
            let scanner = Scanner {
                path: self.table.path.clone(),
                matcher,
                width,
            };
            self.scan(scanner)?
        };
        let regions = timed("blocks", || blocks(&counts, self.threshold, self.minimum));
        let parameters = MatchParameters {
            num_barcode: self.limit,
            threshold: self.threshold,
            min_block_tiles: self.minimum,
            search_mode: if indexed { "index" } else { "scan" },
            full: self.full,
            tile_list: self.requested.map(|set| {
                let mut ids: Vec<_> = set.into_iter().collect();
                ids.sort_unstable();
                ids
            }),
        };
        timed("report", || {
            self.report.write(
                &self.table,
                &self.fastq,
                &self.positions,
                MatchRun {
                    sampled,
                    parameters,
                },
                &counts,
                &regions,
            )
        })
    }
    fn scan(&self, scanner: Scanner) -> ResultBox<Vec<TileCounts>> {
        let (reader, tiles) = timed("select_tiles", || -> ResultBox<_> {
            let mut reader = ChipReader::open(&self.table.path)?;
            let tiles = self
                .table
                .select_tiles(&mut reader, self.requested.as_ref())?;
            Ok((reader, tiles))
        })?;

        let mut search = timed("workers", || {
            TileSearch::new(
                reader,
                scanner,
                crate::utils::resources::scan_workers(self.threads.min(tiles.len())),
                self.report.quiet || self.report.json,
            )
        })?;
        let counts = search.count_tiles(tiles)?;
        for count in &counts {
            self.table
                .info
                .check_tile_reads(count.tile.tile_id, count.total)?;
        }
        Ok(counts)
    }
}

#[cfg(test)]
mod tests {
    use super::default_threshold;

    #[test]
    fn automatic_cutoff_depends_on_sampling_mode() {
        assert_eq!(default_threshold(0), 0.1);
        assert_eq!(default_threshold(10_000), 0.00001);
        assert_eq!(default_threshold(50_000), 0.00005);
        assert_eq!(default_threshold(100_000), 0.0001);
        assert_eq!(default_threshold(1_000_000), 0.001);
    }
}
