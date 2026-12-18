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
    preset::Preset,
    tilesmatch::{
        ResultBox, regions::blocks, report::TilesMatchReport, scanner::Scanner, search::TileSearch,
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

impl TilesMatchArgs {
    pub fn init(self) -> Result<InitTilesMatchArgs, AppError> {
        let invalid = |s: &str| AppError::InvalidInput(s.into());
        if let Some(path) = &self.output {
            if path.try_exists()? || path.is_symlink() {
                return Err(invalid("tile match output already exists"));
            }
        }
        let table =
            ChipTable::open(&self.reference).map_err(|e| AppError::InvalidInput(e.to_string()))?;
        let positions = Preset::load(self.preset.as_deref())?
            .sample_layout()?
            .barcode
            .clone();
        let fastq = self.fastq.paths(&positions)?;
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
        let threshold = self.threshold.unwrap_or(1e-5);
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
            limit: self.num_barcode.unwrap_or(10000),
            threshold,
            minimum,
            threads: resolve_cores(self.cores),
            requested: self.tile_list.map(|v| v.into_iter().collect()),
            full: self.full,
            report: TilesMatchReport {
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

    fn search(&self) -> ResultBox<()> {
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
        let counts = if !self.full && tile_index::path(&self.table).try_exists()? {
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
        timed("report", || {
            self.report.write(
                &self.table,
                &self.fastq,
                &self.positions,
                sampled,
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
