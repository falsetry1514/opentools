// ------------------
// 1. std
// ------------------
use std::collections::{HashMap, HashSet};
use std::io::IsTerminal;
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use indicatif::{ProgressBar, ProgressStyle};
use rayon::{ThreadPoolBuilder, prelude::*};
use rust_htslib::tbx::{Read, Reader as TbxReader};

// ------------------
// 3. inner crate
// ------------------
use crate::argparse::tilesmatch::{ReportMode, TilesMatchArgs};
use crate::barcode::{
    config::{BarcodeMode, OpenstContext},
    iter::BarcodesIter,
    membership::NMatcher,
};
use crate::utils::{
    error::AppError, fastq_iter::open, position::Position, tile_ids::is_valid_tile_id,
};

/// Handles tile matching analysis
///
/// # Arguments
/// - `args`: TilesMatchArgs struct containing matching threshold and input files
///
/// # Errors
/// Returns AppError for possible I/O errors or data processing errors
pub fn run(args: TilesMatchArgs) -> Result<(), AppError> {
    crate::utils::paths::validate_file_argument(&args.barcode_file)?;
    let args = init(args)?;
    let reports = args.search_tile()?;
    let blocks = args.detect_blocks(&reports);

    if args.quiet {
        match blocks.first() {
            Some(block) => println!("{}", block.tile_ids()),
            None => {
                eprintln!(
                    "warning: no connected block found (try lowering --threshold or --min-block-tiles)"
                );
            }
        }
        return Ok(());
    }

    let color = std::io::stdout().is_terminal();
    let report_by_tile: HashMap<u64, &TileMatchReport> =
        reports.iter().map(|r| (r.tile_id(), r)).collect();

    if blocks.is_empty() {
        eprintln!(
            "warning: no connected block found (try lowering --threshold or --min-block-tiles)"
        );
        return Ok(());
    }

    for (i, block) in blocks.iter().enumerate() {
        let label = paint(&Block::label(i), candidate_color(i), color);
        println!(
            "{label}: tiles={}, matched={}, avg_matched={:.1}, avg_ratio={:.6}, lane={}, surface={}",
            block.tiles.len(),
            block.matched,
            block.avg_matched,
            block.avg_ratio,
            block.lane,
            block.surface
        );
        println!("  tiles: {}", block.tile_ids());

        if args.report == ReportMode::Full {
            println!();
            println!("  Tile id\tTotal number\tMatched number\tMatch ratio\tPass");
            for tile in &block.tiles {
                if let Some(report) = report_by_tile.get(tile) {
                    let row = format!("  {report}");
                    println!("{}", paint_row(&row, Some(i + 1), color));
                }
            }
            println!();
        }
    }

    Ok(())
}

fn candidate_color(index: usize) -> &'static str {
    match index {
        0 => "32", // green
        1 => "33", // yellow
        _ => "36", // cyan
    }
}

fn paint(text: &str, color: &str, enabled: bool) -> String {
    if enabled {
        format!("\x1b[{color}m{text}\x1b[0m")
    } else {
        text.to_string()
    }
}

fn paint_row(row: &str, candidate: Option<usize>, enabled: bool) -> String {
    match candidate {
        Some(i) => paint(row, candidate_color(i - 1), enabled),
        None => row.to_string(),
    }
}

fn init(args: TilesMatchArgs) -> Result<InitTilesMatchArgs, AppError> {
    let pos = match (args.mode, args.barcode_pos) {
        (BarcodeMode::Custom, Some(pos)) => pos,
        (BarcodeMode::Custom, None) => {
            return Err(AppError::InvalidInput(
                "custom barcode mode requires --barcode-pos".to_string(),
            ));
        }
        // tilesmatch compares raw R1 barcodes with the processed chip barcode
        (BarcodeMode::Openst28bc, None) => BarcodeMode::openst(OpenstContext::Tile28),
        (BarcodeMode::Openst32bc, None) => BarcodeMode::openst(OpenstContext::Tile32),
        _ => {
            return Err(AppError::InvalidInput(format!(
                "barcode mode {:?} is not supported by tilesmatch; use openst28bc, openst32bc or custom",
                args.mode
            )));
        }
    };

    let chip_reader = TbxReader::from_path(&args.barcode_file)?;
    let available: Vec<u64> = chip_reader
        .seqnames()
        .iter()
        .filter_map(|name| name.parse::<u64>().ok())
        .filter(|id| is_valid_tile_id(&id.to_string()).is_ok())
        .collect();

    let explicit_tile_list = args.tile_list.is_some();
    let tile_list = match args.tile_list {
        Some(requested) => {
            let mut filtered = Vec::with_capacity(requested.len());
            for tile in requested {
                if available.contains(&tile) {
                    filtered.push(tile);
                } else {
                    eprintln!(
                        "warning: tile {tile} is not present in the barcode file; skipping it"
                    );
                }
            }
            if filtered.is_empty() {
                return Err(AppError::InvalidInput(
                    "none of the requested tiles are present in the barcode file".to_string(),
                ));
            }
            filtered
        }
        None => available,
    };

    if tile_list.is_empty() {
        return Err(AppError::InvalidInput(
            "barcode file contains no tile contigs".to_string(),
        ));
    }

    let n_core = crate::utils::cores::resolve_cores(args.cores);

    Ok(InitTilesMatchArgs {
        read: args.read,
        barcode_file: args.barcode_file,
        explicit_tile_list,
        full: args.full,
        tile_list,
        num_barcode: args.num_barcode,
        threshold: args.threshold,
        min_block_tiles: args.min_block_tiles,
        report: args.report,
        cores: n_core,
        quiet: args.quiet,
        pos,
    })
}

struct InitTilesMatchArgs {
    read: PathBuf,
    barcode_file: PathBuf,
    explicit_tile_list: bool,
    full: bool,
    tile_list: Vec<u64>,
    num_barcode: usize,
    threshold: f32,
    min_block_tiles: usize,
    report: ReportMode,
    cores: usize,
    quiet: bool,
    pos: Position,
}

impl InitTilesMatchArgs {
    #[inline]
    fn cores(&self) -> usize {
        self.cores
    }

    fn create_barcode_iter(&self) -> Result<BarcodesIter<'_, impl std::io::Read>, AppError> {
        let inner = open(&self.read)?;
        Ok(BarcodesIter::new(inner, &self.pos))
    }

    fn search_tile(&self) -> Result<Vec<TileMatchReport>, AppError> {
        let barcode_list = self
            .create_barcode_iter()?
            .extract_sample_barcodes(self.num_barcode)?;
        if barcode_list.is_empty() {
            return Err(AppError::InvalidInput(format!(
                "no sample barcodes extracted from {} (check --mode / --barcode-pos)",
                self.read.display()
            )));
        }
        let matcher = NMatcher::from_barcodes(&barcode_list)?;

        if self.explicit_tile_list || self.full {
            return self.search_tiles(&self.tile_list, &matcher, "Searching tiles");
        }

        // Coarse pre-scan: two swaths and a sparse tile grid.  This only locates
        // the lane/surface that carries the signal; the fine scan then covers
        // every tile of that lane/surface.
        let coarse = self.coarse_tile_ids();
        let coarse_reports = self.search_tiles(&coarse, &matcher, "Coarse scan")?;
        let (lane, surface) = self.choose_coarse_group(&coarse_reports)?;
        let fine = self.fine_tile_ids(&coarse_reports, lane, surface);

        if !self.quiet {
            eprintln!(
                "coarse scan: {} tiles; selected lane {} surface {}; fine scan: {} tiles",
                coarse.len(),
                lane,
                surface,
                fine.len()
            );
        }

        self.search_tiles(&fine, &matcher, "Fine scan")
    }

    fn search_tiles(
        &self,
        tile_ids: &[u64],
        matcher: &NMatcher,
        label: &str,
    ) -> Result<Vec<TileMatchReport>, AppError> {
        let pool = ThreadPoolBuilder::new()
            .num_threads(self.cores())
            .build()
            .map_err(|e| AppError::InvalidInput(format!("failed to build thread pool: {e}")))?;

        let pb = ProgressBar::new(tile_ids.len() as u64);
        pb.set_style(
            ProgressStyle::default_bar()
                .template(
                    "{prefix:.bold.dim} {spinner:.green} [{elapsed_precise}] [{wide_bar:.cyan/blue}] {pos}/{len} ({eta})"
                )
                .unwrap()
                .progress_chars("#>-")
        );
        pb.set_prefix(label.to_string());

        let res = pool.install(|| {
            tile_ids
                .par_iter()
                .map(|&tile_id| {
                    let mut chip_reader = TbxReader::from_path(&self.barcode_file)?;
                    let tid = chip_reader.tid(&tile_id.to_string())?;
                    chip_reader.fetch(tid, 0, i64::MAX as u64)?;

                    let mut matched: HashSet<String> = HashSet::new();
                    let mut total_num: usize = 0;
                    for record in chip_reader.records() {
                        let record = record?;
                        let record = std::str::from_utf8(&record).map_err(|_| {
                            AppError::InvalidInput(format!(
                                "invalid UTF-8 in barcode file for tile {tile_id}"
                            ))
                        })?;
                        let barcode = record.splitn(4, '\t').nth(3).ok_or_else(|| {
                            AppError::InvalidInput(format!(
                                "invalid barcode file row for tile {tile_id}: {record}"
                            ))
                        })?;
                        total_num += 1;
                        if matcher.contains(barcode) {
                            matched.insert(barcode.to_string());
                        }
                    }
                    let passed_num = matched.len();
                    // Match ratio is matched / barcodes on this tile, not
                    // matched / sampled barcodes.  The 1e-5 default came from
                    // the empirical t = 1 / sampled-barcode-count curve using
                    // this per-tile denominator.
                    let percent = if total_num == 0 {
                        0.0
                    } else {
                        (passed_num as f32) / (total_num as f32)
                    };
                    let pass_threshold = percent >= self.threshold;

                    pb.inc(1);
                    Ok(TileMatchReport::new(
                        tile_id,
                        passed_num,
                        total_num,
                        percent,
                        pass_threshold,
                    ))
                })
                .collect::<Result<Vec<TileMatchReport>, AppError>>()
        });

        pb.finish_and_clear();
        res
    }

    /// Sparse pre-scan grid: swaths 2 and 5, tiles 3,7,11,...,75,78.  The
    /// known valid blocks span 3-6 swaths and their tile ranges (3-6, 15-20,
    /// 23-26, 33-36, 64-68) all contain at least one grid point.
    fn coarse_tile_ids(&self) -> Vec<u64> {
        let available: HashSet<u64> = self.tile_list.iter().copied().collect();
        let mut tile_points: Vec<u8> = (3..=78).step_by(4).collect();
        if !tile_points.contains(&78) {
            tile_points.push(78);
        }

        let mut out = Vec::new();
        for lane in 1..=4u8 {
            for surface in 1..=2u8 {
                for swath in [2u8, 5u8] {
                    for tile in &tile_points {
                        let id = (lane as u64) * 10000
                            + (surface as u64) * 1000
                            + (swath as u64) * 100
                            + *tile as u64;
                        if available.contains(&id) {
                            out.push(id);
                        }
                    }
                }
            }
        }
        out
    }

    /// Fine scan only the neighbourhood of coarse hits: expand the hit swath by
    /// 2 and the hit tile by 8, clamped to the S4 grid.  For the known captures
    /// this covers the full block while scanning ~30-130 tiles instead of 468.
    fn fine_tile_ids(&self, coarse_reports: &[TileMatchReport], lane: u8, surface: u8) -> Vec<u64> {
        let hits: Vec<TileCoord> = coarse_reports
            .iter()
            .filter(|r| r.pass_threshold)
            .filter_map(|r| TileCoord::from_id(r.tile_id))
            .filter(|c| c.lane == lane && c.surface == surface)
            .collect();

        if hits.is_empty() {
            return self
                .tile_list
                .iter()
                .copied()
                .filter(|id| {
                    TileCoord::from_id(*id)
                        .map_or(false, |c| c.lane == lane && c.surface == surface)
                })
                .collect();
        }

        // Some chip may have 4 swath (The chips were not evenly divided during cutting), so extend the hit swath by 2
        let swath_min = hits
            .iter()
            .map(|c| c.swath)
            .min()
            .unwrap()
            .saturating_sub(2)
            .max(1);
        let swath_max = hits
            .iter()
            .map(|c| c.swath)
            .max()
            .unwrap()
            .saturating_add(2)
            .min(6);
        let tile_min = hits
            .iter()
            .map(|c| c.tile)
            .min()
            .unwrap()
            .saturating_sub(8)
            .max(1);
        let tile_max = hits
            .iter()
            .map(|c| c.tile)
            .max()
            .unwrap()
            .saturating_add(8)
            .min(78);

        self.tile_list
            .iter()
            .copied()
            .filter(|id| {
                TileCoord::from_id(*id).map_or(false, |c| {
                    c.lane == lane
                        && c.surface == surface
                        && (swath_min..=swath_max).contains(&c.swath)
                        && (tile_min..=tile_max).contains(&c.tile)
                })
            })
            .collect()
    }

    fn choose_coarse_group(&self, reports: &[TileMatchReport]) -> Result<(u8, u8), AppError> {
        let mut scores: HashMap<(u8, u8), (usize, usize)> = HashMap::new();
        for report in reports.iter().filter(|r| r.pass_threshold) {
            if let Some(c) = TileCoord::from_id(report.tile_id) {
                let entry = scores.entry((c.lane, c.surface)).or_insert((0, 0));
                entry.0 += report.passed_num;
                entry.1 += 1;
            }
        }

        scores
            .into_iter()
            .max_by(|a, b| a.1.0.cmp(&b.1.0).then_with(|| a.1.1.cmp(&b.1.1)))
            .map(|((lane, surface), _)| (lane, surface))
            .ok_or_else(|| {
                AppError::InvalidInput(
                    "coarse scan found no tile above --threshold; use --full or a lower --threshold"
                        .to_string()
                )
            })
    }

    /// Connected components of tiles that pass the threshold.  Ranked by:
    /// total matched barcodes, average matched barcodes per tile, average match
    /// ratio, then tile count.
    fn detect_blocks(&self, reports: &[TileMatchReport]) -> Vec<Block> {
        let candidates: HashMap<u64, &TileMatchReport> = reports
            .iter()
            .filter(|r| r.pass_threshold)
            .map(|r| (r.tile_id, r))
            .collect();

        let mut visited: HashSet<u64> = HashSet::new();
        let mut blocks: Vec<Block> = Vec::new();

        for (&seed, seed_report) in &candidates {
            if !visited.insert(seed) {
                continue;
            }
            let Some(coord) = TileCoord::from_id(seed) else {
                continue;
            };

            let mut stack = vec![(seed, seed_report)];
            let mut tiles = Vec::new();
            let mut matched = 0usize;
            let mut ratio_sum = 0.0f32;

            while let Some((tile, report)) = stack.pop() {
                tiles.push(tile);
                matched += report.passed_num;
                ratio_sum += report.percent;

                let Some(coord) = TileCoord::from_id(tile) else {
                    continue;
                };

                for neighbor in coord.neighbors() {
                    let Some(report) = candidates.get(&neighbor) else {
                        continue;
                    };
                    if visited.insert(neighbor) {
                        stack.push((neighbor, report));
                    }
                }
            }

            let n = tiles.len();
            if n < self.min_block_tiles {
                continue;
            }

            tiles.sort_unstable();

            blocks.push(Block {
                lane: coord.lane,
                surface: coord.surface,
                tiles,
                matched,
                avg_matched: matched as f32 / n as f32,
                avg_ratio: ratio_sum / n as f32,
            });
        }

        blocks.sort_by(|a, b| {
            b.matched
                .cmp(&a.matched)
                .then_with(|| {
                    b.avg_matched
                        .partial_cmp(&a.avg_matched)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .then_with(|| {
                    b.avg_ratio
                        .partial_cmp(&a.avg_ratio)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .then_with(|| b.tiles.len().cmp(&a.tiles.len()))
        });
        blocks
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct TileCoord {
    lane: u8,
    surface: u8,
    swath: u8,
    tile: u8,
}

impl TileCoord {
    fn from_id(id: u64) -> Option<Self> {
        if !(11101..=42678).contains(&id) {
            return None;
        }
        let s = format!("{id:05}");
        let b = s.as_bytes();
        Some(Self {
            lane: b[0] - b'0',
            surface: b[1] - b'0',
            swath: b[2] - b'0',
            tile: (b[3] - b'0') * 10 + (b[4] - b'0'),
        })
    }

    fn neighbors(&self) -> Vec<u64> {
        let mut out = Vec::with_capacity(4);
        if self.swath > 1 {
            out.push(
                TileCoord {
                    swath: self.swath - 1,
                    ..*self
                }
                .id(),
            );
        }
        if self.swath < 6 {
            out.push(
                TileCoord {
                    swath: self.swath + 1,
                    ..*self
                }
                .id(),
            );
        }
        if self.tile > 1 {
            out.push(
                TileCoord {
                    tile: self.tile - 1,
                    ..*self
                }
                .id(),
            );
        }
        if self.tile < 78 {
            out.push(
                TileCoord {
                    tile: self.tile + 1,
                    ..*self
                }
                .id(),
            );
        }
        out
    }

    fn id(&self) -> u64 {
        (self.lane as u64) * 10000
            + (self.surface as u64) * 1000
            + (self.swath as u64) * 100
            + self.tile as u64
    }
}

#[derive(Debug, Clone)]
struct Block {
    pub lane: u8,
    pub surface: u8,
    pub tiles: Vec<u64>,
    pub matched: usize,
    pub avg_matched: f32,
    pub avg_ratio: f32,
}

impl Block {
    fn tile_ids(&self) -> String {
        self.tiles
            .iter()
            .map(|t| t.to_string())
            .collect::<Vec<_>>()
            .join(" ")
    }

    fn label(index: usize) -> String {
        format!("candidate {}", index + 1)
    }
}

struct TileMatchReport {
    tile_id: u64,
    passed_num: usize,
    total_num: usize,
    percent: f32,
    pass_threshold: bool,
}

impl TileMatchReport {
    #[inline]
    fn new(
        tile_id: u64,
        passed_num: usize,
        total_num: usize,
        percent: f32,
        pass_threshold: bool,
    ) -> Self {
        Self {
            tile_id,
            passed_num,
            total_num,
            percent,
            pass_threshold,
        }
    }

    #[inline]
    fn tile_id(&self) -> u64 {
        self.tile_id
    }
}

impl std::fmt::Display for TileMatchReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{:<7}\t{:<12}\t{:<14}\t{:<11.6}\t{}",
            self.tile_id,
            self.total_num,
            self.passed_num,
            self.percent,
            if self.pass_threshold { 1 } else { 0 }
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(min_block_tiles: usize) -> InitTilesMatchArgs {
        InitTilesMatchArgs {
            read: PathBuf::new(),
            barcode_file: PathBuf::new(),
            explicit_tile_list: false,
            full: true,
            tile_list: Vec::new(),
            num_barcode: 10_000,
            threshold: 0.00001,
            min_block_tiles,
            report: ReportMode::Minimal,
            cores: 1,
            quiet: false,
            pos: Position::new(true, false, false, 0, 32),
        }
    }

    fn report(tile_id: u64, matched: usize) -> TileMatchReport {
        TileMatchReport::new(
            tile_id,
            matched,
            2_700_000,
            matched as f32 / 2_700_000.0,
            true,
        )
    }

    fn block_tiles(
        start_swath: u8,
        start_tile: u8,
        swaths: u8,
        tiles: u8,
        matched: usize,
    ) -> Vec<TileMatchReport> {
        let mut out = Vec::new();
        for w in start_swath..start_swath + swaths {
            for t in start_tile..start_tile + tiles {
                let id = 32000 + (w as u64) * 100 + t as u64;
                out.push(report(id, matched));
            }
        }
        out
    }

    #[test]
    fn selects_higher_scoring_face() {
        let mut reports = block_tiles(4, 3, 3, 4, 100);
        reports.extend(
            block_tiles(4, 3, 3, 4, 30)
                .into_iter()
                .map(|r| report(r.tile_id() - 1000, r.passed_num)),
        );
        let blocks = args(4).detect_blocks(&reports);
        assert_eq!(blocks.len(), 2);
        assert_eq!(blocks[0].surface, 2);
        assert_eq!(blocks[0].tiles.len(), 12);
        assert_eq!(blocks[0].matched, 1200);
    }

    #[test]
    fn hides_small_blocks() {
        let reports = block_tiles(4, 3, 3, 4, 100);
        assert!(args(13).detect_blocks(&reports).is_empty());
    }

    #[test]
    fn coarse_grid_hits_known_capture_ranges() {
        let sets: Vec<Vec<u64>> = vec![
            vec![
                32403, 32404, 32405, 32406, 32503, 32504, 32505, 32506, 32603, 32604, 32605, 32606,
            ],
            vec![
                22423, 22424, 22425, 22426, 22523, 22524, 22525, 22526, 22623, 22624, 22625, 22626,
            ],
            vec![
                22433, 22434, 22435, 22533, 22534, 22535, 22536, 22632, 22633, 22634, 22635, 22636,
            ],
            vec![
                31215, 31216, 31217, 31218, 31219, 31220, 31315, 31316, 31317, 31318, 31319, 31320,
                31415, 31416, 31417, 31418, 31419, 31420, 31515, 31516, 31517, 31518, 31519, 31520,
            ],
            vec![
                31164, 31165, 31166, 31167, 31168, 31264, 31265, 31266, 31267, 31268, 31364, 31365,
                31366, 31367, 31368, 31464, 31465, 31466, 31467, 31468, 31564, 31565, 31566, 31567,
                31568, 31665, 31666, 31667,
            ],
        ];

        for set in sets {
            let mut a = args(4);
            a.tile_list = set.clone();
            let coarse = a.coarse_tile_ids();
            assert!(
                coarse.iter().any(|id| set.contains(id)),
                "coarse grid missed capture range {set:?}"
            );
        }
    }

    #[test]
    fn tile_coord_roundtrip() {
        let c = TileCoord::from_id(32604).unwrap();
        assert_eq!((c.lane, c.surface, c.swath, c.tile), (3, 2, 6, 4));
        assert_eq!(c.id(), 32604);
    }
}
