// ------------------
// 1. std
// ------------------
use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Duration;

// ------------------
// 2. external crates
// ------------------
use indicatif::{ProgressBar, ProgressStyle};
use rayon::{ThreadPoolBuilder, prelude::*};
use regex::Regex;
use rust_htslib::{bgzf, tpool};
use seq_io::fastq::Record;

// ------------------
// 3. inner crate
// ------------------
use crate::argparse::touchbarcode::TouchBarcodeArgs;
use crate::barcode::config::{BarcodeMode, OpenstContext};
use crate::barcode::iter::{BarcodesIter, complement, parse_id};
use crate::utils::error::AppError;
use crate::utils::fastq_iter::open;
use crate::utils::position::Position;
use crate::utils::tabix_index::build_tabix_index;
use crate::utils::tile_ids::normalize_tile_id;

mod process;

/// Handles barcode preprocessing workflow
///
/// # Arguments
/// - `args`: TouchBarcodeArgs struct containing input path and output configuration
///
/// # Errors
/// Returns AppError for possible I/O errors, system command not found, or execution failure
pub fn run(args: TouchBarcodeArgs) -> Result<(), AppError> {
    let args = init(args)?;
    fs::create_dir_all(&args.output)?;

    match &args.input {
        InputSource::PerTileFastq { .. } => run_per_tile(&args),
        InputSource::RunLevelFastq { fastq } => run_run_level(&args, fastq, false),
        InputSource::Bcl { .. } => run_bcl(&args),
    }
}

/// BCL input always starts from BCL data and overwrites any existing FASTQ.
fn run_bcl(args: &InitTouchBarcodeArgs) -> Result<(), AppError> {
    let fastq = args.single_fastq_path();
    run_run_level(args, &fastq, true)
}

fn run_run_level(
    args: &InitTouchBarcodeArgs,
    fastq: &Path,
    need_conversion: bool,
) -> Result<(), AppError> {
    eprintln!("touchbarcode: {}", fastq.display());
    eprintln!("[1/2] validating external commands...");
    args.validate_command(need_conversion)?;

    if need_conversion {
        eprintln!("[1/2] converting BCL -> FASTQ (bcl-convert)...");
        let pb = conversion_spinner();
        let result = args.convert_bcl_run();
        pb.finish_and_clear();
        result?;
    } else {
        eprintln!("[1/2] using FASTQ input (no conversion)");
    }

    if args.fastqc {
        eprintln!("FastQC: starting in background");
        args.run_fastqc(fastq)?;
    }

    eprintln!("[2/2] extracting barcodes...");
    stream_single_fastq(args, fastq)
}

fn conversion_spinner() -> ProgressBar {
    let pb = ProgressBar::new_spinner();
    pb.set_style(
        ProgressStyle::default_spinner()
            .template("{prefix:.bold.dim} {spinner:.green} {elapsed_precise} {msg}")
            .unwrap(),
    );
    pb.set_prefix("bcl-convert");
    pb.set_message("converting BCL -> FASTQ");
    pb.enable_steady_tick(Duration::from_millis(250));
    pb
}

fn extraction_progress(expected_tiles: Option<usize>) -> ProgressBar {
    let pb = match expected_tiles {
        Some(n) => ProgressBar::new(n as u64),
        None => ProgressBar::new_spinner(),
    };
    let style = match expected_tiles {
        Some(_) => ProgressStyle::default_bar()
            .template(
                "{prefix:.bold.dim} {spinner:.green} [{elapsed_precise}] [{wide_bar:.cyan/blue}] {pos}/{len} tiles {msg}"
            )
            .unwrap()
            .progress_chars("#>-"),
        None => ProgressStyle::default_spinner()
            .template(
                "{prefix:.bold.dim} {spinner:.green} {elapsed_precise} {pos} reads {msg}"
            )
            .unwrap(),
    };
    pb.set_style(style);
    pb.set_prefix("extracting");
    pb.set_message("barcodes");
    if expected_tiles.is_none() {
        pb.enable_steady_tick(Duration::from_millis(250));
    }
    pb
}

fn write_barcode_header<W: Write>(
    writer: &mut W,
    args: &InitTouchBarcodeArgs,
    source: &str,
    tile_count: Option<usize>,
) -> std::io::Result<()> {
    writeln!(writer, "#tool=opentools")?;
    writeln!(writer, "#version={}", env!("CARGO_PKG_VERSION"))?;
    writeln!(
        writer,
        "#created_at={}",
        crate::utils::time::local_timestamp()
    )?;
    writeln!(
        writer,
        "#command={}",
        std::env::args().collect::<Vec<_>>().join(" ")
    )?;
    writeln!(writer, "#source={source}")?;
    writeln!(writer, "#barcode_len={}", args.pos.len())?;
    writeln!(writer, "#revcomp={}", args.pos.is_revcomp())?;
    writeln!(
        writer,
        "#tile_count={}",
        tile_count
            .map(|n| n.to_string())
            .unwrap_or_else(|| "unknown".to_string())
    )?;
    writeln!(writer, "#tile_id\tx_pos\ty_pos\tbarcode")
}

fn write_barcode_footer<W: Write>(
    writer: &mut W,
    total_records: u64,
    tile_count: usize,
) -> std::io::Result<()> {
    writeln!(writer, "#total_records={total_records}")?;
    writeln!(writer, "#tile_count={tile_count}")?;
    writeln!(
        writer,
        "#completed_at={}",
        crate::utils::time::local_timestamp()
    )
}

/// One pass over the run-level FASTQ.  bcl-convert groups reads by tile and
/// writes them in coordinate order, so the output can be written directly to
/// one BGZF stream (no per-tile tmp files and no second merge pass).
fn stream_single_fastq(args: &InitTouchBarcodeArgs, fastq_path: &Path) -> Result<(), AppError> {
    let requested: Option<HashSet<String>> = args
        .requested_tiles()
        .map(|tiles| tiles.iter().cloned().collect());
    let header_tile_count = requested
        .as_ref()
        .map(|tiles| tiles.len())
        .or_else(|| args.extract_tile_ids().ok().map(|tiles| tiles.len()));

    let mut reader = open(fastq_path)?;

    let output_path = args.output.join("barcodes.txt.gz");
    let mut writer =
        bgzf::Writer::from_path_with_level(&output_path, bgzf::CompressionLevel::Default)?;
    let htslib_pool = tpool::ThreadPool::new(args.cores as u32)?;
    writer.set_thread_pool(&htslib_pool)?;
    write_barcode_header(
        &mut writer,
        args,
        &fastq_path.display().to_string(),
        header_tile_count,
    )?;

    let expected_tiles = header_tile_count;
    let pb = extraction_progress(expected_tiles);

    let mut current_tile: Option<String> = None;

    let mut cached_lane = String::new();
    let mut cached_tile = String::new();
    let mut tile_key = String::new();
    let mut selected = false;
    let mut seen_tiles = HashSet::new();
    let mut last_y = 0;
    let mut total = 0u64;
    let mut block = Vec::with_capacity((1 << 20) + 256);

    while let Some(record) = reader.next() {
        let record = record?;
        let id = record
            .id()
            .map_err(|e| AppError::InvalidInput(format!("invalid UTF-8 in FASTQ id: {e}")))?;
        let (lane, tile, x, y) = parse_id(id)?;

        if tile_key.is_empty() || cached_lane != lane || cached_tile != tile {
            cached_lane.clear();
            cached_lane.push_str(lane);

            cached_tile.clear();
            cached_tile.push_str(tile);

            tile_key.clear();
            tile_key.push_str(lane);
            tile_key.push('_');
            tile_key.push_str(tile);

            selected = requested.as_ref().is_none_or(|r| r.contains(&tile_key));
        }

        if !selected {
            continue;
        }

        let y_num: u64 = y.parse().map_err(|_| {
            AppError::InvalidInput(format!("invalid y coordinate '{y}' for tile {tile_key}"))
        })?;

        if current_tile.as_deref() != Some(tile_key.as_str()) {
            if seen_tiles.contains(&tile_key) {
                return Err(AppError::InvalidInput(format!(
                    "tile {tile_key} appears again after another tile; the FASTQ is not grouped by tile. Use a per-tile FASTQ directory as INPUT instead."
                )));
            }
            seen_tiles.insert(tile_key.clone());
            current_tile = Some(tile_key.clone());
            last_y = 0;
            if expected_tiles.is_some() {
                pb.set_position(seen_tiles.len() as u64);
                pb.set_message(format!("{total} reads"));
            }
        }

        if y_num < last_y {
            return Err(AppError::InvalidInput(format!(
                "tile {tile_key}: y coordinate decreased ({last_y} -> {y_num}); the FASTQ is not sorted by y and cannot be tabix-indexed. Sort the FASTQ first or use per-tile FASTQ."
            )));
        }
        last_y = y_num;

        if record.seq().len() < args.pos().end() || record.qual().len() < args.pos().end() {
            return Err(AppError::BarcodeRangeOutOfBounds {
                start: args.pos.start(),
                end: args.pos.end(),
                read_len: record.seq().len().min(record.qual().len()),
                read_id: id.to_string(),
            });
        }

        let seq = args.pos.safe_slice(&record.seq());
        for field in [lane, tile, "\t", x, "\t", y, "\t"] {
            block.extend_from_slice(field.as_bytes());
        }
        if args.pos().is_revcomp() {
            block.extend(seq.iter().rev().map(complement));
        } else {
            block.extend_from_slice(String::from_utf8_lossy(seq).as_bytes());
        }
        block.push(b'\n');

        if block.len() >= 1 << 20 {
            writer.write_all(&block)?;
            block.clear();
        }

        total += 1;

        if total % 100_000 == 0 {
            if expected_tiles.is_some() {
                pb.set_message(format!("{total} reads"));
            } else {
                pb.set_position(total);
            }
        }
    }

    if expected_tiles.is_some() {
        pb.set_position(seen_tiles.len() as u64);
    } else {
        pb.set_position(total);
    }
    pb.finish_with_message(format!("{total} reads"));

    write_barcode_footer(&mut writer, total, seen_tiles.len())?;
    writer.flush()?;
    drop(writer);

    if total == 0 {
        return Err(AppError::InvalidInput(format!(
            "no reads found in {}",
            fastq_path.display()
        )));
    }

    if let Some(requested) = &requested {
        for tile in requested {
            if !seen_tiles.contains(tile) {
                return Err(AppError::InvalidInput(format!(
                    "requested tile {tile} was not found in {}",
                    fastq_path.display()
                )));
            }
        }
    }

    build_tabix_index(&output_path, 1, 3, 3, true, args.cores as i32)?;

    println!("Barcodes written to: {}", output_path.display());
    println!("Created index for: {}", output_path.display());
    Ok(())
}

/// Legacy path for a directory of per-tile FASTQ files: extract in parallel,
/// merge the per-tile text files, then build the index.
fn run_per_tile(args: &InitTouchBarcodeArgs) -> Result<(), AppError> {
    let mut tile_ids = args.extract_tile_ids()?;
    println!("Found {} tile(s) to process", tile_ids.len());

    for tile_id in &tile_ids {
        let fastq = args.fastq_file(tile_id);
        if !fastq.is_file() {
            return Err(AppError::InvalidInput(format!(
                "FASTQ file not found for tile {tile_id}: {}",
                fastq.display()
            )));
        }
    }

    args.validate_command(false)?;

    if args.fastqc {
        eprintln!(
            "warning: --fastqc is only started for the run-level FASTQ; per-tile FASTQ mode skips it"
        );
    }

    let tmp_dir = args.output.join("tmp");
    fs::create_dir_all(&tmp_dir)?;
    println!("Use {} threads", args.cores);

    let pool = ThreadPoolBuilder::new()
        .num_threads(args.cores)
        .build()
        .map_err(|e| AppError::CommandError(format!("failed to build thread pool: {e}")))?;

    let total_records = Arc::new(AtomicU64::new(0));
    let pb = ProgressBar::new(tile_ids.len() as u64);
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{prefix:.bold.dim} {spinner:.green} [{elapsed_precise}] [{wide_bar:.cyan/blue}] {pos}/{len} {msg} ({eta})"
            )
            .unwrap()
            .progress_chars("#>-")
    );
    pb.set_prefix("Extracting barcodes");

    pool.install(|| {
        tile_ids
            .par_iter()
            .map(|tile_id| {
                let barcode_iter = args.create_barcode_iter(tile_id)?;
                let count = barcode_iter.extract_chip_barcodes(args.render_writer(tile_id)?)?;
                total_records.fetch_add(count, Ordering::Relaxed);
                pb.inc(1);
                Ok(())
            })
            .collect::<Result<(), AppError>>()
    })?;
    pb.finish_and_clear();

    tile_ids.par_sort_unstable();
    let files: Vec<PathBuf> = tile_ids
        .iter()
        .map(|tile_id| args.output.join(format!("tmp/{tile_id}.txt")))
        .collect();

    let output_path = args.output.join("barcodes.txt.gz");
    let mut writer =
        bgzf::Writer::from_path_with_level(&output_path, bgzf::CompressionLevel::Default)?;
    let htslib_pool = tpool::ThreadPool::new(args.cores as u32)?;
    writer.set_thread_pool(&htslib_pool)?;
    write_barcode_header(&mut writer, args, "per-tile FASTQ", Some(tile_ids.len()))?;

    for path in &files {
        let mut reader = fs::File::open(path).map(BufReader::new)?;
        std::io::copy(&mut reader, &mut writer)?;
    }
    write_barcode_footer(
        &mut writer,
        total_records.load(Ordering::Relaxed),
        tile_ids.len(),
    )?;
    writer.flush()?;
    drop(writer);

    if tmp_dir.exists() {
        fs::remove_dir_all(&tmp_dir)?;
    }

    build_tabix_index(&output_path, 1, 3, 3, true, args.cores as i32)?;

    println!("Barcodes written to: {}", output_path.display());
    println!("Created index for: {}", output_path.display());
    Ok(())
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum InputSource {
    /// BCL run directory, e.g. /.../260830_rna/bcl
    Bcl { dir: PathBuf },

    /// One run-level FASTQ file.
    RunLevelFastq { fastq: PathBuf },

    /// Directory of per-tile FASTQ files:
    /// <root>/<tile>/Undetermined_S0_R1_001.fastq.gz
    PerTileFastq { root: PathBuf },
}

fn validate_input_path(path: &Path) -> io::Result<PathBuf> {
    if !path.exists() {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!("{} does not exist", path.display()),
        ));
    }
    if path.is_relative() {
        return path.canonicalize();
    }
    Ok(path.to_path_buf())
}

fn has_per_tile_fastq(dir: &Path) -> Result<bool, AppError> {
    for entry in fs::read_dir(dir)? {
        let entry = entry?;
        if !entry.file_type()?.is_dir() {
            continue;
        }
        if entry
            .path()
            .join("Undetermined_S0_R1_001.fastq.gz")
            .is_file()
        {
            return Ok(true);
        }
    }
    Ok(false)
}

fn infer_input(path: &Path) -> Result<InputSource, AppError> {
    if path.is_file() {
        return Ok(InputSource::RunLevelFastq {
            fastq: path.to_path_buf(),
        });
    }

    if path.join("RunInfo.xml").is_file() {
        return Ok(InputSource::Bcl {
            dir: path.to_path_buf(),
        });
    }

    let run_level = path.join("Undetermined_S0_R1_001.fastq.gz");
    if run_level.is_file() {
        return Ok(InputSource::RunLevelFastq { fastq: run_level });
    }

    if has_per_tile_fastq(path)? {
        return Ok(InputSource::PerTileFastq {
            root: path.to_path_buf(),
        });
    }

    Err(AppError::InvalidInput(format!(
        "cannot infer input type for {}: expected RunInfo.xml (BCL), \
         Undetermined_S0_R1_001.fastq.gz (run-level FASTQ), or \
         <tile>/Undetermined_S0_R1_001.fastq.gz (per-tile FASTQ)",
        path.display()
    )))
}

fn init(args: TouchBarcodeArgs) -> Result<InitTouchBarcodeArgs, AppError> {
    let input = infer_input(&validate_input_path(&args.input)?)?;

    let output = match args.output {
        Some(output) => output,
        None => match &input {
            InputSource::Bcl { dir } => dir
                .parent()
                .ok_or_else(|| {
                    AppError::InvalidInput(format!(
                        "BCL directory has no parent: {}",
                        dir.display()
                    ))
                })?
                .to_path_buf(),
            _ => {
                return Err(AppError::InvalidInput(
                    "--output is required for FASTQ input".to_string(),
                ));
            }
        },
    };

    let fastq_root = match &input {
        InputSource::Bcl { .. } => output.join("fastq"),
        InputSource::RunLevelFastq { fastq } => fastq
            .parent()
            .ok_or_else(|| {
                AppError::InvalidInput(format!("FASTQ file has no parent: {}", fastq.display()))
            })?
            .to_path_buf(),
        InputSource::PerTileFastq { root } => root.clone(),
    };

    let pos = match (args.mode, args.barcode_pos) {
        (BarcodeMode::Custom, Some(pos)) => pos,
        (BarcodeMode::Custom, None) => {
            return Err(AppError::InvalidInput(
                "custom barcode mode requires --barcode-pos".to_string(),
            ));
        }
        (BarcodeMode::Openst28bc, None) => BarcodeMode::openst(OpenstContext::Chip28),
        (BarcodeMode::Openst32bc, None) => BarcodeMode::openst(OpenstContext::Chip32),
        _ => {
            return Err(AppError::InvalidInput(format!(
                "barcode mode {:?} is not supported by touchbarcode; use openst28bc, openst32bc or custom",
                args.mode
            )));
        }
    };

    let n_core = crate::utils::cores::resolve_cores(args.cores);

    Ok(InitTouchBarcodeArgs::new(
        input,
        output,
        n_core,
        args.fastqc,
        pos,
        args.tiles,
        fastq_root,
    ))
}

struct InitTouchBarcodeArgs {
    input: InputSource,
    output: PathBuf,
    cores: usize,
    fastqc: bool,
    pos: Position,
    tiles: Option<Vec<String>>,
    fastq_root: PathBuf,
}

impl InitTouchBarcodeArgs {
    #[inline]
    fn new(
        input: InputSource,
        output: PathBuf,
        cores: usize,
        fastqc: bool,
        pos: Position,
        tiles: Option<Vec<String>>,
        fastq_root: PathBuf,
    ) -> Self {
        Self {
            input,
            output,
            cores,
            fastqc,
            pos,
            tiles,
            fastq_root,
        }
    }

    #[inline]
    fn bcl_dir(&self) -> Option<&Path> {
        match &self.input {
            InputSource::Bcl { dir } => Some(dir),
            _ => None,
        }
    }

    #[inline]
    pub fn pos(&self) -> &Position {
        &self.pos
    }

    #[inline]
    fn requested_tiles(&self) -> Option<&[String]> {
        self.tiles.as_deref()
    }

    #[inline]
    fn single_fastq_path(&self) -> PathBuf {
        match &self.input {
            InputSource::Bcl { .. } => self.fastq_root.join("Undetermined_S0_R1_001.fastq.gz"),
            InputSource::RunLevelFastq { fastq } => fastq.clone(),
            InputSource::PerTileFastq { root } => root.join("Undetermined_S0_R1_001.fastq.gz"),
        }
    }

    #[inline]
    fn fastq_path(&self, tile_id: &str) -> PathBuf {
        self.fastq_root.join(tile_id)
    }

    #[inline]
    fn fastq_file(&self, tile_id: &str) -> PathBuf {
        self.fastq_root
            .join(format!("{tile_id}/Undetermined_S0_R1_001.fastq.gz"))
    }

    #[inline]
    fn tmp_file(&self, tile_id: &str) -> PathBuf {
        self.output.join(format!("tmp/{}.txt", tile_id))
    }

    fn discover_fastq_tiles(&self) -> Result<Vec<String>, AppError> {
        let mut tiles = Vec::new();
        for entry in fs::read_dir(&self.fastq_root)? {
            let entry = entry?;
            if !entry.file_type()?.is_dir() {
                continue;
            }
            let name = entry.file_name();
            let name = match name.to_str() {
                Some(name) => name,
                None => continue,
            };
            if let Ok(tile) = normalize_tile_id(name) {
                if self.fastq_file(&tile).is_file() {
                    tiles.push(tile);
                }
            }
        }
        Ok(tiles)
    }

    fn extract_tile_ids(&self) -> Result<Vec<String>, AppError> {
        let mut tile_ids = match &self.input {
            InputSource::Bcl { dir } => {
                let path = dir.join("RunInfo.xml");
                let re = Regex::new(r#"<Tile>([1-4]_[0-9]{4})</Tile>"#).unwrap();
                let content = fs::read_to_string(&path)?;
                let tiles: Vec<String> = re
                    .captures_iter(&content)
                    .filter_map(|cap| cap.get(1).map(|id| id.as_str().to_string()))
                    .collect();

                if let Some(requested) = &self.tiles {
                    for tile in requested {
                        if !tiles.contains(tile) {
                            return Err(AppError::CommandError(format!(
                                "requested tile {tile} is not present in {}",
                                path.display()
                            )));
                        }
                    }
                }
                tiles
            }
            InputSource::PerTileFastq { .. } => {
                let available = self.discover_fastq_tiles()?;
                if let Some(requested) = &self.tiles {
                    for tile in requested {
                        if !available.contains(tile) {
                            return Err(AppError::CommandError(format!(
                                "requested tile {tile} has no FASTQ under {}",
                                self.fastq_root.display()
                            )));
                        }
                    }
                }
                available
            }
            InputSource::RunLevelFastq { .. } => {
                return Err(AppError::InvalidInput(
                    "tile discovery is not available for a run-level FASTQ input;\nuse a per-tile FASTQ directory or a BCL directory"
                        .to_string(),
                ));
            }
        };

        if let Some(requested) = &self.tiles {
            tile_ids.retain(|tile| requested.contains(tile));
        }

        tile_ids.sort_unstable();
        tile_ids.dedup();

        if tile_ids.is_empty() {
            return Err(AppError::CommandError(format!(
                "no tiles found (input: {:?}, fastq root: {})",
                self.input,
                self.fastq_root.display()
            )));
        }

        Ok(tile_ids)
    }

    fn render_writer(&self, tile_id: &str) -> io::Result<BufWriter<File>> {
        fs::OpenOptions::new()
            .write(true)
            .create(true)
            .truncate(true)
            .open(self.tmp_file(tile_id))
            .map(BufWriter::new)
    }

    fn create_barcode_iter(
        &self,
        tile_id: &str,
    ) -> io::Result<BarcodesIter<'_, impl std::io::Read>> {
        let inner = open(
            self.fastq_path(tile_id)
                .join("Undetermined_S0_R1_001.fastq.gz"),
        )?;
        // touchbarcode keeps every read: no quality/pattern/duplicate filtering.
        Ok(BarcodesIter::new(inner, &self.pos))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    static COUNTER: AtomicUsize = AtomicUsize::new(0);

    fn make_args(tiles: Option<Vec<String>>) -> (std::path::PathBuf, InitTouchBarcodeArgs) {
        let n = COUNTER.fetch_add(1, Ordering::SeqCst);
        let dir = std::env::temp_dir().join(format!("opentools-tb-{}-{n}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        fs::write(
            dir.join("RunInfo.xml"),
            "<Run><Tiles><Tile>3_2604</Tile><Tile>3_2605</Tile><Tile>1_1101</Tile></Tiles></Run>",
        )
        .unwrap();
        let args = InitTouchBarcodeArgs::new(
            InputSource::Bcl { dir: dir.clone() },
            dir.join("out"),
            1,
            false,
            Position::new(true, false, false, 0, 32),
            tiles,
            dir.join("fastq"),
        );
        (dir, args)
    }

    #[test]
    fn extracts_all_tiles_by_default() {
        let (dir, args) = make_args(None);
        let tiles = args.extract_tile_ids().unwrap();
        assert_eq!(tiles, vec!["1_1101", "3_2604", "3_2605"]);
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn extracts_only_requested_tiles() {
        let (dir, args) = make_args(Some(vec!["3_2605".into()]));
        let tiles = args.extract_tile_ids().unwrap();
        assert_eq!(tiles, vec!["3_2605"]);
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn rejects_missing_requested_tile() {
        let (dir, args) = make_args(Some(vec!["4_4444".into()]));
        assert!(args.extract_tile_ids().is_err());
        let _ = fs::remove_dir_all(dir);
    }

    fn temp_dir(tag: &str) -> std::path::PathBuf {
        let n = COUNTER.fetch_add(1, Ordering::SeqCst);
        let dir =
            std::env::temp_dir().join(format!("opentools-infer-{tag}-{}-{n}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn infers_run_level_file() {
        let dir = temp_dir("file");
        let file = dir.join("Undetermined_S0_R1_001.fastq.gz");
        fs::write(&file, b"").unwrap();
        assert!(matches!(
            infer_input(&file).unwrap(),
            InputSource::RunLevelFastq { .. }
        ));
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn infers_bcl_directory() {
        let dir = temp_dir("bcl");
        fs::write(dir.join("RunInfo.xml"), b"<Run/>").unwrap();
        assert!(matches!(
            infer_input(&dir).unwrap(),
            InputSource::Bcl { .. }
        ));
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn infers_run_level_directory() {
        let dir = temp_dir("run-level");
        fs::write(dir.join("Undetermined_S0_R1_001.fastq.gz"), b"").unwrap();
        assert!(matches!(
            infer_input(&dir).unwrap(),
            InputSource::RunLevelFastq { .. }
        ));
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn infers_per_tile_directory() {
        let dir = temp_dir("per-tile");
        let tile = dir.join("3_2604");
        fs::create_dir_all(&tile).unwrap();
        fs::write(tile.join("Undetermined_S0_R1_001.fastq.gz"), b"").unwrap();
        assert!(matches!(
            infer_input(&dir).unwrap(),
            InputSource::PerTileFastq { .. }
        ));
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn rejects_unknown_input_directory() {
        let dir = temp_dir("unknown");
        assert!(infer_input(&dir).is_err());
        let _ = fs::remove_dir_all(dir);
    }
}
