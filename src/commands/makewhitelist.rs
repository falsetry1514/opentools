// ------------------
// 1. std
// ------------------
use std::collections::HashSet;
use std::fs;
use std::io::{BufWriter, Write};
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use indicatif::{ProgressBar, ProgressStyle};
use rayon::ThreadPoolBuilder;
use rayon::prelude::*;
use rust_htslib::tbx::{Read, Reader as TbxReader};

// ------------------
// 3. inner crate
// ------------------
use crate::argparse::makewhitelist::MakeWhitelistArgs;
use crate::utils::error::AppError;

pub fn run(args: MakeWhitelistArgs) -> Result<(), AppError> {
    crate::utils::paths::validate_file_argument(&args.barcode_file)?;
    init(args).run()
}

fn init(args: MakeWhitelistArgs) -> InitMakeWhitelistArgs {
    let n_core = crate::utils::cores::resolve_cores(args.cores);

    let mut tile_list = args.tile_list;
    tile_list.sort_unstable();
    tile_list.dedup();

    let chip = args.chip.unwrap_or_else(|| {
        args.barcode_file
            .parent()
            .and_then(|p| p.file_name())
            .map(|n| n.to_string_lossy().to_string())
            .unwrap_or_else(|| "unknown".to_string())
    });

    InitMakeWhitelistArgs {
        barcode_file: args.barcode_file,
        output_dir: args.output_dir,
        tile_list,
        cores: n_core,
        chip,
        sample: args.sample,
    }
}

struct InitMakeWhitelistArgs {
    barcode_file: PathBuf,
    output_dir: PathBuf,
    tile_list: Vec<u64>,
    cores: usize,
    chip: String,
    sample: Option<String>,
}

impl InitMakeWhitelistArgs {
    fn read_tile(&self, tile_id: u64) -> Result<Vec<String>, AppError> {
        let mut reader = TbxReader::from_path(&self.barcode_file)?;
        let tid = reader
            .tid(&tile_id.to_string())
            .map_err(|_| AppError::TileNotFound {
                tile_id,
                path: self.barcode_file.clone(),
            })?;
        reader.fetch(tid, 0, i64::MAX as u64)?;

        let mut records = Vec::new();
        for record in reader.records() {
            let bytes = record?;
            let line = std::str::from_utf8(&bytes).map_err(|_| {
                AppError::InvalidInput(format!("invalid UTF-8 in barcode file for tile {tile_id}"))
            })?;
            records.push(line.to_string());
        }
        Ok(records)
    }

    fn run(self) -> Result<(), AppError> {
        fs::create_dir_all(&self.output_dir)?;

        let pool = ThreadPoolBuilder::new()
            .num_threads(self.cores)
            .build()
            .map_err(|e| AppError::CommandError(format!("failed to build thread pool: {e}")))?;

        let chunk_size = std::cmp::max(1, std::cmp::min(4, self.cores / 4));
        let pb = ProgressBar::new(self.tile_list.len() as u64);
        pb.set_style(
            ProgressStyle::default_bar()
                .template(
                    "{prefix:.bold.dim} {spinner:.green} [{elapsed_precise}] [{wide_bar:.cyan/blue}] {pos}/{len} ({eta})"
                )
                .unwrap()
                .progress_chars("#>-")
        );
        pb.set_prefix("Reading tiles");

        let mut map_writer = BufWriter::new(fs::File::create(
            self.output_dir.join("barcode_mapping.txt"),
        )?);
        let mut whitelist_writer = BufWriter::new(fs::File::create(
            self.output_dir.join("barcode_whitelist.txt"),
        )?);

        let mut seen: HashSet<String> = HashSet::new();
        let mut n_records: u64 = 0;

        // Process chunks in parallel, write in tile-list order for determinism.
        for chunk in self.tile_list.chunks(chunk_size) {
            let results: Vec<(u64, Result<Vec<String>, AppError>)> = pool.install(|| {
                chunk
                    .par_iter()
                    .map(|&tile_id| (tile_id, self.read_tile(tile_id)))
                    .collect()
            });

            for (tile_id, result) in results {
                let records = result?;
                for record in records {
                    let barcode = record.splitn(4, '\t').nth(3).ok_or_else(|| {
                        AppError::InvalidInput(format!(
                            "invalid barcode record for tile {tile_id}: {record}"
                        ))
                    })?;
                    writeln!(map_writer, "{record}")?;
                    if seen.insert(barcode.to_string()) {
                        writeln!(whitelist_writer, "{barcode}")?;
                    }
                    n_records += 1;
                }
                pb.inc(1);
            }
        }

        map_writer.flush()?;
        whitelist_writer.flush()?;
        pb.finish_and_clear();

        let completed_at = crate::utils::time::local_timestamp();

        let mut info = BufWriter::new(fs::File::create(self.output_dir.join("chip_info.tsv"))?);
        writeln!(info, "chip_id\t{}", self.chip)?;
        writeln!(info, "chip_barcode_file\t{}", self.barcode_file.display())?;
        writeln!(info, "sample\t{}", self.sample.as_deref().unwrap_or(""))?;
        writeln!(info, "n_tiles\t{}", self.tile_list.len())?;
        writeln!(info, "n_records\t{n_records}")?;
        writeln!(info, "n_unique_barcodes\t{}", seen.len())?;
        writeln!(info, "completed_at\t{completed_at}")?;
        info.flush()?;

        println!("Chip: {}", self.chip);
        println!("Tiles: {}", self.tile_list.len());
        println!("Records: {n_records}");
        println!("Unique barcodes: {}", seen.len());
        println!("Output: {}", self.output_dir.display());
        Ok(())
    }
}
