// ------------------
// 1. std
// ------------------
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::time::Instant;

// ------------------
// 2. external crates
// ------------------
use rayon::{ThreadPoolBuilder, prelude::*};

// ------------------
// 3. inner crate
// ------------------
use super::barcode_index::build_from_whitelist;
use crate::argparse::correctbarcode::{CorrectBarcodeArgs, OutMode};
use crate::barcode::correct::{BarcodeIndex, Correction, EditKind, read_queries};
use crate::utils::{cores::resolve_cores, error::AppError};

pub fn run(args: CorrectBarcodeArgs) -> Result<(), AppError> {
    if args.dist > 1 {
        return Err(AppError::CommandError(format!(
            "--dist must be 0 or 1, got {}",
            args.dist
        )));
    }

    let cores = resolve_cores(args.cores);

    let source_start = Instant::now();

    let index_loaded = args.index.is_some();

    let index = match (args.index.as_deref(), args.whitelist.as_deref()) {
        (Some(path), None) => BarcodeIndex::load(path)?,
        (None, Some(path)) => {
            let expected_len = args.mode.resolve_position(args.barcode_pos)?.len();
            build_from_whitelist(path, expected_len, args.prefix_len)?
        }
        _ => {
            return Err(AppError::CommandError(
                "specify either --whitelist or --index".into(),
            ));
        }
    };
    let l = index.l();
    let n_whitelist = index.len();

    let build_elapsed = source_start.elapsed();

    let t_queries = Instant::now();
    let queries = read_queries(&args.input, l)?;
    let n_queries = queries.len();
    let read_elapsed = t_queries.elapsed();

    let pool = ThreadPoolBuilder::new()
        .num_threads(cores)
        .build()
        .map_err(|e| AppError::CommandError(format!("failed to build thread pool: {e}")))?;

    let t_correct = Instant::now();
    let results: Vec<Correction> = pool.install(|| {
        (0..n_queries)
            .into_par_iter()
            .map(|i| index.correct(queries.seq(i), args.dist, args.ambiguous))
            .collect()
    });
    let correct_elapsed = t_correct.elapsed();

    let t_write = Instant::now();
    let mut out = open_output(&args.output)?;

    if args.out_mode == OutMode::Table && !args.no_header {
        out.write_all(b"barcode\tmatch\tedit\n")?;
    }

    let mut n_match: u64 = 0;
    let mut n_nomatch: u64 = 0;
    let mut n_ambiguous: u64 = 0;
    let mut edit_counts: HashMap<EditKind, u64> = HashMap::new();

    for (i, correction) in results.into_iter().enumerate() {
        if args.stats_out.is_some() {
            *edit_counts.entry(correction.edit).or_insert(0) += 1;
        }
        let is_ambiguous = correction.edit == EditKind::Ambiguous;
        match correction.matched {
            Some(_) => n_match += 1,
            None if is_ambiguous => n_ambiguous += 1,
            None => n_nomatch += 1,
        }

        match (args.out_mode, correction.matched) {
            (OutMode::Match, Some(matched)) => {
                out.write_all(&matched[..correction.len])?;
                out.write_all(b"\n")?;
            }
            (OutMode::Match, None) => {}
            (OutMode::Table, matched) => {
                out.write_all(queries.seq(i))?;
                out.write_all(b"\t")?;
                if let Some(matched) = matched {
                    out.write_all(&matched[..correction.len])?;
                    out.write_all(b"\t")?;
                    correction.edit.write_label(&mut out)?;
                } else if is_ambiguous && args.mark_ambiguous {
                    out.write_all(b"*\tA")?;
                } else {
                    out.write_all(b"*\tX")?;
                }
                out.write_all(b"\n")?;
            }
        }
    }

    out.flush()?;
    let write_elapsed = t_write.elapsed();

    if let Some(stats_path) = &args.stats_out {
        let mut stats = BufWriter::new(File::create(stats_path)?);

        writeln!(stats, "edit\tn")?;

        let mut rows: Vec<(EditKind, u64)> = edit_counts.into_iter().collect();
        rows.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.label().cmp(&b.0.label())));
        for (edit, n) in rows {
            writeln!(stats, "{}\t{}", edit.label(), n)?;
        }
        stats.flush()?;
    }

    if !args.quiet {
        let n_total = n_queries as u64;
        let match_rate = if n_total == 0 {
            0.0
        } else {
            (n_match as f64) / (n_total as f64) * 100.0
        };
        eprintln!("[correctbarcode] whitelist: {n_whitelist} barcodes x {l} bp");
        eprintln!(
            "[correctbarcode] index: {} barcodes x {} bp, {} bp prefix buckets ({} in {:.2?})",
            index.len(),
            index.l(),
            index.prefix_len(),
            if index_loaded { "loaded" } else { "built" },
            build_elapsed
        );
        eprintln!(
            "[correctbarcode] queries: {n_queries}, matched: {n_match} ({match_rate:.2}%), no-match: {n_nomatch}, ambiguous: {n_ambiguous}"
        );
        eprintln!(
            "[correctbarcode] time: read {:.2?}, index {:.2?}, correct {:.2?}, write {:.2?}",
            read_elapsed, build_elapsed, correct_elapsed, write_elapsed
        );
    }

    Ok(())
}

fn open_output(path: &str) -> Result<Box<dyn Write>, AppError> {
    if path == "-" {
        Ok(Box::new(BufWriter::with_capacity(1 << 20, io::stdout())))
    } else {
        let file = File::create(path)?;
        Ok(Box::new(BufWriter::with_capacity(1 << 20, file)))
    }
}
