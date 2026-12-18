// ------------------
// 1. std
// ------------------
use std::collections::HashMap;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::time::Duration;
use std::time::Instant;

// ------------------
// 2. external crates
// ------------------
use rayon::prelude::*;

// ------------------
// 3. inner crate
// ------------------

use crate::barcode::correct::{
    BarcodeIndex, Correction, Corrector, EditKind, QuerySet, Rules, reader::QueryReader,
};
use crate::{
    io::output::Outputs,
    utils::{cores::worker_pool, error::AppError},
};

pub(crate) struct CorrectionBatch {
    pub(crate) index: BarcodeIndex,
    pub(crate) load_elapsed: Duration,
    pub(crate) input: String,
    pub(crate) output: String,
    pub(crate) rules: Rules,
    pub(crate) cores: usize,
    pub(crate) no_header: bool,
    pub(crate) stats_out: Option<String>,
    pub(crate) quiet: bool,
}

#[derive(Default)]
struct Counts {
    n_match: u64,
    n_nomatch: u64,
    n_ambiguous: u64,
    edit_counts: HashMap<EditKind, u64>,
}

impl Counts {
    fn write_matches(
        &mut self,
        out: &mut impl Write,
        queries: &QuerySet,
        results: &[Correction],
        stats: bool,
    ) -> Result<(), AppError> {
        for (i, correction) in results.iter().enumerate() {
            if stats {
                *self.edit_counts.entry(correction.edit).or_insert(0) += 1;
            }
            match correction.matched {
                Some(_) => self.n_match += 1,
                None if correction.edit == EditKind::Ambiguous => self.n_ambiguous += 1,
                None => self.n_nomatch += 1,
            }
            out.write_all(queries.seq(i))?;
            out.write_all(b"\t")?;
            if let Some(matched) = &correction.matched {
                out.write_all(&matched[..correction.len])?;
            } else {
                out.write_all(b"*")?;
            }
            out.write_all(b"\t")?;
            correction.edit.write_label(out)?;
            out.write_all(b"\n")?;
        }
        Ok(())
    }

    fn write_stats(&self, mut stats: impl Write) -> Result<(), AppError> {
        writeln!(stats, "edit\tn")?;
        let mut rows: Vec<_> = self.edit_counts.iter().collect();
        rows.sort_by(|a, b| b.1.cmp(a.1).then_with(|| a.0.label().cmp(&b.0.label())));
        for (edit, n) in rows {
            writeln!(stats, "{}\t{}", edit.label(), n)?;
        }
        stats.flush()?;
        Ok(())
    }
}

impl CorrectionBatch {
    pub(crate) fn execute(self) -> Result<(), AppError> {
        const BATCH_SIZE: usize = 65_536;
        let index = &self.index;
        let mut reader = QueryReader::open(&self.input, index.l())?;
        let pool = worker_pool(self.cores)?;
        let corrector = Corrector::new(index, self.rules);
        let mut outputs = Outputs::default();
        let sink: Box<dyn Write> = if self.output == "-" {
            Box::new(io::stdout())
        } else {
            Box::new(outputs.create_file(Path::new(&self.output))?)
        };
        let mut out = BufWriter::with_capacity(1 << 20, sink);
        let stats = self
            .stats_out
            .as_deref()
            .map(|path| outputs.create(Path::new(path)))
            .transpose()?;
        let mut counts = Counts::default();
        let mut results = Vec::new();
        let mut read_elapsed = Duration::ZERO;
        let mut correct_elapsed = Duration::ZERO;
        let mut write_elapsed = Duration::ZERO;
        let mut header_pending = !self.no_header;
        loop {
            let start = Instant::now();
            let queries = reader.read_batch(BATCH_SIZE)?;
            read_elapsed += start.elapsed();
            let start = Instant::now();
            if !queries.is_empty() {
                pool.install(|| {
                    (0..queries.len())
                        .into_par_iter()
                        .map(|i| corrector.apply(queries.seq(i)))
                        .collect_into_vec(&mut results)
                });
            }
            correct_elapsed += start.elapsed();
            let start = Instant::now();
            if header_pending {
                out.write_all(b"barcode\tmatch\tedit\n")?;
                header_pending = false;
            }
            if !queries.is_empty() {
                counts.write_matches(&mut out, queries, &results, stats.is_some())?;
            }
            if queries.len() < BATCH_SIZE {
                out.flush()?;
                write_elapsed += start.elapsed();
                break;
            }
            write_elapsed += start.elapsed();
        }
        if let Some(file) = stats {
            counts.write_stats(file)?;
        }
        outputs.commit()?;
        let Counts {
            n_match,
            n_nomatch,
            n_ambiguous,
            ..
        } = counts;
        let n_queries = n_match + n_nomatch + n_ambiguous;
        if !self.quiet {
            let n_total = n_queries;
            let match_rate = if n_total == 0 {
                0.0
            } else {
                (n_match as f64) / (n_total as f64) * 100.0
            };
            eprintln!(
                "[correctbarcode] index: {} barcodes x {} bp, layout {}",
                index.len(),
                index.l(),
                index.layout(),
            );
            eprintln!(
                "[correctbarcode] queries: {n_queries}, matched: {n_match} ({match_rate:.2}%), no-match: {n_nomatch}, ambiguous: {n_ambiguous}"
            );
            eprintln!(
                "[correctbarcode] time: read {:.2?}, index {:.2?}, correct {:.2?}, write {:.2?}",
                read_elapsed, self.load_elapsed, correct_elapsed, write_elapsed
            );
        }

        Ok(())
    }
}
