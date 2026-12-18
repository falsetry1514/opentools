//! Correct barcodes and write tagged FASTQ records.

// ------------------
// 1. std
// ------------------
use std::io::Write;
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use rayon::prelude::*;

// ------------------
// 3. inner crate
// ------------------

use crate::barcode::correct::{BarcodeIndex, Corrector, Rules};

use crate::utils::cores::worker_pool;
use crate::utils::error::AppError;
use crate::utils::fastq_iter::ReadPairs;
use crate::utils::position::Position;

mod quality;
mod record;
use crate::io::output::Outputs;
use quality::DemuxQuality;

enum Outcome {
    Hit(Vec<Vec<u8>>),
    NoMatch,
    Ambiguous,
    Short,
    UmiContainsN,
    UmiHomopolymer,
}

pub(crate) struct Demultiplexer {
    pub(crate) r1: PathBuf,
    pub(crate) r2: Option<PathBuf>,
    pub(crate) index1: Option<PathBuf>,
    pub(crate) index2: Option<PathBuf>,
    pub(crate) index: BarcodeIndex,
    pub(crate) barcode: Vec<Position>,
    pub(crate) umi: Vec<Position>,
    pub(crate) filter_umi_n: bool,
    pub(crate) filter_umi_homopolymer: bool,
    pub(crate) seq1: Position,
    pub(crate) seq2: Option<Position>,
    pub(crate) out1: PathBuf,
    pub(crate) out2: Option<PathBuf>,
    pub(crate) stats: Option<PathBuf>,
    pub(crate) cycle_stats: Option<PathBuf>,
    pub(crate) rules: Rules,
    pub(crate) cores: usize,
}

#[derive(Default)]
struct Totals {
    stats: DemuxQuality,
    hits: u64,
    missed: u64,
    ambiguous: u64,
    short: u64,
    umi_contains_n: u64,
    umi_homopolymer: u64,
}

impl Demultiplexer {
    fn process_batches(
        &self,
        reads: &mut ReadPairs,
        pool: &rayon::ThreadPool,
        outputs: &mut Outputs,
        enabled: bool,
    ) -> Result<Totals, AppError> {
        let mut totals = Totals::default();
        const BATCH_SIZE: usize = 4096;
        let corrector = Corrector::new(&self.index, self.rules);
        let mut batch = Vec::with_capacity(BATCH_SIZE);
        let mut chunks = Vec::new();
        loop {
            batch.clear();
            for item in reads.by_ref().take(BATCH_SIZE) {
                batch.push(item?);
            }
            if batch.is_empty() {
                break;
            }

            pool.install(|| {
                batch
                    .par_chunks(128)
                    .map(|chunk| {
                        let mut local = enabled.then(DemuxQuality::default);
                        let results: Vec<_> = chunk
                            .iter()
                            .map(|p| self.process(p, &corrector, &mut local))
                            .collect();
                        (results, local)
                    })
                    .collect_into_vec(&mut chunks)
            });

            for (results, local) in chunks.drain(..) {
                if let Some(metrics) = local {
                    totals.stats.merge(metrics);
                }
                for item in results {
                    match item {
                        Outcome::Hit(records) => {
                            for (stream, data) in outputs.streams.iter_mut().zip(records) {
                                stream.write(&data)?;
                            }
                            totals.hits += 1;
                        }
                        Outcome::Ambiguous => totals.ambiguous += 1,
                        Outcome::UmiContainsN => totals.umi_contains_n += 1,
                        Outcome::UmiHomopolymer => totals.umi_homopolymer += 1,
                        Outcome::Short => totals.short += 1,
                        Outcome::NoMatch => totals.missed += 1,
                    }
                }
            }
        }
        Ok(totals)
    }

    fn open_reads(&self) -> Result<ReadPairs, AppError> {
        ReadPairs::open(
            &self.r1,
            self.r2.as_deref(),
            self.index1.as_deref(),
            self.index2.as_deref(),
        )
    }

    pub(crate) fn execute(self) -> Result<(), AppError> {
        let mut reads = self.open_reads()?;
        let pool = worker_pool(self.cores)?;
        let mut outputs = Outputs::default();
        outputs.add(&self.out1)?;
        if let Some(p) = &self.out2 {
            outputs.add(p)?;
        }

        let mut totals_file = self
            .stats
            .as_deref()
            .map(|p| outputs.create(p))
            .transpose()?;
        let mut cycles_file = self
            .cycle_stats
            .as_deref()
            .map(|p| outputs.create(p))
            .transpose()?;
        let enabled = totals_file.is_some() || cycles_file.is_some();
        let Totals {
            stats,
            hits,
            missed,
            ambiguous,
            short,
            umi_contains_n,
            umi_homopolymer,
        } = self.process_batches(&mut reads, &pool, &mut outputs, enabled)?;
        for stream in outputs.streams.drain(..) {
            stream.finish()?;
        }

        let total = hits + missed + ambiguous + short + umi_contains_n + umi_homopolymer;
        if let Some(out) = totals_file.as_mut() {
            writeln!(out, "metric\tvalue")?;
            for (name, value) in [
                ("input_templates", total),
                ("output_templates", hits),
                ("discarded_templates", total - hits),
                ("no_match", missed),
                ("ambiguous", ambiguous),
                ("invalid_length", short),
                ("umi_contains_n", umi_contains_n),
                ("umi_homopolymer", umi_homopolymer),
            ] {
                writeln!(out, "{name}\t{value}")?;
            }
            stats.write_stats(out, !self.umi.is_empty())?;
            out.flush()?;
        }
        if let Some(out) = cycles_file.as_mut() {
            stats.write_cycles(out)?;
            out.flush()?;
        }
        outputs.commit()?;

        // Preserve the original CLI summary for interactive runs without TSV output.
        if !enabled {
            eprintln!(
                "total={total} matched={hits} no_match={missed} ambiguous={ambiguous} invalid_length={short} umi_contains_n={umi_contains_n} umi_homopolymer={umi_homopolymer}"
            );
        }

        Ok(())
    }
}
