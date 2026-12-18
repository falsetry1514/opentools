//! Decode a run once per pass. Streaming and partitioned writers consume identical spots.

// ------------------
// 1. std
// ------------------
use std::collections::HashSet;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{
    ChipType,
    header::{Address, RunIdentity},
};
use crate::chip::{geometry::ChipPatterns, input::Fastqs};
use crate::{barcode::iter::BarcodesIter, sequence::assemble, utils::fastq_iter};

use crate::utils::error::ResultBox;

/// Borrows the FASTQ record and scratch buffers for one callback.
pub(super) struct Spot<'a> {
    pub id: u64,
    pub address: Address<'a>,
    pub barcode: &'a str,
}

/// One reader per run-level FASTQ.
pub(super) struct SpotReader<'a> {
    chip: ChipType,
    rules: Option<&'a ChipPatterns>,
    selected: Option<&'a HashSet<String>>,
    run: RunIdentity,
    count: u64,
    width: usize,
}

impl<'a> SpotReader<'a> {
    pub fn new(
        chip: ChipType,
        rules: Option<&'a ChipPatterns>,
        selected: Option<&'a HashSet<String>>,
    ) -> Self {
        Self {
            chip,
            rules,
            selected,
            run: RunIdentity::default(),
            count: 0,
            width: 0,
        }
    }

    pub fn width(&self) -> usize {
        self.width
    }

    pub fn count(&self) -> u64 {
        self.count
    }

    pub fn read(
        &mut self,
        input: &Fastqs,
        progress: &indicatif::ProgressBar,
        mut emit: impl FnMut(Spot<'_>) -> ResultBox<()>,
    ) -> ResultBox<()> {
        let mut seen = HashSet::<String>::new();
        let mut last_tile = String::new();
        let mut accept = |head: &str, seqs: [Option<&[u8]>; 4]| -> ResultBox<()> {
            let mut key = [0; 5];
            let head = head
                .strip_suffix("/1")
                .or_else(|| head.strip_suffix("/2"))
                .unwrap_or(head);
            let address = self.chip.parse_header(head, &mut self.run, &mut key)?;
            if let Some(rules) = self.rules
                && last_tile != address.key
            {
                if !seen.contains(address.key) {
                    ChipType::validate_tile(rules, address.lane, address.key)?;
                    seen.insert(address.key.to_owned());
                }
                last_tile.clear();
                last_tile.push_str(address.key);
            }
            let id = self.count;
            self.count += 1;
            if self.count % 1_000_000 == 0 && !progress.is_hidden() {
                progress.set_message(format!("{}M reads", self.count / 1_000_000));
            }
            if self.selected.is_some_and(|s| !s.contains(address.key)) {
                return Ok(());
            }
            let mut bases = [0; 64];
            let barcode = assemble(&input.positions, seqs, &mut self.width, &mut bases)
                .map_err(|e| format!("{e} at {head}"))?;
            emit(Spot {
                id,
                address,
                barcode,
            })
        };
        let paths = input.paths.each_ref().map(|p| p.as_deref());
        if paths.iter().flatten().count() == 1 {
            let (idx, path) = paths
                .iter()
                .enumerate()
                .find_map(|(i, p)| p.map(|p| (i, p)))
                .ok_or("missing FASTQ")?;
            let mut reads = BarcodesIter::new(
                fastq_iter::open_with_progress(path, Some(progress))?,
                &input.positions[0],
            );
            while let Some(read) = reads.next_read()? {
                let mut seqs = [None; 4];
                seqs[idx] = Some(read.sequence());
                accept(read.id()?, seqs)?;
            }
        } else {
            let mut reads = fastq_iter::SynchronizedFastqs::with_progress(paths, Some(progress))?;
            while let Some(records) = reads.next_records()? {
                let anchor = records.iter().flatten().next().ok_or("missing FASTQ")?;
                let seqs = records
                    .each_ref()
                    .map(|r| r.as_ref().map(|r| r.seq.as_slice()));
                accept(std::str::from_utf8(fastq_iter::id(&anchor.head))?, seqs)?;
            }
        }
        Ok(())
    }
}
