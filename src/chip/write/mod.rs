//! FASTQ spot extraction, S4 streaming, partitioning and indexed BGZF output.
// ------------------
// 1. std
// ------------------
use std::{
    collections::{HashMap, HashSet},
    fs,
    path::Path,
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{Chip, ChipType, ResultBox, geometry::Bounds, header, input::Fastqs};
use crate::utils::progress;
pub(crate) mod indexed_bgzf;
pub mod partition;
mod reads;
pub mod s4;

mod sorted;

pub(crate) struct ChipSummary {
    pub counts: HashMap<String, u64>,
    pub lane: String,
    pub width: usize,
    pub bounds: Option<Bounds>,
}

pub(crate) struct ChipWriter<'a> {
    chip: &'a Chip,
    input: &'a Fastqs,
    cores: u32,
    selected: Option<&'a HashSet<String>>,
}
impl<'a> ChipWriter<'a> {
    pub fn new(
        chip: &'a Chip,
        input: &'a Fastqs,
        cores: u32,
        selected: Option<&'a HashSet<String>>,
    ) -> Self {
        Self {
            chip,
            input,
            cores,
            selected,
        }
    }

    pub fn write(&self, dir: &Path) -> ResultBox<ChipSummary> {
        let table = dir.join("barcodes.txt.gz");
        if self.chip.is_s4() {
            match self.stream(&table) {
                Err(e) if e.is::<s4::Unordered>() => {
                    eprintln!("Unordered S4 input. Restarting with partitioned sorting.");
                    fs::remove_file(&table)?;
                }
                result => return result,
            }
        }
        self.write_sorted(&table)
    }
}
