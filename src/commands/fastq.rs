// ------------------
// 1. std
// ------------------
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::argparse::fastq::FastqArgs;
use crate::utils::{error::AppError, position::Position};

pub(super) fn sources<'a>(
    positions: impl IntoIterator<Item = &'a Position>,
    present: [bool; 4],
) -> ([bool; 4], Option<usize>) {
    let mut used = [false; 4];
    for pos in positions {
        used[pos.source(0, 1, 2, 3)] = true;
    }
    let missing = (0..4).find(|&i| used[i] && !present[i]);
    (used, missing)
}

impl FastqArgs {
    pub(super) fn paths(self, positions: &[Position]) -> Result<[Option<PathBuf>; 4], AppError> {
        let paths = [self.read1, self.read2, self.index1, self.index2];
        let (used, missing) = sources(positions, paths.each_ref().map(Option::is_some));
        let names = ["read1", "read2", "index1", "index2"];
        if let Some(i) = missing {
            let name = names[i];
            return Err(AppError::InvalidInput(format!(
                "missing FASTQ for --{name}"
            )));
        }
        for (i, name) in names.iter().enumerate() {
            if !used[i] && paths[i].is_some() {
                return Err(AppError::InvalidInput(format!("unused FASTQ --{name}")));
            }
        }
        Ok(paths)
    }
}
