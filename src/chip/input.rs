// ------------------
// 1. std
// ------------------
use std::{
    collections::HashSet,
    path::{Path, PathBuf},
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{Chip, ChipType, ResultBox, bcl::convert};
use crate::utils::{error::AppError, position::Position};

pub(crate) struct Fastqs {
    pub paths: [Option<PathBuf>; 4],
    pub positions: Vec<Position>,
}

impl Fastqs {
    pub fn size(&self) -> std::io::Result<u64> {
        self.paths
            .iter()
            .flatten()
            .try_fold(0, |n, p| Ok(n + p.metadata()?.len()))
    }
}

pub(crate) enum Input {
    Bcl(PathBuf, Vec<Position>),
    Reads(Fastqs),
}

impl Input {
    pub fn bcl(run: PathBuf, positions: Vec<Position>, chip: &Chip) -> Result<Self, AppError> {
        if chip.platform != ChipType::IlluminaS4
            || !positions.iter().all(Position::is_read1)
            || !run.join("RunInfo.xml").is_file()
        {
            return Err(AppError::InvalidInput(
                "--bcl requires Illumina S4, RunInfo.xml and only read1 positions".into(),
            ));
        }
        Ok(Self::Bcl(run, positions))
    }

    pub fn fastq(paths: [Option<PathBuf>; 4], positions: Vec<Position>) -> Result<Self, AppError> {
        if paths.iter().flatten().any(|p| !p.is_file()) {
            return Err(AppError::InvalidInput(
                "expected a FASTQ file for each source. Use --bcl for a run directory".into(),
            ));
        }
        Ok(Self::Reads(Fastqs { paths, positions }))
    }

    pub fn prepare(self, dest: &Path, selected: Option<&HashSet<String>>) -> ResultBox<Fastqs> {
        match self {
            Self::Reads(reads) => Ok(reads),
            Self::Bcl(run, positions) => Ok(Fastqs {
                paths: [Some(convert(&run, selected, dest)?), None, None, None],
                positions,
            }),
        }
    }
}
