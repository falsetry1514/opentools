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
use crate::{
    argparse::build_tile_index::BuildTileIndexArgs,
    chip::table::ChipTable,
    tile_index,
    utils::{cores::resolve_cores, error::AppError},
};

pub struct InitBuildTileIndexArgs {
    table: ChipTable,
    temp: PathBuf,
    memory: usize,
    threads: usize,
}

impl BuildTileIndexArgs {
    pub fn init(self) -> Result<InitBuildTileIndexArgs, AppError> {
        let invalid = |msg: &str| AppError::InvalidInput(msg.into());
        let temp = self.temp_dir.unwrap_or_else(std::env::temp_dir);
        if !temp.is_dir() {
            return Err(invalid("invalid temporary directory"));
        }
        if self.cores == Some(0) {
            return Err(invalid("cores must be positive"));
        }
        let value = self.memory.trim();
        let memory = value
            .strip_suffix(['G', 'g'])
            .unwrap_or(value)
            .parse::<usize>()
            .ok()
            .and_then(|n| n.checked_mul(1 << 30))
            .filter(|&n| n > 0)
            .ok_or_else(|| invalid("memory must be whole positive GiB, e.g. 8G"))?;
        let table = ChipTable::open(&self.reference).map_err(|e| invalid(&e.to_string()))?;
        tile_index::validate(&table).map_err(|e| invalid(&e.to_string()))?;
        let path = tile_index::path(&table);
        if path.try_exists()? || path.is_symlink() {
            return Err(invalid("tiles.index already exists"));
        }
        Ok(InitBuildTileIndexArgs {
            table,
            temp,
            memory,
            threads: resolve_cores(self.cores),
        })
    }
}

impl InitBuildTileIndexArgs {
    pub fn run(self) -> Result<(), AppError> {
        tile_index::build(&self.table, &self.temp, self.memory, self.threads)
            .map_err(|e| AppError::CommandError(e.to_string()))
    }
}
