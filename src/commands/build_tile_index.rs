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
    index::tile as tile_index,
    io::output::Outputs,
    utils::{cores::resolve_cores, error::AppError},
};

pub struct InitBuildTileIndexArgs {
    files: Outputs,
    table: ChipTable,
    temp: Option<PathBuf>,
    memory: usize,
    threads: usize,
}

impl BuildTileIndexArgs {
    pub fn init(self) -> Result<InitBuildTileIndexArgs, AppError> {
        let invalid = |msg: &str| AppError::InvalidInput(msg.into());
        let temp = self.temp_dir;
        if temp.as_ref().is_some_and(|p| !p.is_dir()) {
            return Err(invalid("invalid temporary directory"));
        }
        if self.cores == Some(0) {
            return Err(invalid("cores must be positive"));
        }
        let value = self.memory.trim();
        let memory = if value == "auto" {
            crate::utils::resources::auto_sort_budget()
        } else {
            value
                .strip_suffix(['G', 'g'])
                .unwrap_or(value)
                .parse::<usize>()
                .ok()
                .and_then(|n| n.checked_mul(1 << 30))
                .filter(|&n| n > 0)
                .ok_or_else(|| invalid("memory must be auto or whole positive GiB, e.g. 8G"))?
        };
        let table = ChipTable::open(&self.reference).map_err(|e| invalid(&e.to_string()))?;
        tile_index::validate(&table).map_err(|e| invalid(&e.to_string()))?;
        let path = tile_index::path(&table);
        let mut files = Outputs::new(self.force);
        files.protect_inputs(table.input_paths());
        files.check(&path)?;
        Ok(InitBuildTileIndexArgs {
            files,
            table,
            temp,
            memory,
            threads: resolve_cores(self.cores),
        })
    }
}

impl InitBuildTileIndexArgs {
    pub fn run(self) -> Result<(), AppError> {
        tile_index::build(
            &self.table,
            self.temp.as_deref(),
            self.memory,
            self.threads,
            self.files,
        )
        .map_err(|e| AppError::CommandError(e.to_string()))
    }
}
