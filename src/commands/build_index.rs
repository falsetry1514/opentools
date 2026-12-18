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
use crate::argparse::build_index::BuildIndexArgs;
use crate::barcode::correct::{WhitelistN, read_collection};
use crate::index::barcode::IndexPlan;
use crate::utils::error::AppError;

pub struct InitBuildIndexArgs {
    whitelist: String,
    output: PathBuf,
    prefix_len: Option<usize>,
    whitelist_n: WhitelistN,
}

impl BuildIndexArgs {
    pub fn init(self) -> Result<InitBuildIndexArgs, AppError> {
        if self.output.try_exists()? || self.output.is_symlink() {
            return Err(AppError::InvalidInput("index output already exists".into()));
        }
        let whitelist_n = crate::preset::Preset::load(self.preset.as_deref())?
            .correction
            .whitelist_n;
        Ok(InitBuildIndexArgs {
            whitelist: self.whitelist,
            output: self.output,
            prefix_len: self.prefix_len,
            whitelist_n,
        })
    }
}

impl InitBuildIndexArgs {
    pub fn run(self) -> Result<(), AppError> {
        let collection = read_collection(&self.whitelist)?;
        let plan = IndexPlan::new(collection, self.prefix_len, self.whitelist_n)?;
        let index = plan.build();
        index.save(&self.output)?;
        eprintln!(
            "[build-index] {} unique barcodes, {} bp, layout {} -> {}",
            index.len(),
            index.l(),
            index.layout(),
            self.output.display()
        );
        Ok(())
    }
}
