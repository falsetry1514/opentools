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
use crate::{io::output::Outputs, preset::registry::protect_preset};

pub struct InitBuildIndexArgs {
    files: Outputs,
    whitelist: String,
    output: PathBuf,
    prefix_len: Option<usize>,
    whitelist_n: WhitelistN,
}

impl BuildIndexArgs {
    pub fn init(self) -> Result<InitBuildIndexArgs, AppError> {
        let mut files = Outputs::new(self.force);
        if self.whitelist != "-" {
            files.protect(&self.whitelist);
        }
        protect_preset(&mut files, self.preset.as_deref())?;
        files.check(&self.output)?;
        let whitelist_n = crate::preset::Preset::load(self.preset.as_deref())?
            .correction
            .whitelist_n;
        Ok(InitBuildIndexArgs {
            files,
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
        index.save_with(&self.output, self.files)?;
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
