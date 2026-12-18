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
    argparse::build_reference::BuildReferenceArgs,
    chip::table::ChipTable,
    reference::Reference,
    utils::error::{AppError, ResultBox},
};

pub struct InitBuildReferenceArgs {
    reference: Reference,
    output: PathBuf,
    json: bool,
}
impl BuildReferenceArgs {
    pub fn init(self) -> Result<InitBuildReferenceArgs, AppError> {
        self.prepare()
            .map_err(|e| AppError::InvalidInput(e.to_string()))
    }

    fn prepare(self) -> ResultBox<InitBuildReferenceArgs> {
        if self.output.try_exists()? || self.output.is_symlink() {
            return Err("output already exists".into());
        }
        let table = ChipTable::open_for_export(&self.reference)?;
        let reference = Reference::prepare(
            table,
            self.matches.as_deref(),
            self.candidate_id,
            &self.tile_list,
            self.prefix_len,
            self.no_index,
            self.preset.as_deref(),
        )?;
        Ok(InitBuildReferenceArgs {
            reference,
            output: self.output,
            json: self.json,
        })
    }
}
impl InitBuildReferenceArgs {
    pub fn run(self) -> Result<(), AppError> {
        let output = self.output;
        let meta = self.reference.publish(&output).map_err(AppError::command)?;
        if self.json {
            println!("{}", meta);
            return Ok(());
        }
        println!(
            "{}: {} spots, {} barcodes",
            output.display(),
            meta["n_spots"],
            meta["n_barcodes"]
        );
        Ok(())
    }
}
