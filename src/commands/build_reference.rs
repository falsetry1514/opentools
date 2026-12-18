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
    io::output::Outputs,
    preset::registry::protect_preset,
    reference::Reference,
    utils::error::{AppError, ResultBox},
};

pub struct InitBuildReferenceArgs {
    reference: Reference,
    output: PathBuf,
    files: Outputs,
    json: bool,
}
impl BuildReferenceArgs {
    pub fn init(self) -> Result<InitBuildReferenceArgs, AppError> {
        self.prepare()
            .map_err(|e| AppError::InvalidInput(e.to_string()))
    }

    fn prepare(self) -> ResultBox<InitBuildReferenceArgs> {
        let table = ChipTable::open_for_export(&self.reference)?;
        let mut files = Outputs::new(self.force);
        files.protect_inputs(table.input_paths());
        if let Some(path) = &self.matches {
            files.protect(path);
        }
        protect_preset(&mut files, self.preset.as_deref())?;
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
            files,
            json: self.json,
        })
    }
}
impl InitBuildReferenceArgs {
    pub fn run(self) -> Result<(), AppError> {
        let output = self.output;
        let meta = self
            .reference
            .publish(&output, self.files)
            .map_err(AppError::command)?;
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
