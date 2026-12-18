// ------------------
// 1. std
// ------------------
use std::time::Instant;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::{
    argparse::correctbarcode::CorrectBarcodeArgs,
    barcode::correct::CorrectionBatch,
    io::output::Outputs,
    preset::registry::protect_preset,
    utils::{cores::resolve_cores, error::AppError},
};

pub struct InitCorrectBarcodeArgs(CorrectionBatch, Outputs);
impl CorrectBarcodeArgs {
    pub fn init(self) -> Result<InitCorrectBarcodeArgs, AppError> {
        if self.cores == Some(0) {
            return Err(AppError::InvalidInput("--cores must be positive".into()));
        }
        let mut files = Outputs::new(self.force);
        files.protect(&self.index);
        if let Some(input) = self.input.as_deref().filter(|p| *p != "-") {
            files.protect(input);
        }
        protect_preset(&mut files, self.preset.as_deref())?;
        files.check_all(
            [
                self.output.as_deref().filter(|p| *p != "-"),
                self.stats_out.as_deref(),
            ]
            .into_iter()
            .flatten(),
        )?;
        let preset = crate::preset::Preset::load(self.preset.as_deref())?;
        let start = Instant::now();
        let (index, rules) = preset.correction.load_index(&self.index)?;
        Ok(InitCorrectBarcodeArgs(
            CorrectionBatch {
                index,
                load_elapsed: start.elapsed(),
                input: self.input.unwrap_or_else(|| "-".into()),
                output: self.output.unwrap_or_else(|| "-".into()),
                rules,
                cores: resolve_cores(self.cores),
                no_header: self.no_header,
                stats_out: self.stats_out,
                quiet: self.quiet,
            },
            files,
        ))
    }
}

impl InitCorrectBarcodeArgs {
    pub fn run(self) -> Result<(), AppError> {
        self.0.execute(self.1)
    }
}
