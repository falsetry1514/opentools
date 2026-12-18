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
    utils::{cores::resolve_cores, error::AppError},
};

pub struct InitCorrectBarcodeArgs(CorrectionBatch);
impl CorrectBarcodeArgs {
    pub fn init(self) -> Result<InitCorrectBarcodeArgs, AppError> {
        if self.cores == Some(0) {
            return Err(AppError::InvalidInput("--cores must be positive".into()));
        }
        let output = self
            .output
            .as_deref()
            .filter(|p| *p != "-")
            .map(new_destination)
            .transpose()?;
        let stats = self.stats_out.as_deref().map(new_destination).transpose()?;
        if output.is_some() && output == stats {
            return Err(AppError::InvalidInput(
                "--output and --stats-out must be distinct".into(),
            ));
        }
        let preset = crate::preset::Preset::load(self.preset.as_deref())?;
        let start = Instant::now();
        let (index, rules) = preset.correction.load_index(&self.index)?;
        Ok(InitCorrectBarcodeArgs(CorrectionBatch {
            index,
            load_elapsed: start.elapsed(),
            input: self.input.unwrap_or_else(|| "-".into()),
            output: self.output.unwrap_or_else(|| "-".into()),
            rules,
            cores: resolve_cores(self.cores),
            no_header: self.no_header,
            stats_out: self.stats_out,
            quiet: self.quiet,
        }))
    }
}

impl InitCorrectBarcodeArgs {
    pub fn run(self) -> Result<(), AppError> {
        self.0.execute()
    }
}
fn new_destination(path: &str) -> Result<std::path::PathBuf, AppError> {
    let path = std::path::Path::new(path);
    if path.try_exists()? || path.is_symlink() {
        return Err(AppError::InvalidInput(format!(
            "output already exists: {}",
            path.display()
        )));
    }
    let name = path
        .file_name()
        .ok_or_else(|| AppError::InvalidInput("invalid output path".into()))?;
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(std::path::Path::new("."));
    Ok(parent.canonicalize()?.join(name))
}
