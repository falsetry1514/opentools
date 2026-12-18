// ------------------
// 1. std
// ------------------
use std::{collections::HashSet, path::PathBuf};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::{
    argparse::build_chip::BuildChipArgs,
    chip::{Chip, ResultBox, input::Input, manifest::ChipManifest, write::ChipWriter},
    io::staging::Staging,
    preset::{Preset, chip::ChipPreset},
    utils::{cores::resolve_cores, error::AppError},
};

pub struct InitBuildChipArgs {
    input: Input,
    output: PathBuf,
    chip: Chip,
    cores: u32,
    selected: Option<HashSet<String>>,
}

impl BuildChipArgs {
    pub fn init(self) -> Result<InitBuildChipArgs, AppError> {
        let invalid = |msg: &str| AppError::InvalidInput(msg.to_owned());
        if self.output.try_exists()? || self.output.is_symlink() {
            return Err(invalid("chip output already exists"));
        }
        if self.cores == Some(0) {
            return Err(invalid("--cores must be positive"));
        }
        let chip = Chip::from_preset(ChipPreset::load(&self.chip_preset)?)
            .map_err(|e| invalid(&e.to_string()))?;
        let selected = self
            .tile_list
            .map(|ids| {
                ids.iter()
                    .map(|id| chip.normalize_tile_id(id))
                    .collect::<Result<HashSet<_>, _>>()
            })
            .transpose()
            .map_err(AppError::InvalidInput)?;
        let positions = Preset::load(self.preset.as_deref())?.chip_positions()?;
        let input = if let Some(run) = self.bcl {
            Input::bcl(run, positions, &chip)?
        } else {
            Input::fastq(self.fastq.paths(&positions)?, positions)?
        };
        Ok(InitBuildChipArgs {
            input,
            selected,
            output: self.output,
            chip,
            cores: resolve_cores(self.cores) as u32,
        })
    }
}

impl InitBuildChipArgs {
    pub fn run(self) -> Result<(), AppError> {
        (|| -> ResultBox<()> {
            let stage = Staging::new(&self.output, ".build-chip-")?;
            let reads = self.input.prepare(stage.path(), self.selected.as_ref())?;
            let summary = ChipWriter::new(&self.chip, &reads, self.cores, self.selected.as_ref())
                .write(stage.path())?;
            let manifest = ChipManifest::new(
                &uuid::Uuid::new_v4().simple().to_string(),
                &self.chip,
                &reads.positions,
                summary,
            )?;
            manifest.save(stage.path())?;
            stage.publish(&self.output)?;
            println!(
                "{}: {} spots across {} tiles",
                self.output.display(),
                manifest.n_spots,
                manifest.n_tiles
            );
            Ok(())
        })()
        .map_err(|e| AppError::CommandError(e.to_string()))
    }
}
