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
    io::{output::Outputs, staging::Staging},
    preset::{Preset, chip::ChipPreset, registry::protect_preset},
    utils::{cores::resolve_cores, error::AppError},
};

pub struct InitBuildChipArgs {
    files: Outputs,
    input: Input,
    output: PathBuf,
    chip: Chip,
    cores: u32,
    selected: Option<HashSet<String>>,
}

impl BuildChipArgs {
    pub fn init(self) -> Result<InitBuildChipArgs, AppError> {
        let invalid = |msg: &str| AppError::InvalidInput(msg.to_owned());
        if self.cores == Some(0) {
            return Err(invalid("--cores must be positive"));
        }
        let mut files = Outputs::new(self.force);
        let geometry = ChipPreset::load(&self.chip_preset)?;
        if let Some(offsets) = &geometry.offsets {
            files.protect(offsets);
        }
        protect_preset(&mut files, Some(&self.chip_preset))?;
        protect_preset(&mut files, self.preset.as_deref())?;
        let chip = Chip::from_preset(geometry).map_err(|e| invalid(&e.to_string()))?;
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
            let paths = self.fastq.paths(&positions)?;
            files.protect_inputs(paths.iter().flatten());
            Input::fastq(paths, positions)?
        };
        files.check_all(
            ["barcodes.txt.gz", "barcodes.txt.gz.tbi", "chip.json"]
                .map(|name| self.output.join(name)),
        )?;
        let stats = self.output.join("barcode_stats.tsv");
        if chip.is_s4() {
            files.check(&stats)?;
        } else if self.force && stats.is_file() && ChipManifest::was_s4(&self.output) {
            files.retire(&stats)?;
        }
        if matches!(&input, Input::Bcl(..)) {
            files.check(&self.output.join("bcl-convert.log"))?;
        }
        // A fresh chip_id invalidates the old reverse index, even for identical reads.
        if self.output.is_dir() {
            files.retire(&self.output.join("tiles.index"))?;
        }
        Ok(InitBuildChipArgs {
            files,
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
            let stage = Staging::directory(&self.output, ".build-chip-")?;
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
            stage.publish_files(&self.output, self.files)?;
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
