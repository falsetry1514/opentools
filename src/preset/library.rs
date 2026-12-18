// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
use serde::Deserialize;

// ------------------
// 3. inner crate
// ------------------
use super::{check_name, invalid, registry::source};
use crate::{
    barcode::correct::{Algorithm, AmbiguousPolicy, BarcodeIndex, QueryN, Rules, WhitelistN},
    utils::{error::AppError, position::Position},
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Preset {
    pub(super) name: Option<String>,
    #[serde(rename = "description")]
    _description: Option<String>,
    chip: Option<ChipLayout>,
    sample: Option<Sample>,
    #[serde(default)]
    pub correction: Correction,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ChipLayout {
    barcode: ChipBarcode,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum ChipBarcode {
    One(Position),
    Many(Vec<Position>),
}

impl ChipBarcode {
    fn positions(&self) -> &[Position] {
        match self {
            Self::One(p) => std::slice::from_ref(p),
            Self::Many(v) => v,
        }
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Sample {
    pub barcode: Vec<Position>,
    #[serde(default)]
    pub umi: Vec<Position>,
    pub seq1: Option<Position>,
    pub seq2: Option<Position>,
}

#[derive(Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub(crate) struct Correction {
    pub whitelist_n: WhitelistN,
    query_n: Option<QueryN>,
    algorithm: Algorithm,
    ambiguous: Option<AmbiguousPolicy>,
}

impl Correction {
    pub(crate) fn load_index(
        &self,
        path: &std::path::Path,
    ) -> Result<(BarcodeIndex, Rules), AppError> {
        let index = BarcodeIndex::load(path)?;
        let rules = self.rules(&index)?;
        Ok((index, rules))
    }

    pub fn rules(&self, index: &BarcodeIndex) -> Result<Rules, AppError> {
        index.rules(
            self.algorithm,
            self.query_n,
            self.ambiguous.unwrap_or(AmbiguousPolicy::PreferConcrete),
        )
    }
}

impl Preset {
    pub(super) fn parse(text: &str) -> Result<Self, AppError> {
        let preset: Self = toml::from_str(text).map_err(invalid)?;
        if let Some(name) = &preset.name {
            check_name(name)?;
        }
        if preset.sample.as_ref().is_some_and(|s| s.barcode.is_empty()) {
            return Err(invalid("sample.barcode cannot be empty"));
        }
        if preset.correction.algorithm == Algorithm::Edit
            && preset.correction.whitelist_n == WhitelistN::Allow
        {
            return Err(invalid("edit conflicts with whitelist_n = allow"));
        }
        if let Some(layout) = &preset.chip {
            let positions = layout.barcode.positions();
            let fixed = positions
                .iter()
                .map(Position::length)
                .sum::<Option<usize>>();
            if positions.is_empty()
                || positions.len() > 64
                || fixed.is_some_and(|n| !(2..=64).contains(&n))
            {
                return Err(invalid("expected a chip barcode of 2 to 64 bases"));
            }
        }
        Ok(preset)
    }

    pub fn load(key: Option<&str>) -> Result<Self, AppError> {
        Self::parse(&source(key.unwrap_or("openst32bc"))?)
    }

    pub fn sample_layout(&self) -> Result<&Sample, AppError> {
        self.sample
            .as_ref()
            .ok_or_else(|| invalid("preset requires [sample] barcode"))
    }

    pub fn chip_positions(&self) -> Result<Vec<Position>, AppError> {
        self.chip
            .as_ref()
            .map(|c| c.barcode.positions().to_vec())
            .ok_or_else(|| invalid("preset requires [chip] barcode"))
    }
}

#[cfg(test)]
mod tests {
    use super::Preset;

    #[test]
    fn openst_layouts_come_from_bundled_presets() {
        for (name, start, end) in [("openst32bc", 0, 32), ("openst28bc", 2, 30)] {
            let p = Preset::load(Some(name)).unwrap();
            assert_eq!(
                p.chip_positions().unwrap()[0].to_string(),
                format!("read1:-:{start}-{end}")
            );
            assert_eq!(
                p.sample_layout().unwrap().barcode[0].to_string(),
                format!("read1:+:{start}-{end}")
            );
        }
    }

    #[test]
    fn custom_layout_requires_an_explicit_chip_barcode() {
        assert!(
            Preset::parse("[correction]")
                .unwrap()
                .chip_positions()
                .is_err()
        );
        assert!(Preset::parse("[chip]\nbarcode=[]").is_err());
        let p = Preset::parse("[chip]\nbarcode=['read2:+:0-3','read1:-:1-end']").unwrap();
        let positions = p.chip_positions().unwrap();
        assert_eq!(positions[0].to_string(), "read2:+:0-3");
        assert_eq!(positions[1].to_string(), "read1:-:1-end");
    }
}
