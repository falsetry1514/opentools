//! Chip geometry is independent of library barcode extraction.
// ------------------
// 1. std
// ------------------
use std::path::{Path, PathBuf};

// ------------------
// 2. external crates
// ------------------
use serde::Deserialize;

// ------------------
// 3. inner crate
// ------------------
use super::registry::source;
use crate::{chip::ChipType, utils::error::AppError};

fn invalid(reason: impl ToString) -> AppError {
    AppError::InvalidInput(reason.to_string())
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ChipPreset {
    pub name: Option<String>,
    #[serde(rename = "description")]
    _description: Option<String>,
    pub chip: Geometry,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Geometry {
    #[serde(rename = "type")]
    pub platform: ChipType,
    #[serde(skip)]
    pub patterns: Option<crate::chip::geometry::ChipPatterns>,
    pub lane_pattern: Option<String>,
    pub tile_pattern: Option<String>,
    pub offsets: Option<PathBuf>,
    pub scale_factor: Option<f64>,
    pub width_um: Option<f64>,
    pub height_um: Option<f64>,
}

impl ChipPreset {
    pub fn parse(text: &str) -> Result<Self, AppError> {
        let mut config: Self = toml::from_str(text).map_err(invalid)?;
        config.chip.validate()?;
        Ok(config)
    }
    pub fn load(key: &str) -> Result<Geometry, AppError> {
        let mut g = Self::parse(&source(key)?)?.chip;
        if let Some(path) = &mut g.offsets {
            if path.is_relative() {
                let folder = if key.ends_with(".toml") {
                    Path::new(key).parent().unwrap_or(Path::new(".")).to_owned()
                } else {
                    super::registry::installed(key)?
                        .parent()
                        .unwrap()
                        .to_owned()
                };
                *path = folder.join(&*path);
            }
        }
        Ok(g)
    }
}

impl Geometry {
    fn validate(&mut self) -> Result<(), AppError> {
        if self.platform == ChipType::Custom {
            self.patterns = Some(
                self.platform
                    .custom_patterns(self.lane_pattern.as_deref(), self.tile_pattern.as_deref())
                    .map_err(invalid)?,
            );
            if self.scale_factor.is_some() {
                return Err(invalid(
                    "Custom uses width_um and height_um, not scale_factor",
                ));
            }
            match (self.width_um, self.height_um) {
                (None, None) => {}
                (Some(w), Some(h)) if w.is_finite() && w > 0. && h.is_finite() && h > 0. => {}
                _ => return Err(invalid("supply positive width_um and height_um together")),
            }
        } else if self.lane_pattern.is_some()
            || self.tile_pattern.is_some()
            || self.width_um.is_some()
            || self.height_um.is_some()
        {
            return Err(invalid("patterns and physical dimensions require Custom"));
        }
        if self.platform == ChipType::GeneMind && self.offsets.is_some() {
            return Err(invalid("offsets require illumina-s4 or custom"));
        }
        if self.scale_factor.is_some_and(|x| !x.is_finite() || x <= 0.) {
            return Err(invalid("scale_factor must be finite and positive"));
        }
        Ok(())
    }

    pub fn physical_size_um(&self) -> Option<(f64, f64)> {
        (self.platform == ChipType::Custom).then(|| {
            (
                self.width_um.unwrap_or(7500.),
                self.height_um.unwrap_or(5500.),
            )
        })
    }
}
