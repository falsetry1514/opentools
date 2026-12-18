//! Native kernels for the three-stage chip workflow.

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
use crate::preset::chip::Geometry;
pub use crate::utils::position::barcode_slice;
use geometry::{ChipPatterns, Tile};
use manifest::ChipManifest;
pub(crate) mod calibration;
pub(crate) mod table;
use offsets::Offsets;

pub(crate) mod input;
mod platform;
pub use platform::ChipType;

mod bcl;
pub mod geometry;
pub mod header;
pub mod manifest;
pub(crate) mod offsets;
pub mod protocol;
pub mod spot_id;

pub(crate) mod write;
// Preserve public Rust imports used by the bindings and external callers.
pub use write::{partition, s4};

pub(crate) use crate::utils::error::ResultBox;

/// Resolved chip geometry shared by construction, matching and reference export.
pub struct Chip {
    pub platform: ChipType,
    pub patterns: ChipPatterns,
    pub offsets: Option<Offsets>,
    pub offset_file: Option<PathBuf>,
    pub physical_size_um: Option<(f64, f64)>,
    pub scale_factor: Option<f64>,
}

impl Chip {
    pub(crate) fn from_preset(g: Geometry) -> ResultBox<Self> {
        let platform = g.platform;
        let physical_size_um = g.physical_size_um();
        let patterns = g
            .patterns
            .or_else(|| platform.patterns().cloned())
            .ok_or("missing chip patterns")?;
        let offsets = match (platform, g.offsets.as_deref()) {
            (ChipType::IlluminaS4, file) => Some(offsets::load(file)?),
            (_, Some(file)) => Some(offsets::load(Some(file))?),
            _ => None,
        };
        Ok(Self {
            platform,
            patterns,
            offsets,
            offset_file: g.offsets,
            physical_size_um,
            scale_factor: g.scale_factor.or_else(|| platform.default_scale_factor()),
        })
    }

    fn from_manifest(info: &ChipManifest) -> ResultBox<Self> {
        let platform = info.chip_type();
        Ok(Self {
            platform,
            patterns: Self::resolve_patterns(info)?,
            physical_size_um: info.physical_size_um(),
            scale_factor: info
                .scale_factor()
                .or_else(|| platform.default_scale_factor()),
            offsets: None,
            offset_file: None,
        })
    }
    fn resolve_patterns(info: &ChipManifest) -> ResultBox<ChipPatterns> {
        let chip = info.chip_type();
        if let Some((lane, tile)) = info.patterns() {
            if chip == ChipType::Custom {
                return Ok(chip.custom_patterns(Some(lane), Some(tile))?);
            }
            let rules = chip.patterns().ok_or("missing built-in patterns")?;
            if lane != rules.lane_pattern || tile != rules.tile_pattern {
                return Err("nonstandard GeneMind patterns require rebuilding as Custom".into());
            }
        }
        Ok(chip.patterns().ok_or("missing built-in patterns")?.clone())
    }
    pub fn is_s4(&self) -> bool {
        self.platform == ChipType::IlluminaS4
    }

    pub fn parse_tile(&self, label: &str, lane: &str) -> Result<Tile, String> {
        self.patterns.parse_tile(label, lane)
    }

    pub(crate) fn normalize_tile_id(&self, label: &str) -> Result<String, String> {
        self.platform.normalize_tile_id(label)
    }

    pub(crate) fn tile_offset(&self, name: &str) -> ResultBox<Option<(f64, f64)>> {
        self.offsets
            .as_ref()
            .map(|map| {
                map.get(name)
                    .copied()
                    .ok_or_else(|| format!("missing offset for tile {name}").into())
            })
            .transpose()
    }
}
