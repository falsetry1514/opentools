//! Shared tile parsing for chip construction, search and export.

// ------------------
// 1. std
// ------------------
use std::sync::LazyLock;

// ------------------
// 2. external crates
// ------------------
use regex::Regex;
use serde::Serialize;

// ------------------
// 3. inner crate
// ------------------
use super::ChipType;
use crate::utils::tile_ids::is_valid_tile_id;

/// Whole-chip XY extent in the coordinate space used for physical size fitting.
pub(crate) struct Bounds(pub [f64; 4]);

impl Bounds {
    pub(crate) fn empty() -> Self {
        Self([
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ])
    }

    pub(crate) fn include(&mut self, x: f64, y: f64) {
        let [xmin, ymin, xmax, ymax] = self.0;
        self.0 = [xmin.min(x), ymin.min(y), xmax.max(x), ymax.max(y)];
    }
}

impl ChipType {
    pub(crate) fn normalize_tile_id(self, value: &str) -> Result<String, String> {
        if self != Self::IlluminaS4 {
            return Err("--tile-list in build-chip requires Illumina S4".into());
        }
        let value = value.trim();
        let (lane, tile) = match value.split_once('_') {
            Some(pair) => pair,
            None if value.len() == 5 && value.bytes().all(|b| b.is_ascii_digit()) => {
                value.split_at(1)
            }
            None => {
                return Err(format!(
                    "invalid tile id '{value}', expected e.g. 3_2604 or 32604"
                ));
            }
        };

        if !matches!(lane, "1" | "2" | "3" | "4") {
            return Err(format!(
                "invalid lane '{lane}' in tile id '{value}' (expected 1-4)"
            ));
        }
        if tile.len() != 4 || !tile.chars().all(|c| c.is_ascii_digit()) {
            return Err(format!("invalid tile number '{tile}' in tile id '{value}'"));
        }

        let numeric = format!("{lane}{tile}");
        is_valid_tile_id(&numeric)?;
        Ok(numeric)
    }

    /// Raw units per micrometer on both GeneMind axes, including G-series chips.
    pub const GENEMIND_SCALE_FACTOR: f64 = 3.7;

    pub(crate) fn default_scale_factor(self) -> Option<f64> {
        match self {
            Self::IlluminaS4 => Some(26.5),
            Self::GeneMind => Some(Self::GENEMIND_SCALE_FACTOR),
            Self::Custom => None,
        }
    }

    pub(crate) fn fit_physical_size_um(
        self,
        bounds: [f64; 4],
        width: f64,
        height: f64,
    ) -> Result<[f64; 2], String> {
        if self != Self::Custom {
            return Err("only Custom chips support physical size fitting".into());
        }
        let [xmin, ymin, xmax, ymax] = bounds;
        let sx = (xmax - xmin) / width;
        let sy = (ymax - ymin) / height;
        if ![sx, sy].iter().all(|v| v.is_finite() && *v > 0.) {
            return Err("cannot fit physical size to a zero-span or invalid axis".into());
        }
        Ok([sx, sy])
    }

    /// Custom has no implicit lane or tile format.
    pub fn patterns(self) -> Option<&'static ChipPatterns> {
        static S4: LazyLock<ChipPatterns> = LazyLock::new(|| {
            ChipPatterns::compile(ChipType::IlluminaS4, "[1-4]", "[1-4]?[12][1-6][0-9]{2}")
                .expect("valid S4 patterns")
        });
        static GENEMIND: LazyLock<ChipPatterns> = LazyLock::new(|| {
            ChipPatterns::compile(
                ChipType::GeneMind,
                "L(?P<lane>[0-9]+)",
                "R(?P<row>[0-9]{3})C(?P<col>[0-9]{3})",
            )
            .expect("valid GeneMind patterns")
        });
        match self {
            Self::IlluminaS4 => Some(&S4),
            Self::GeneMind => Some(&GENEMIND),
            Self::Custom => None,
        }
    }

    pub fn lane_pattern(self) -> Option<&'static str> {
        self.patterns().map(|p| p.lane_pattern.as_str())
    }

    pub fn tile_pattern(self) -> Option<&'static str> {
        self.patterns().map(|p| p.tile_pattern.as_str())
    }

    pub fn custom_patterns(
        self,
        lane: Option<&str>,
        tile: Option<&str>,
    ) -> Result<ChipPatterns, String> {
        if self != Self::Custom {
            return Err("custom patterns require type = custom".into());
        }
        match (lane, tile) {
            (Some(lane), Some(tile)) if !lane.trim().is_empty() && !tile.trim().is_empty() => {
                ChipPatterns::compile(self, lane, tile)
            }
            _ => Err("Custom requires both lane_pattern and tile_pattern".into()),
        }
    }

    pub fn parse_tile(self, label: &str, lane: &str) -> Result<Tile, String> {
        self.patterns()
            .ok_or("Custom requires explicit lane and tile patterns")?
            .parse_tile(label, lane)
    }
}

#[derive(Clone)]
pub struct ChipPatterns {
    pub(super) chip: ChipType,
    pub lane_pattern: String,
    pub tile_pattern: String,
    lane: Regex,
    tile: Regex,
}

impl ChipPatterns {
    fn compile(chip: ChipType, lane_pattern: &str, tile_pattern: &str) -> Result<Self, String> {
        let compile = |p: &str| Regex::new(&format!("^(?:{p})$")).map_err(|e| e.to_string());
        let tile = compile(tile_pattern)?;

        if chip != ChipType::IlluminaS4 {
            for name in ["row", "col"] {
                if !tile.capture_names().flatten().any(|n| n == name) {
                    return Err(format!("missing capture group {name}"));
                }
            }
        }

        Ok(Self {
            chip,
            lane: compile(lane_pattern)?,
            tile,
            lane_pattern: lane_pattern.into(),
            tile_pattern: tile_pattern.into(),
        })
    }

    fn row_col_id(&self, lane: &str, label: &str) -> Result<u32, String> {
        if !lane.is_empty() && !self.lane.is_match(lane) {
            return Err(format!("invalid lane {lane}"));
        }

        let groups = self
            .tile
            .captures(label)
            .ok_or_else(|| format!("invalid tile {label}"))?;

        let axis = |name: &str| {
            groups
                .name(name)
                .and_then(|v| v.as_str().parse::<u32>().ok())
                .filter(|v| *v <= 999)
                .ok_or_else(|| format!("invalid {name} in {label}"))
        };

        Ok(axis("row")? * 1000 + axis("col")?)
    }
}

#[derive(Clone, Serialize, Debug)]
pub struct Tile {
    pub id: String,
    pub row: u32,
    pub col: u32,
    pub tile_id: u32,
    pub lane: Option<u32>,
    pub surface: Option<u32>,
}

impl ChipPatterns {
    pub(crate) fn tile_id(&self, lane: &str, label: &str) -> Result<u32, String> {
        match self.chip {
            ChipType::GeneMind | ChipType::Custom => self.row_col_id(lane, label),
            ChipType::IlluminaS4 => {
                let key = if label.len() == 4 {
                    format!("{lane}{label}")
                } else {
                    label.to_owned()
                };

                if (!lane.is_empty() && !self.lane.is_match(lane))
                    || !self.tile.is_match(label)
                    || key.len() != 5
                    || !key.starts_with(lane)
                {
                    return Err(format!("inconsistent S4 tile {key}"));
                }

                is_valid_tile_id(&key).map(|id| id as u32)
            }
        }
    }

    pub fn parse_tile(&self, label: &str, lane: &str) -> Result<Tile, String> {
        let id = self.tile_id(lane, label)?;

        Ok(match self.chip {
            ChipType::GeneMind | ChipType::Custom => Tile {
                id: label.into(),
                row: id / 1000,
                col: id % 1000,
                tile_id: id,
                lane: None,
                surface: None,
            },
            ChipType::IlluminaS4 => Tile {
                id: id.to_string(),
                row: id % 100,
                col: id / 100 % 10,
                tile_id: id,
                lane: Some(id / 10000),
                surface: Some(id / 1000 % 10),
            },
        })
    }
}

impl Tile {
    pub fn group(&self) -> (Option<u32>, Option<u32>) {
        (self.lane, self.surface)
    }
}
