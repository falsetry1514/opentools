//! Shared chip.json schema for construction, matching and reference export.

// ------------------
// 1. std
// ------------------
use std::collections::{BTreeMap, BTreeSet};

// ------------------
// 2. external crates
// ------------------
use serde::{Deserialize, Serialize};

// ------------------
// 3. inner crate
// ------------------
use crate::chip::ChipType;

#[derive(Serialize, Deserialize)]
pub struct TileInfo {
    pub name: String,
    pub label: String,
    pub reads: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lane: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dx: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dy: Option<f64>,
}

#[derive(Serialize, Deserialize)]
#[serde(tag = "chip_type")]
pub enum Layout {
    #[serde(rename = "illumina-s4")]
    S4 {
        #[serde(default)]
        lanes: BTreeSet<String>,
        scale_factor: Option<f64>,
    },
    #[serde(rename = "genemind")]
    GeneMind {
        lane_pattern: String,
        tile_pattern: String,
        scale_factor: f64,
    },
    #[serde(rename = "custom")]
    Custom {
        lane_pattern: String,
        tile_pattern: String,
        width_um: f64,
        height_um: f64,
        #[serde(skip_serializing_if = "Option::is_none")]
        bounds: Option<[f64; 4]>,
        #[serde(skip_serializing_if = "Option::is_none")]
        global_bounds: Option<[f64; 4]>,
    },
}

#[derive(Serialize, Deserialize)]
#[serde(untagged)]
pub enum Positions {
    One(String),
    Many(Vec<String>),
}

#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Space {
    Global,
    TileLocal,
}

#[derive(Serialize, Deserialize)]
pub struct ChipManifest {
    pub version: u8,
    pub chip_id: String,
    pub columns: Vec<String>,
    pub spot_id_encoding: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tile_encoding: Option<String>,
    pub coordinate_space: Option<Space>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub raw_coordinate_space: Option<Space>,
    #[serde(default)]
    pub offset_file: String,
    pub barcode_pos: Option<Positions>,
    pub barcode_length: usize,
    pub lane: Option<String>,
    pub tiles: BTreeMap<String, TileInfo>,
    #[serde(default)]
    pub n_tiles: usize,
    #[serde(default)]
    pub n_spots: u64,
    #[serde(flatten)]
    pub layout: Layout,
}
impl ChipManifest {
    pub(crate) const VERSION: u8 = 4;
    pub(crate) const COLUMNS: [&'static str; 4] = ["tile_id", "x_raw", "y_raw", "barcode"];

    pub fn chip_type(&self) -> ChipType {
        match self.layout {
            Layout::S4 { .. } => ChipType::IlluminaS4,
            Layout::GeneMind { .. } => ChipType::GeneMind,
            Layout::Custom { .. } => ChipType::Custom,
        }
    }

    pub fn scale_factor(&self) -> Option<f64> {
        match self.layout {
            Layout::S4 { scale_factor, .. } => scale_factor,
            Layout::GeneMind { scale_factor, .. } => Some(scale_factor),
            _ => None,
        }
    }

    pub fn physical_size_um(&self) -> Option<(f64, f64)> {
        match self.layout {
            Layout::Custom {
                width_um,
                height_um,
                ..
            } => Some((width_um, height_um)),
            _ => None,
        }
    }

    pub fn patterns(&self) -> Option<(&str, &str)> {
        match &self.layout {
            Layout::Custom {
                lane_pattern,
                tile_pattern,
                ..
            }
            | Layout::GeneMind {
                lane_pattern,
                tile_pattern,
                ..
            } => Some((lane_pattern, tile_pattern)),
            _ => None,
        }
    }

    pub fn is_local(&self) -> bool {
        self.coordinate_space == Some(Space::TileLocal)
    }

    pub fn bounds(&self, global: bool) -> Option<[f64; 4]> {
        match self.layout {
            Layout::Custom {
                bounds,
                global_bounds,
                ..
            } => {
                if global {
                    global_bounds
                } else {
                    bounds
                }
            }
            _ => None,
        }
    }
}
