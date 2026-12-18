//! Line-delimited JSON transport. Scalar Python API helpers.

// ------------------
// 1. std
// ------------------
use std::io::{self, BufRead, Write};
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use serde::Deserialize;
use serde_json::{Value, json};

// ------------------
// 3. inner crate
// ------------------
use super::ChipType;
use crate::utils::position::Position;

use crate::utils::error::ResultBox;

#[derive(Deserialize)]
#[serde(tag = "op", rename_all = "snake_case")]
enum Request {
    Position {
        text: String,
    },
    Tile {
        label: String,
        lane: Option<String>,
        chip: String,
        lane_pattern: Option<String>,
        tile_pattern: Option<String>,
        offsets: Option<PathBuf>,
        global: bool,
    },
    Offsets {
        path: Option<PathBuf>,
    },
}

fn handle(line: &str) -> ResultBox<Value> {
    match serde_json::from_str(line)? {
        Request::Position { text } => Ok(json!(text.parse::<Position>()?.to_string())),
        Request::Offsets { path } => Ok(json!(super::offsets::load(path.as_deref())?)),
        Request::Tile {
            label,
            lane,
            chip,
            lane_pattern,
            tile_pattern,
            offsets,
            global,
        } => {
            let chip = ChipType::from_name(&chip)?;
            let lane = lane.as_deref().unwrap_or_default();
            let tile = match (chip, lane_pattern.as_deref(), tile_pattern.as_deref()) {
                (ChipType::Custom, lane_regex, tile_regex) => chip
                    .custom_patterns(lane_regex, tile_regex)?
                    .parse_tile(&label, lane)?,
                (_, None, None) => chip.parse_tile(&label, lane)?,
                _ => return Err("custom patterns require type = custom".into()),
            };
            let mut result = json!(tile);
            if !global
                && (chip == ChipType::IlluminaS4 || (chip == ChipType::Custom && offsets.is_some()))
            {
                let map = super::offsets::load(offsets.as_deref())?;
                let (dx, dy) = map
                    .get(&tile.id)
                    .ok_or_else(|| format!("missing offset for tile_{}", tile.id))?;
                result["dx"] = json!(dx);
                result["dy"] = json!(dy);
            }
            Ok(result)
        }
    }
}

pub fn serve() -> ResultBox<()> {
    let mut out = io::stdout().lock();
    for line in io::stdin().lock().lines() {
        let response = match handle(&line?) {
            Ok(value) => json!({"value":value}),
            Err(error) => json!({"error":error.to_string()}),
        };
        writeln!(out, "{response}")?;
        out.flush()?;
    }
    Ok(())
}
