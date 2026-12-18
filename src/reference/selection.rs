// ------------------
// 1. std
// ------------------
use std::{fs::File, path::Path};

// ------------------
// 2. external crates
// ------------------
use serde_json::Value;

// ------------------
// 3. inner crate
// ------------------
use crate::{chip::table::ChipTable, utils::error::ResultBox};

fn read_json(path: &Path) -> ResultBox<Value> {
    Ok(serde_json::from_reader(std::io::BufReader::new(
        File::open(path)?,
    ))?)
}

pub(super) fn resolve(
    table: &ChipTable,
    chip_id: &str,
    matches: Option<&Path>,
    candidate_id: Option<u64>,
    tile_list: &[String],
) -> ResultBox<(Value, Vec<u32>)> {
    let matches = matches.map(read_json).transpose()?.unwrap_or(Value::Null);
    let ids = if let Some(number) = candidate_id {
        if matches["chip_id"] != chip_id {
            return Err("tile matches belong to a different chip".into());
        }
        let mut candidates = matches["candidates"]
            .as_array()
            .ok_or("missing candidates")?
            .iter()
            .filter(|c| c["candidate_id"] == number);
        let candidate = candidates.next().ok_or("unknown candidate_id")?;
        if number == 0 || candidates.next().is_some() {
            return Err("ambiguous or invalid candidate_id".into());
        }
        serde_json::from_value::<Vec<u32>>(candidate["tiles"].clone())?
    } else {
        table.tile_ids(tile_list)?
    };
    if ids.is_empty() {
        return Err("empty tile selection".into());
    }
    Ok((matches, ids))
}
