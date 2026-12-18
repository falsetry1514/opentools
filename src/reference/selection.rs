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

fn validate_positions(value: &Value, width: usize) -> ResultBox<()> {
    let parts = match value {
        Value::String(_) => std::slice::from_ref(value),
        Value::Array(parts) if !parts.is_empty() => parts.as_slice(),
        _ => return Err("missing or invalid sample_barcode_pos".into()),
    };
    let mut minimum = 0usize;
    let mut dynamic = false;
    for part in parts {
        let pos = part
            .as_str()
            .ok_or("invalid sample_barcode_pos")?
            .parse::<crate::utils::position::Position>()?;
        dynamic |= pos.length().is_none();
        minimum = minimum
            .checked_add(pos.length().unwrap_or(1))
            .ok_or("barcode length overflow")?;
    }
    if minimum > width || (!dynamic && minimum != width) {
        return Err("sample_barcode_pos length differs from chip barcode length".into());
    }
    Ok(())
}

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
        validate_positions(&matches["sample_barcode_pos"], table.info.barcode_length)?;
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

#[cfg(test)]
mod tests {
    use super::validate_positions;
    use serde_json::json;

    #[test]
    fn report_position_width() {
        assert!(validate_positions(&json!("read1:+:0-8"), 32).is_err());
        assert!(validate_positions(&json!(["read1:+:0-16", "read2:-:0-16"]), 32).is_ok());
        assert!(validate_positions(&json!(["read1:+:0-end", "read2:-:0-16"]), 32).is_ok());
        assert!(validate_positions(&json!(["read1:+:0-end", "bad"]), 32).is_err());
        assert!(validate_positions(&json!([]), 32).is_err());
    }
}
