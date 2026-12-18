// ------------------
// 1. std
// ------------------
use std::collections::HashMap;
use std::fs;
use std::path::Path;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
// (none)

pub(crate) type Offsets = HashMap<String, (f64, f64)>;

pub(crate) fn load(path: Option<&Path>) -> Result<Offsets, Box<dyn std::error::Error>> {
    let mut result = Offsets::new();

    let custom;

    let csv = if let Some(file) = path {
        custom = fs::read_to_string(file)?;
        custom.as_str()
    } else {
        include_str!("../../opentools/openst_coordinate_system.csv")
    };

    for line in csv.lines().skip(1) {
        let mut fields = line.split(',');
        let key = fields
            .next()
            .and_then(|id| id.strip_prefix("tile_"))
            .ok_or("expected offset key tile_<label>")?;
        let x: f64 = fields.next().ok_or("missing x_offset")?.parse()?;
        let y: f64 = fields.next().ok_or("missing y_offset")?.parse()?;
        if !x.is_finite() || !y.is_finite() || result.insert(key.to_owned(), (x, y)).is_some() {
            return Err(format!("invalid offset for {key}").into());
        }
    }

    Ok(result)
}
