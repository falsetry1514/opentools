// ------------------
// 1. std
// ------------------
use std::path::Path;

// ------------------
// 2. external crates
// ------------------
use toml::{Table, Value};

// ------------------
// 3. inner crate
// ------------------
use super::{Document, Result, invalid};
use crate::{
    argparse::preset::{Add, Identity},
    preset::registry::user_name,
};

fn base(id: Identity, kind: &str) -> Result<Table> {
    user_name(&id.name)?;
    let mut t = if let Some(key) = id.from {
        let parent = Document::load(&key)?;
        if parent.kind != kind {
            return Err(invalid("incompatible parent preset type"));
        }
        toml::from_str::<Table>(&parent.text).map_err(invalid)?
    } else {
        Table::new()
    };
    t.insert("name".into(), Value::String(id.name));
    if let Some(v) = id.description {
        t.insert("description".into(), Value::String(v));
    }
    Ok(t)
}

fn set(t: &mut Table, section: &str, key: &str, value: impl Into<Value>) {
    t.entry(section)
        .or_insert_with(|| Value::Table(Table::new()))
        .as_table_mut()
        .unwrap()
        .insert(key.into(), value.into());
}

pub(super) fn create(add: Add) -> Result<Document> {
    let (kind, t) = match add {
        Add::Chip(a) => {
            let mut t = base(a.id, "chip")?;
            for (k, v) in [
                ("type", a.platform),
                ("lane_pattern", a.lane_pattern),
                ("tile_pattern", a.tile_pattern),
                ("offsets", a.offsets),
            ] {
                if let Some(v) = v {
                    set(&mut t, "chip", k, v)
                }
            }
            for (k, v) in [
                ("scale_factor", a.scale_factor),
                ("width_um", a.width_um),
                ("height_um", a.height_um),
            ] {
                if let Some(v) = v {
                    set(&mut t, "chip", k, v)
                }
            }
            ("chip", t)
        }
        Add::Library(a) => {
            let mut t = base(a.id, "library")?;
            if !a.chip_barcode.is_empty() {
                set(
                    &mut t,
                    "chip",
                    "barcode",
                    Value::Array(a.chip_barcode.into_iter().map(Value::String).collect()),
                )
            }
            for (k, v) in [("barcode", a.barcode), ("umi", a.umi)] {
                if !v.is_empty() {
                    set(
                        &mut t,
                        "sample",
                        k,
                        Value::Array(v.into_iter().map(Value::String).collect()),
                    )
                }
            }
            for (k, v) in [("seq1", a.seq1), ("seq2", a.seq2)] {
                if let Some(v) = v {
                    set(&mut t, "sample", k, v)
                }
            }
            for (k, v) in [
                ("algorithm", a.algorithm),
                ("query_n", a.query_n),
                ("whitelist_n", a.whitelist_n),
                ("ambiguous", a.ambiguous),
            ] {
                if let Some(v) = v {
                    set(&mut t, "correction", k, v)
                }
            }
            ("library", t)
        }
    };
    let doc = Document::parse(
        toml::to_string_pretty(&t).map_err(invalid)?,
        Some(Path::new(".")),
    )?;
    if doc.kind != kind {
        return Err(invalid("wrong preset type"));
    }
    Ok(doc)
}
