//! Validate either schema and resolve CSV paths before relocation.
// ------------------
// 1. std
// ------------------
use std::path::{Path, PathBuf};

// ------------------
// 2. external crates
// ------------------
use toml::{Table, Value};

// ------------------
// 3. inner crate
// ------------------
use super::{
    Preset,
    chip::ChipPreset,
    invalid,
    registry::{builtin, installed, source},
};
use crate::utils::error::AppError;

type Result<T> = std::result::Result<T, AppError>;

pub(crate) struct Document {
    pub(crate) kind: &'static str,
    pub(crate) name: Option<String>,
    pub(crate) description: String,
    pub(crate) text: String,
}

impl Document {
    pub(crate) fn parse(text: String, base: Option<&Path>) -> Result<Self> {
        let mut t: Table = toml::from_str(&text).map_err(invalid)?;
        let mut text = text;
        let (kind, name) = if t.get("chip").and_then(|v| v.get("type")).is_some() {
            let p = ChipPreset::parse(&text)?;
            if let (Some(dir), Some(path)) = (base, p.chip.offsets) {
                let path = dir.join(path).canonicalize()?;
                crate::chip::offsets::load(Some(&path)).map_err(invalid)?;
                t["chip"]["offsets"] = Value::String(
                    path.to_str()
                        .ok_or_else(|| invalid("invalid offset path"))?
                        .into(),
                );
                text = toml::to_string_pretty(&t).map_err(invalid)?;
            }
            ("chip", p.name)
        } else {
            if !["chip", "sample", "correction"]
                .iter()
                .any(|k| t.contains_key(*k))
            {
                return Err(invalid("missing library settings"));
            }
            ("library", Preset::parse(&text)?.name)
        };
        if let Some(n) = &name {
            super::check_name(n)?;
        }
        let description = t
            .get("description")
            .and_then(Value::as_str)
            .unwrap_or("")
            .to_owned();
        Ok(Self {
            kind,
            name,
            description,
            text,
        })
    }
    pub(crate) fn load(key: &str) -> Result<Self> {
        let text = source(key)?;
        let path = if key.ends_with(".toml") {
            PathBuf::from(key)
        } else if builtin(key).is_some() {
            PathBuf::new()
        } else {
            installed(key)?
        };
        Self::parse(text, path.parent())
    }
}
