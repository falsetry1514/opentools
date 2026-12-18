//! Resolve built-ins, named user files and legacy flat installations.
// ------------------
// 1. std
// ------------------
use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{document::Document, invalid};
use crate::utils::error::AppError;

type Result<T> = std::result::Result<T, AppError>;

const BUILTINS: [(&str, &str); 4] = [
    (
        "illumina-s4",
        include_str!("../../presets/chip/illumina-s4.toml"),
    ),
    ("genemind", include_str!("../../presets/chip/genemind.toml")),
    (
        "openst32bc",
        include_str!("../../presets/library/openst32bc.toml"),
    ),
    (
        "openst28bc",
        include_str!("../../presets/library/openst28bc.toml"),
    ),
];

pub(crate) fn directory() -> Result<PathBuf> {
    Ok(std::env::home_dir()
        .filter(|p| p.is_absolute())
        .ok_or_else(|| invalid("cannot locate user home directory"))?
        .join(".config/opentools/presets"))
}

pub(crate) fn user_name(name: &str) -> Result<()> {
    super::check_name(name)?;
    if BUILTINS.iter().any(|(n, _)| n.eq_ignore_ascii_case(name)) {
        return Err(invalid("reserved built-in preset name"));
    }
    Ok(())
}

pub(crate) fn lookup(name: &str) -> Result<Option<PathBuf>> {
    user_name(name)?;
    let root = directory()?;
    let mut found = None;
    for dir in ["chip", "library", ""] {
        let p = root.join(dir).join(format!("{name}.toml"));
        if p.try_exists()? {
            if found.is_some() {
                return Err(invalid(format!("duplicate preset: {name}")));
            }
            found = Some(p);
        }
    }
    Ok(found)
}

pub(crate) fn installed(name: &str) -> Result<PathBuf> {
    lookup(name)?.ok_or_else(|| invalid(format!("unknown preset: {name}")))
}

pub(super) fn builtin(key: &str) -> Option<&'static str> {
    BUILTINS.iter().find(|(n, _)| *n == key).map(|(_, s)| *s)
}

pub(crate) fn protect_preset(
    files: &mut crate::io::output::Outputs,
    key: Option<&str>,
) -> Result<()> {
    if let Some(key) = key.filter(|k| builtin(k).is_none()) {
        if key.ends_with(".toml") {
            files.protect(key);
        } else {
            files.protect(installed(key)?);
        }
    }
    Ok(())
}

pub(crate) fn source(key: &str) -> Result<String> {
    if let Some(text) = builtin(key) {
        return Ok(text.to_string());
    }
    let path = if key.ends_with(".toml") {
        PathBuf::from(key)
    } else {
        installed(key)?
    };
    fs::read_to_string(&path).map_err(|e| invalid(format!("{}: {e}", path.display())))
}

pub(crate) fn catalog() -> Result<Vec<(String, Document, bool)>> {
    let mut items = vec![];
    for (name, text) in BUILTINS {
        items.push((name.to_owned(), Document::parse(text.into(), None)?, true))
    }
    let Ok(root) = directory() else {
        return Ok(items);
    };
    for kind in ["chip", "library", ""] {
        let dir = root.join(kind);
        if !dir.try_exists()? {
            continue;
        }
        for entry in fs::read_dir(dir)? {
            let path = entry?.path();
            if path.extension().and_then(|x| x.to_str()) != Some("toml") || !path.is_file() {
                continue;
            }
            let name = path
                .file_stem()
                .unwrap()
                .to_str()
                .ok_or_else(|| invalid("invalid preset filename"))?;
            let doc = Document::parse(source(name)?, None)?;
            if doc.name.as_deref() != Some(name) || (!kind.is_empty() && kind != doc.kind) {
                return Err(invalid(format!("preset name or type mismatch: {name}")));
            }
            items.push((name.to_owned(), doc, false));
        }
    }
    items.sort_by(|a, b| (a.1.kind, &a.0).cmp(&(b.1.kind, &b.0)));
    Ok(items)
}

pub(crate) fn write(path: &Path, text: &str) -> Result<()> {
    fs::create_dir_all(path.parent().unwrap_or(Path::new(".")))?;
    let mut file = fs::File::create_new(path)?;
    if let Err(e) = file
        .write_all(text.as_bytes())
        .and_then(|_| file.sync_all())
    {
        let _ = fs::remove_file(path);
        return Err(e.into());
    }
    Ok(())
}
