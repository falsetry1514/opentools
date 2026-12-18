// ------------------
// 1. std
// ------------------
use std::{fs, path::Path, process::Command};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{Document, Result, invalid, write};

pub(super) fn edit(path: &Path, name: &str) -> Result<()> {
    let editor = ["VISUAL", "EDITOR"]
        .iter()
        .find_map(|k| std::env::var(k).ok().filter(|s| !s.trim().is_empty()))
        .ok_or_else(|| invalid("set VISUAL or EDITOR"))?;
    let original = fs::read_to_string(path)?;
    let kind = Document::parse(original.clone(), None)?.kind;
    let tmp = path.with_extension(format!("{}.edit", std::process::id()));
    write(&tmp, &original)?;
    let draft = tempfile::TempPath::try_from_path(tmp)?;
    let mut words = editor.split_whitespace();
    let status = Command::new(words.next().unwrap())
        .args(words)
        .arg(&draft)
        .status()?;
    if !status.success() {
        return Err(invalid("editor failed"));
    }
    let text = fs::read_to_string(&draft)?;
    let doc = Document::parse(text.clone(), path.parent())?;
    if doc.kind != kind || doc.name.as_deref() != Some(name) {
        return Err(invalid("editing cannot change preset name or type"));
    }
    if fs::read_to_string(path)? != original {
        return Err(invalid("preset changed during edit"));
    }
    if text != doc.text {
        fs::write(&draft, doc.text)?;
    }
    fs::File::open(&draft)?.sync_all()?;
    fs::rename(&draft, path)?;
    Ok(())
}
