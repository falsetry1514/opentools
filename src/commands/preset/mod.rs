// ------------------
// 1. std
// ------------------
use std::{fs, path::PathBuf};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::{
    argparse::PresetAction,
    preset::{
        document::Document,
        invalid,
        registry::{catalog, directory, installed, lookup, source, write},
    },
    utils::error::AppError,
};

type Result<T> = std::result::Result<T, AppError>;
mod create;
mod editor;

fn install(doc: Document) -> Result<InitPreset> {
    let name = doc
        .name
        .ok_or_else(|| invalid("installation requires a name"))?;
    if lookup(&name)?.is_some() {
        return Err(invalid(format!("preset already exists: {name}")));
    }
    Ok(InitPreset::Write(
        directory()?.join(doc.kind).join(format!("{name}.toml")),
        doc.text,
    ))
}

pub(super) enum InitPreset {
    List,
    Show(String),
    Write(PathBuf, String),
    ExportAll(PathBuf),
    Remove(PathBuf),
    Edit(PathBuf, String),
}

impl PresetAction {
    pub(super) fn init(self) -> Result<InitPreset> {
        Ok(match self {
            Self::List => InitPreset::List,
            Self::Show { preset } => {
                InitPreset::Show(Document::parse(source(&preset)?, None)?.text)
            }
            Self::Add(a) => return install(create::create(a)?),
            Self::Import { file } => {
                return install(Document::parse(fs::read_to_string(&file)?, file.parent())?);
            }
            Self::Remove { name } => InitPreset::Remove(installed(&name)?),
            Self::Edit { name } => InitPreset::Edit(installed(&name)?, name),
            Self::Export {
                name: Some(name),
                output,
                ..
            } => InitPreset::Write(output, Document::load(&name)?.text),
            Self::Export {
                name: None, output, ..
            } => InitPreset::ExportAll(output),
        })
    }
}

impl InitPreset {
    pub(super) fn run(self) -> Result<()> {
        match self {
            Self::List => {
                println!("NAME\tTYPE\tSOURCE\tDESCRIPTION");
                for (name, d, builtin) in catalog()? {
                    println!(
                        "{}\t{}\t{}\t{}",
                        name,
                        d.kind,
                        if builtin { "builtin" } else { "user" },
                        d.description
                    )
                }
            }
            Self::Show(text) => print!("{text}"),
            Self::Write(path, text) => write(&path, &text)?,
            Self::Remove(path) => fs::remove_file(path)?,
            Self::Edit(path, name) => editor::edit(&path, &name)?,
            Self::ExportAll(dir) => {
                let items = catalog()?;
                fs::create_dir(&dir)?;
                for (name, d, _) in items {
                    write(&dir.join(d.kind).join(format!("{name}.toml")), &d.text)?
                }
            }
        }
        Ok(())
    }
}
