// ------------------
// 1. std
// ------------------
use std::{fs, io::Write, path::PathBuf};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::{
    argparse::PresetAction,
    io::output::Outputs,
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

fn install(doc: Document, force: bool, input: Option<PathBuf>) -> Result<InitPreset> {
    let name = doc
        .name
        .ok_or_else(|| invalid("installation requires a name"))?;
    let path = match lookup(&name)? {
        Some(_) if !force => {
            return Err(invalid(if input.is_some() {
                format!("preset already exists: {name} (use --force to replace)")
            } else {
                format!("preset already exists: {name}")
            }));
        }
        Some(path) => {
            let root = directory()?;
            let parent = path
                .parent()
                .ok_or_else(|| invalid("invalid preset path"))?;
            let same_kind = if parent == root {
                // Flat installations have no type directory.
                Document::parse(fs::read_to_string(&path)?, None)?.kind == doc.kind
            } else {
                parent == root.join(doc.kind)
            };
            if !same_kind {
                return Err(invalid("cannot change preset type during import"));
            }
            path
        }
        None => directory()?.join(doc.kind).join(format!("{name}.toml")),
    };
    let mut files = Outputs::new(force);
    if let Some(file) = input {
        files.protect(file);
    }
    Ok(InitPreset::Write(files, vec![(path, doc.text)]))
}

pub(super) enum InitPreset {
    List,
    Show(String),
    Write(Outputs, Vec<(PathBuf, String)>),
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
            Self::Add(a) => return install(create::create(a)?, false, None),
            Self::Import { file, force } => {
                return install(
                    Document::parse(fs::read_to_string(&file)?, file.parent())?,
                    force,
                    Some(file),
                );
            }
            Self::Remove { name } => InitPreset::Remove(installed(&name)?),
            Self::Edit { name } => InitPreset::Edit(installed(&name)?, name),
            Self::Export {
                name,
                output,
                force,
                ..
            } => {
                let mut files = Outputs::new(force);
                let mut items = Vec::new();
                if let Some(key) = name {
                    crate::preset::registry::protect_preset(&mut files, Some(&key))?;
                    items.push((output, Document::load(&key)?.text));
                } else {
                    for (name, d, builtin) in catalog()? {
                        if !builtin {
                            files.protect(installed(&name)?);
                        }
                        items.push((output.join(d.kind).join(format!("{name}.toml")), d.text));
                    }
                }
                InitPreset::Write(files, items)
            }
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
            Self::Write(mut files, items) => {
                for (path, text) in items {
                    let mut file = files.create_file(&path)?;
                    file.write_all(text.as_bytes())?;
                    file.sync_all()?;
                }
                files.commit()?;
            }
            Self::Remove(path) => fs::remove_file(path)?,
            Self::Edit(path, name) => editor::edit(&path, &name)?,
        }
        Ok(())
    }
}
