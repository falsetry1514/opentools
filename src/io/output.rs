// ------------------
// 1. std
// ------------------
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
};

// ------------------
// 2. external crates
// ------------------
use flate2::{Compression, write::GzEncoder};

// ------------------
// 3. inner crate
// ------------------
use crate::utils::error::AppError;

pub(crate) enum Stream {
    Plain(BufWriter<File>),
    Gzip(GzEncoder<BufWriter<File>>),
}

impl Stream {
    pub(crate) fn write(&mut self, data: &[u8]) -> std::io::Result<()> {
        match self {
            Self::Plain(w) => w.write_all(data),
            Self::Gzip(w) => w.write_all(data),
        }
    }

    pub(crate) fn finish(self) -> std::io::Result<()> {
        match self {
            Self::Plain(mut w) => w.flush(),
            Self::Gzip(w) => w.finish()?.flush(),
        }
    }
}

// Own only newly created paths. A failed open, parse, write or gzip finish rolls them back.
#[derive(Default)]
pub(crate) struct Outputs {
    pending: Vec<(tempfile::TempPath, PathBuf)>,
    pub(crate) streams: Vec<Stream>,
}

impl Outputs {
    pub(crate) fn commit(mut self) -> std::io::Result<()> {
        let mut published = Vec::new();
        for (tmp, path) in self.pending.drain(..) {
            if let Err(err) = tmp.persist_noclobber(&path) {
                for owned in published {
                    let _ = std::fs::remove_file(owned);
                }
                return Err(err.error);
            }
            published.push(path);
        }
        Ok(())
    }

    pub(crate) fn create(&mut self, path: &Path) -> Result<BufWriter<File>, AppError> {
        Ok(BufWriter::new(self.create_file(path)?))
    }

    pub(crate) fn create_file(&mut self, path: &Path) -> Result<File, AppError> {
        if path.try_exists()? || path.is_symlink() {
            return Err(AppError::InvalidInput(format!(
                "output already exists: {}",
                path.display()
            )));
        }
        let mut builder = tempfile::Builder::new();
        builder.prefix(".opentools-output-");
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            builder.permissions(std::fs::Permissions::from_mode(0o666));
        }
        let parent = path.parent().unwrap_or_else(|| Path::new("."));
        let (file, tmp) = builder.tempfile_in(parent)?.into_parts();
        self.pending.push((tmp, path.to_owned()));
        Ok(file)
    }

    pub(crate) fn add(&mut self, path: &Path) -> Result<(), AppError> {
        let w = self.create(path)?;
        self.streams
            .push(if path.extension().is_some_and(|s| s == "gz") {
                Stream::Gzip(GzEncoder::new(w, Compression::fast()))
            } else {
                Stream::Plain(w)
            });

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn publication_collision_rolls_back_only_owned_files() {
        let dir = tempfile::tempdir().unwrap();
        let first = dir.path().join("first");
        let second = dir.path().join("second");
        let mut outputs = Outputs::default();
        outputs.create_file(&first).unwrap();
        outputs.create_file(&second).unwrap();
        assert!(!first.exists() && !second.exists());
        std::fs::write(&second, "existing").unwrap();
        assert!(outputs.commit().is_err());
        assert!(!first.exists());
        assert_eq!(std::fs::read_to_string(second).unwrap(), "existing");
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);
    }
}
