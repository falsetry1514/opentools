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
    paths: Vec<PathBuf>,
    pub(crate) streams: Vec<Stream>,
}

impl Outputs {
    pub(crate) fn commit(mut self) {
        self.paths.clear();
    }

    pub(crate) fn create(&mut self, path: &Path) -> Result<BufWriter<File>, AppError> {
        Ok(BufWriter::new(self.create_file(path)?))
    }

    pub(crate) fn create_file(&mut self, path: &Path) -> Result<File, AppError> {
        let file = File::create_new(path).map_err(|e| {
            AppError::InvalidInput(format!("cannot create {}: {e}", path.display()))
        })?;

        self.paths.push(path.to_owned());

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

impl Drop for Outputs {
    fn drop(&mut self) {
        self.streams.clear();
        for path in &self.paths {
            let _ = std::fs::remove_file(path);
        }
    }
}
