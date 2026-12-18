//! Append one buffered chunk at a time. In low-FD mode only the active chunk
//! owns a descriptor. Each partition has one writer or an external mutex.
// ------------------
// 1. std
// ------------------
use std::{
    fs::{File, OpenOptions},
    io::{self, Write},
    path::PathBuf,
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
// (none)

pub(crate) enum Partition {
    Open(File),
    Closed(PathBuf),
}

impl Partition {
    pub(crate) fn create(path: PathBuf, keep_open: bool) -> io::Result<Self> {
        let file = File::create_new(&path)?;
        Ok(if keep_open {
            Self::Open(file)
        } else {
            Self::Closed(path)
        })
    }
}

impl Write for Partition {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match self {
            Self::Open(file) => file.write(bytes),
            Self::Closed(path) => OpenOptions::new().append(true).open(path)?.write(bytes),
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reopening_preserves_order_and_never_overwrites() {
        let dir = tempfile::tempdir().unwrap();
        for keep in [true, false] {
            let path = dir.path().join(keep.to_string());
            let mut file = Partition::create(path.clone(), keep).unwrap();
            for bytes in [b"first", b"again"] {
                file.write_all(bytes).unwrap();
            }
            drop(file);
            assert!(Partition::create(path.clone(), keep).is_err());
            assert_eq!(std::fs::read(path).unwrap(), b"firstagain");
        }
    }
}
