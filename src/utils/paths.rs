// ------------------
// 1. std
// ------------------
use std::path::{Path, PathBuf};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
// (none)

/// Canonicalize a directory argument; relative paths are made absolute.
pub fn validate_absolute_dirpath(s: &str) -> std::io::Result<PathBuf> {
    let mut path = Path::new(s).to_path_buf();
    if !path.is_dir() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::NotADirectory,
            format!("{s} is not a directory"),
        ));
    }
    if path.is_relative() {
        path = path.canonicalize()?;
    }
    Ok(path)
}

/// Reject directories for a file argument; relative paths are kept as-is.
pub fn validate_absolute_filepath(s: &str) -> std::io::Result<PathBuf> {
    let path = Path::new(s).to_path_buf();
    validate_file_argument(&path)?;
    Ok(path)
}

pub(crate) fn validate_file_argument(path: &Path) -> std::io::Result<()> {
    if path.exists() && !path.is_file() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("{} is not a file", path.display()),
        ));
    }
    Ok(())
}
