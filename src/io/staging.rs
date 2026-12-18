// ------------------
// 1. std
// ------------------
use std::{fs, path::Path};

// ------------------
// 2. external crates
// ------------------
use tempfile::{Builder, TempDir};

// ------------------
// 3. inner crate
// ------------------
use crate::utils::error::ResultBox;

/// Stage on the destination filesystem. Only an unpublished directory is cleaned up.
pub(crate) struct Staging(TempDir);
impl Staging {
    pub(crate) fn new(output: &Path, prefix: &str) -> ResultBox<Self> {
        let parent = output.parent().ok_or("invalid output directory")?;
        fs::create_dir_all(parent)?;
        Ok(Self(Builder::new().prefix(prefix).tempdir_in(parent)?))
    }
    pub(crate) fn path(&self) -> &Path {
        self.0.path()
    }
    pub(crate) fn publish(self, output: &Path) -> ResultBox<()> {
        if output.try_exists()? || output.is_symlink() {
            return Err("output already exists".into());
        }
        fs::rename(self.path(), output)?;
        let _ = self.0.keep();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::{Staging, fs};
    #[test]
    fn failed_publication_cleans_only_its_own_files() {
        let root = tempfile::tempdir().unwrap();
        let out = root.path().join("result");
        let stage = Staging::new(&out, ".test-").unwrap();
        let work = stage.path().to_owned();
        fs::write(work.join("partial"), "incomplete").unwrap();
        fs::write(&out, "existing").unwrap();
        assert!(stage.publish(&out).is_err());
        assert_eq!(fs::read_to_string(&out).unwrap(), "existing");
        assert!(!work.exists());
    }
}
