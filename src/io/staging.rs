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
use super::output::Outputs;
use crate::utils::error::ResultBox;

/// Stage on the destination filesystem. Only an unpublished directory is cleaned up.
pub(crate) struct Staging(TempDir);
impl Staging {
    pub(crate) fn new(output: &Path, prefix: &str) -> ResultBox<Self> {
        let parent = output.parent().ok_or("invalid output directory")?;
        fs::create_dir_all(parent)?;
        Ok(Self(Builder::new().prefix(prefix).tempdir_in(parent)?))
    }
    pub(crate) fn directory(output: &Path, prefix: &str) -> ResultBox<Self> {
        if output.is_dir() {
            return Ok(Self(Builder::new().prefix(prefix).tempdir_in(output)?));
        }
        if output.try_exists()? || output.is_symlink() {
            return Err(format!("not a directory: {}", output.display()).into());
        }
        Self::new(output, prefix)
    }

    /// New directories can be renamed as a unit. Merge only staged files into existing ones.
    pub(crate) fn publish_files(self, output: &Path, mut files: Outputs) -> ResultBox<()> {
        if !output.try_exists()? {
            return self.publish(output);
        }
        Self::collect(self.path(), output, &mut files)?;
        files.commit()?;
        Ok(())
    }

    fn collect(src: &Path, dest: &Path, files: &mut Outputs) -> ResultBox<()> {
        for item in fs::read_dir(src)? {
            let item = item?;
            let target = dest.join(item.file_name());
            let kind = item.file_type()?;
            if kind.is_dir() {
                if target.is_symlink() {
                    return Err(
                        format!("refusing linked output subtree: {}", target.display()).into(),
                    );
                }
                Self::collect(&item.path(), &target, files)?;
            } else if kind.is_file() {
                files.add_staged(item.path(), target)?;
            } else {
                return Err(format!("unexpected staged entry: {}", item.path().display()).into());
            }
        }
        Ok(())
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
