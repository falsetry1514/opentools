// ------------------
// 1. std
// ------------------
use std::{
    fs::{self, File},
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
use crate::utils::{error::AppError, resources::parent};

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

/// Stage each file beside its destination. No original is moved until commit.
#[derive(Default)]
pub(crate) struct Outputs {
    force: bool,
    inputs: Vec<PathBuf>,
    pending: Vec<(tempfile::TempPath, PathBuf)>,
    retire: Vec<PathBuf>,
    pub(crate) streams: Vec<Stream>,
}

fn same_file(a: &Path, b: &Path) -> std::io::Result<bool> {
    if a == b {
        return Ok(true);
    }
    if !a.try_exists()? || !b.try_exists()? {
        return Ok(false);
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let (a, b) = (a.metadata()?, b.metadata()?);
        Ok((a.dev(), a.ino()) == (b.dev(), b.ino()))
    }
    #[cfg(not(unix))]
    {
        Ok(a.canonicalize()? == b.canonicalize()?)
    }
}

impl Outputs {
    pub(crate) fn new(force: bool) -> Self {
        Self {
            force,
            ..Self::default()
        }
    }

    pub(crate) fn protect_inputs(&mut self, paths: impl IntoIterator<Item = impl AsRef<Path>>) {
        for path in paths {
            self.protect(path);
        }
    }

    pub(crate) fn check_all(
        &self,
        paths: impl IntoIterator<Item = impl AsRef<Path>>,
    ) -> Result<(), AppError> {
        for path in paths {
            self.check(path.as_ref())?;
        }
        Ok(())
    }

    pub(crate) fn protect(&mut self, path: impl AsRef<Path>) {
        self.inputs.push(path.as_ref().to_owned());
    }

    /// Fail early before expensive builds and recheck before publishing.
    pub(crate) fn check(&self, path: &Path) -> Result<(), AppError> {
        if path.is_symlink() || (path.try_exists()? && !path.is_file()) {
            return Err(AppError::InvalidInput(format!(
                "expected a regular output file: {}",
                path.display()
            )));
        }
        if path.is_file() {
            if !self.force {
                return Err(AppError::InvalidInput(format!(
                    "output already exists: {} (use --force to replace)",
                    path.display()
                )));
            }
            for input in &self.inputs {
                if same_file(input, path)? {
                    return Err(AppError::InvalidInput(format!(
                        "refusing to overwrite input: {}",
                        path.display()
                    )));
                }
            }
        }
        Ok(())
    }

    fn destination(&self, path: &Path) -> Result<PathBuf, AppError> {
        let name = path
            .file_name()
            .ok_or_else(|| AppError::InvalidInput("invalid output path".into()))?;
        fs::create_dir_all(parent(path))?;
        let target = parent(path).canonicalize()?.join(name);
        self.check(&target)?;
        for other in self.pending.iter().map(|(_, p)| p).chain(&self.retire) {
            if same_file(&target, other)? {
                return Err(AppError::InvalidInput(format!(
                    "outputs must be distinct: {}",
                    path.display()
                )));
            }
        }
        Ok(target)
    }

    pub(crate) fn add_staged(&mut self, staged: PathBuf, target: PathBuf) -> Result<(), AppError> {
        let target = self.destination(&target)?;
        self.pending
            .push((tempfile::TempPath::try_from_path(staged)?, target));
        Ok(())
    }

    pub(crate) fn retire_on_force(&mut self, path: &Path) -> Result<(), AppError> {
        if self.force && (path.try_exists()? || path.is_symlink()) {
            self.retire(path)?;
        }
        Ok(())
    }

    /// Retire a dependent file only if the replacement set commits successfully.
    pub(crate) fn retire(&mut self, path: &Path) -> Result<(), AppError> {
        let target = self.destination(path)?;
        self.retire.push(target);
        Ok(())
    }

    pub(crate) fn commit(mut self) -> std::io::Result<()> {
        // A single replacement can use the filesystem's atomic rename directly.
        if self.force && self.retire.is_empty() && self.pending.len() == 1 {
            let (tmp, target) = self.pending.pop().expect("one pending file");
            self.check(&target).map_err(std::io::Error::other)?;
            return tmp.persist(target).map_err(|error| error.error);
        }
        let mut saved = Vec::new();
        let mut published = Vec::new();
        let result = (|| {
            // Each backup stays on its own filesystem, even for split FASTQ outputs.
            for target in self
                .retire
                .iter()
                .chain(self.pending.iter().map(|(_, p)| p))
            {
                self.check(target).map_err(std::io::Error::other)?;
                if self.force && target.is_file() {
                    let backup = tempfile::Builder::new()
                        .prefix(".opentools-backup-")
                        .tempdir_in(parent(target))?;
                    fs::rename(target, backup.path().join("original"))?;
                    saved.push((backup, target.clone()));
                }
            }
            for (tmp, path) in self.pending.drain(..) {
                tmp.persist_noclobber(&path).map_err(|err| err.error)?;
                published.push(path);
            }
            Ok::<_, std::io::Error>(())
        })();
        if let Err(err) = result {
            let mut failures = Vec::new();
            for owned in published.into_iter().rev() {
                if let Err(e) = fs::remove_file(&owned) {
                    failures.push(format!("remove {}: {e}", owned.display()));
                }
            }
            for (backup, target) in saved.into_iter().rev() {
                if target.is_symlink()
                    || !matches!(target.try_exists(), Ok(false))
                    || fs::rename(backup.path().join("original"), &target).is_err()
                {
                    failures.push(format!(
                        "restore {} from {}/original",
                        target.display(),
                        backup.keep().display()
                    ));
                }
            }
            if !failures.is_empty() {
                return Err(std::io::Error::other(format!(
                    "{err}; {}",
                    failures.join("; ")
                )));
            }
            return Err(err);
        }
        Ok(())
    }

    pub(crate) fn create(&mut self, path: &Path) -> Result<BufWriter<File>, AppError> {
        Ok(BufWriter::new(self.create_file(path)?))
    }

    pub(crate) fn create_file(&mut self, path: &Path) -> Result<File, AppError> {
        let target = self.destination(path)?;
        let mut builder = tempfile::Builder::new();
        builder.prefix(".opentools-output-");
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            builder.permissions(std::fs::Permissions::from_mode(0o666));
        }
        let parent = parent(&target);
        let (file, tmp) = builder.tempfile_in(parent)?.into_parts();
        self.pending.push((tmp, target));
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
    fn failed_late_publication_restores_retired_index_and_split_outputs() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path();
        let mut files = Outputs::new(true);
        let retired = root.join("tiles.index");
        fs::write(&retired, b"old index").unwrap();
        files.retire(&retired).unwrap();
        for name in ["a/table", "a/new", "b/manifest"] {
            let dest = root.join(name);
            files
                .create_file(&dest)
                .unwrap()
                .write_all(b"new content")
                .unwrap();
            if name != "a/new" {
                fs::write(dest, name).unwrap();
            }
        }
        // First two publishes succeed. The third staged file is lost before commit.
        fs::remove_file(&files.pending[2].0).unwrap();
        assert_eq!(
            files.commit().unwrap_err().kind(),
            std::io::ErrorKind::NotFound
        );
        assert_eq!(fs::read(retired).unwrap(), b"old index");
        assert!(!root.join("a/new").exists());
        for name in ["a/table", "b/manifest"] {
            let path = root.join(name);
            assert_eq!(fs::read_to_string(&path).unwrap(), name);
            assert_eq!(fs::read_dir(parent(&path)).unwrap().count(), 1);
        }
        assert_eq!(fs::read_dir(root).unwrap().count(), 3);
    }

    #[test]
    fn failure_during_backup_restores_earlier_targets() {
        let dir = tempfile::tempdir().unwrap();
        let a = dir.path().join("first");
        let b = dir.path().join("second");
        let mut files = Outputs::new(true);
        fs::write(&a, b"original").unwrap();
        files.create_file(&a).unwrap();
        files.create_file(&b).unwrap();
        fs::create_dir(&b).unwrap();
        assert!(files.commit().is_err());
        assert_eq!(fs::read(a).unwrap(), b"original");
        assert!(b.is_dir());
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 2);
    }

    #[test]
    fn replacement_restores_originals_on_partial_commit_failure() {
        let dir = tempfile::tempdir().unwrap();
        let mut outputs = Outputs::new(true);
        for name in ["coordinates", "index"] {
            let target = dir.path().join(name);
            outputs.create_file(&target).unwrap();
            std::fs::write(target, name).unwrap();
        }
        std::fs::remove_file(&outputs.pending[1].0).unwrap();
        assert!(outputs.commit().is_err());
        for name in ["coordinates", "index"] {
            assert_eq!(
                std::fs::read_to_string(dir.path().join(name)).unwrap(),
                name
            );
        }
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 2);
    }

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
