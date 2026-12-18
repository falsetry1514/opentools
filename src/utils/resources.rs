//! Process-local budgets. Never raise a process limit or modify the environment.
// ------------------
// 1. std
// ------------------
use std::{io, path::Path};

// ------------------
// 2. external crates
// ------------------
use rustix::process::{Resource, getrlimit};
use sysinfo::System;
use tempfile::{Builder, TempDir};

// ------------------
// 3. inner crate
// ------------------
// (none)

/// Reserve room for inputs, output, progress and short-lived Tabix handles.
pub(crate) fn file_budget() -> usize {
    let soft = getrlimit(Resource::Nofile).current.unwrap_or(u64::MAX);
    let open = std::fs::read_dir("/dev/fd")
        .or_else(|_| std::fs::read_dir("/proc/self/fd"))
        .map(|entries| entries.count().saturating_sub(1))
        .unwrap_or(3);
    (soft as usize).saturating_sub(open + 8)
}

pub(crate) fn scan_workers(requested: usize) -> usize {
    // Each worker opens a BGZF file and briefly loads its Tabix index.
    requested.min((file_budget() / 2).max(1))
}

const MIB: usize = 1 << 20;
fn sort_budget(bytes: u64) -> usize {
    // Leave room for the directory, merge buffers, and other processes.
    ((bytes / 2).min(8192 * MIB as u64) as usize).max(MIB)
}

pub(crate) fn auto_sort_budget() -> usize {
    let mut system = System::new();
    system.refresh_memory();
    let mut available = if system.total_memory() == 0 {
        // Some sandboxed environments do not expose memory statistics.
        512 << 20
    } else {
        system.available_memory()
    };
    if let Some(group) = system.cgroup_limits() {
        available = available.min(group.free_memory);
    }
    sort_budget(available)
}

pub(crate) fn available(dir: &Path) -> io::Result<u64> {
    let fs = rustix::fs::statvfs(dir)?;
    Ok(fs.f_bavail.saturating_mul(if fs.f_frsize == 0 {
        fs.f_bsize
    } else {
        fs.f_frsize
    }))
}

pub(crate) fn require_space(dir: &Path, bytes: u64) -> io::Result<()> {
    let free = available(dir)?;
    if free < bytes {
        return Err(io::Error::new(
            io::ErrorKind::StorageFull,
            format!(
                "insufficient disk space in {}: need {bytes} bytes, available {free} bytes",
                dir.display()
            ),
        ));
    }
    Ok(())
}

/// An explicit scratch directory is binding. Otherwise prefer the destination
/// volume and retry in system temporary storage before processing any records.
pub(crate) fn scratch(
    output: &Path,
    explicit: Option<&Path>,
    bytes: u64,
    prefix: &str,
) -> io::Result<TempDir> {
    let create = |dir: &Path| {
        require_space(dir, bytes)?;
        Builder::new().prefix(prefix).tempdir_in(dir)
    };
    if let Some(dir) = explicit {
        return create(dir);
    }
    let fallback = std::env::temp_dir();
    create(output).or_else(|first| {
        if output == fallback {
            return Err(first);
        }
        let dir = create(&fallback).map_err(|second| {
            io::Error::new(
                second.kind(),
                format!("{first}; temporary directory fallback: {second}"),
            )
        })?;
        eprintln!("Using {} for scratch files ({first})", fallback.display());
        Ok(dir)
    })
}

pub(crate) fn fastq_scratch(output: &Path, input_bytes: u64) -> io::Result<TempDir> {
    let fallback = std::env::temp_dir();
    if available(output).is_ok_and(|free| free < input_bytes)
        && available(&fallback).is_ok_and(|free| free >= input_bytes)
        && let Ok(dir) = scratch(output, Some(&fallback), 1, ".parts-")
    {
        eprintln!(
            "Using {} for FASTQ partitions because output space is limited",
            fallback.display()
        );
        return Ok(dir);
    }
    scratch(output, None, 1, ".parts-")
}

pub(crate) fn parent(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn budget_is_bounded() {
        assert_eq!(sort_budget(256 << 20), 128 * MIB);
        assert_eq!(sort_budget(0), MIB);
        assert_eq!(sort_budget(u64::MAX), 8192 * MIB);
    }
    #[test]
    fn insufficient_space_before_creating_files() {
        let d = tempfile::tempdir().unwrap();
        let e = scratch(d.path(), Some(d.path()), u64::MAX, ".test-").unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::StorageFull);
        assert_eq!(d.path().read_dir().unwrap().count(), 0);
    }
}
