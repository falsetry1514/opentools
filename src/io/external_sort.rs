//! Sort fixed-width runs in place and merge them through one file descriptor.
// ------------------
// 1. std
// ------------------
use std::{
    cmp::Reverse,
    collections::BinaryHeap,
    fs::File,
    io::{BufWriter, Read, Seek, SeekFrom, Write},
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::utils::{error::ResultBox, resources};

/// Applies only to the partition workspace. Leave room for Parquet, the
/// barcode collection, and BGZF compression on the same process.
pub(crate) fn partition_budget() -> usize {
    resources::auto_sort_budget().min(256 << 20)
}

pub(crate) fn records(file: &File, stride: usize) -> ResultBox<usize> {
    let bytes = usize::try_from(file.metadata()?.len())?;
    if stride == 0 || !bytes.is_multiple_of(stride) {
        return Err("truncated sort partition".into());
    }
    Ok(bytes / stride)
}

struct Run {
    offset: u64,
    remaining: usize,
    bytes: Vec<u8>,
    next: usize,
}

impl Run {
    fn advance(&mut self, file: &mut File, stride: usize, chunk: usize) -> std::io::Result<bool> {
        if self.next == self.bytes.len() {
            if self.remaining == 0 {
                return Ok(false);
            }
            let n = self.remaining.min(chunk);
            self.bytes.resize(n * stride, 0);
            file.seek(SeekFrom::Start(self.offset))?;
            file.read_exact(&mut self.bytes)?;
            self.offset += self.bytes.len() as u64;
            self.remaining -= n;
            self.next = 0;
        }
        self.next += stride;
        Ok(true)
    }
    fn current(&self, stride: usize) -> &[u8] {
        &self.bytes[self.next - stride..self.next]
    }
}

/// The caller sorts each run at the current position, leaving the file cursor
/// just past that run. Equal keys merge in input run order.
pub(crate) fn merge<K: Ord>(
    mut file: File,
    stride: usize,
    limit: usize,
    mut sort_run: impl FnMut(&mut File, usize) -> ResultBox<()>,
    key: impl Fn(&[u8]) -> K,
    mut emit: impl FnMut(&[u8]) -> ResultBox<()>,
) -> ResultBox<()> {
    if limit == 0 {
        return Err("empty sort budget".into());
    }
    let total = records(&file, stride)?;
    file.rewind()?;
    let mut runs = Vec::new();
    for first in (0..total).step_by(limit) {
        let n = limit.min(total - first);
        sort_run(&mut file, n)?;
        runs.push(Run {
            offset: (first * stride) as u64,
            remaining: n,
            bytes: Vec::new(),
            next: 0,
        });
    }
    drop(sort_run);
    let chunk = ((32 << 20) / runs.len().max(1)).min(1 << 18) / stride;
    let mut heap = BinaryHeap::new();
    for (i, run) in runs.iter_mut().enumerate() {
        if run.advance(&mut file, stride, chunk.max(1))? {
            heap.push(Reverse((key(run.current(stride)), i)));
        }
    }
    while let Some(Reverse((_, i))) = heap.pop() {
        let run = &mut runs[i];
        emit(run.current(stride))?;
        if run.advance(&mut file, stride, chunk.max(1))? {
            heap.push(Reverse((key(run.current(stride)), i)));
        }
    }
    Ok(())
}

/// Runtime barcode widths use an indirect stable order without padding records.
/// The input offset breaks ties within a run, including identical Y coordinates.
pub(crate) fn stable<K: Ord>(
    mut file: File,
    stride: usize,
    budget: usize,
    key: impl Fn(&[u8]) -> K,
    mut emit: impl FnMut(&[u8]) -> ResultBox<()>,
) -> ResultBox<()> {
    let total = records(&file, stride)?;
    let limit = budget / (stride + size_of::<usize>());
    let mut bytes = Vec::new();
    let mut order = Vec::new();
    let read_sorted =
        |f: &mut File, n: usize, bytes: &mut Vec<u8>, order: &mut Vec<usize>| -> ResultBox<()> {
            bytes.resize(n * stride, 0);
            f.read_exact(bytes)?;
            order.clear();
            order.extend((0..n).map(|i| i * stride));
            order.sort_unstable_by_key(|&p| (key(&bytes[p..p + stride]), p));
            Ok(())
        };
    // Indirect sorting may fit even though expanding the records would not.
    if total <= limit {
        file.rewind()?;
        read_sorted(&mut file, total, &mut bytes, &mut order)?;
        for p in order {
            emit(&bytes[p..p + stride])?;
        }
        return Ok(());
    }
    merge(
        file,
        stride,
        limit,
        move |f, n| {
            read_sorted(f, n, &mut bytes, &mut order)?;
            f.seek(SeekFrom::Current(-(bytes.len() as i64)))?;
            let mut writer = BufWriter::with_capacity(1 << 18, f);
            for &p in &order {
                writer.write_all(&bytes[p..p + stride])?;
            }
            writer.flush()?;
            Ok(())
        },
        &key,
        emit,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn stable_across_runs_and_refills() {
        let rows: Vec<_> = (0..160_000u32).map(|i| ((i * 17) % 11, i)).collect();
        let mut expected = rows.clone();
        expected.sort_by_key(|r| r.0);
        for capacity in [4096, 40_000, 160_000] {
            let mut file = tempfile::tempfile().unwrap();
            for &(key, id) in &rows {
                file.write_all(&((key as u64) << 32 | id as u64).to_be_bytes())
                    .unwrap();
            }
            let mut actual = Vec::new();
            stable(
                file,
                8,
                capacity * (8 + size_of::<usize>()),
                |r| r[3],
                |r| {
                    actual.push((u32::from(r[3]), u32::from_be_bytes(r[4..].try_into()?)));
                    Ok(())
                },
            )
            .unwrap();
            assert_eq!(actual, expected);
        }
    }
    #[test]
    fn invalid_partition_and_sink_errors_propagate() {
        let mut file = tempfile::tempfile().unwrap();
        file.write_all(&[1, 2, 3]).unwrap();
        assert!(records(&file, 2).is_err());
        assert!(records(&file, 0).is_err());
        let error = stable(
            file,
            1,
            1 + size_of::<usize>(),
            |r| r[0],
            |_| Err("sink".into()),
        )
        .unwrap_err();
        assert_eq!(error.to_string(), "sink");
    }
}
