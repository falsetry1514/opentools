// ------------------
// 1. std
// ------------------
use std::{
    cmp::Reverse,
    collections::BinaryHeap,
    fs::File,
    io::{BufReader, Read, Seek, SeekFrom, Write},
    path::Path,
};

// ------------------
// 2. external crates
// ------------------
use rayon::prelude::*;

// ------------------
// 3. inner crate
// ------------------
use super::{ResultBox, writer::IndexWriter};

struct Run<const N: usize> {
    input: BufReader<File>,
    left: usize,
}

impl<const N: usize> Run<N> {
    fn pop(&mut self) -> std::io::Result<Option<[u8; N]>> {
        if self.left == 0 {
            return Ok(None);
        }
        let mut row = [0; N];
        self.input.read_exact(&mut row)?;
        self.left -= 1;
        Ok(Some(row))
    }
}

// A skewed prefix need not fit in memory. Reuse the scratch partition
// itself for sorted runs, then k-way merge them across run boundaries.
pub(super) fn emit<const N: usize>(
    path: &Path,
    buffer: &mut Vec<[u8; N]>,
    limit: usize,
    out: &mut IndexWriter<N>,
) -> ResultBox<()> {
    let mut input = File::options().read(true).write(true).open(path)?;
    let bytes = input.metadata()?.len();
    if bytes % N as u64 != 0 {
        return Err("truncated sort partition".into());
    }
    let total = usize::try_from(bytes / N as u64)?;
    let mut runs = Vec::new();
    for first in (0..total).step_by(limit) {
        let len = limit.min(total - first);
        if len > buffer.capacity() {
            buffer.reserve_exact(len - buffer.len());
        }
        buffer.resize(len, [0; N]);
        input.read_exact(buffer.as_flattened_mut())?;
        buffer.par_sort_unstable();
        if total <= limit {
            for &row in buffer.iter() {
                out.push(row)?
            }
            return Ok(());
        }
        let offset = first as u64 * N as u64;
        input.seek(SeekFrom::Start(offset))?;
        input.write_all(buffer.as_flattened())?;
        let mut reader = File::open(path)?;
        reader.seek(SeekFrom::Start(offset))?;
        runs.push(Run {
            input: BufReader::with_capacity(1 << 18, reader),
            left: len,
        });
    }
    let mut heap = BinaryHeap::new();
    for (i, r) in runs.iter_mut().enumerate() {
        if let Some(row) = r.pop()? {
            heap.push(Reverse((row, i)))
        }
    }
    while let Some(Reverse((row, i))) = heap.pop() {
        out.push(row)?;
        if let Some(next) = runs[i].pop()? {
            heap.push(Reverse((next, i)))
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::{Header, codec};
    use super::*;
    use std::{
        fs,
        time::{SystemTime, UNIX_EPOCH},
    };

    #[test]
    fn spill_and_in_memory_have_identical_bytes() {
        let d = std::env::temp_dir().join(format!(
            "tiles-sort-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir(&d).unwrap();
        let p = d.join("part");
        let params = Some(codec::Parameters::choose(4, 5, 2));
        let layout = codec::Layout::new(4, params, 5);
        let records = [
            layout.encode::<12>(b"TTTT", 1),
            layout.encode::<12>(b"AAAA", 1),
            layout.encode::<12>(b"AAAA", 0),
            layout.encode::<12>(b"TTTT", 1),
            layout.encode::<12>(b"AAAA", 1),
        ];
        let write = |n: usize| {
            fs::write(&p, records.as_flattened()).unwrap();
            let header = Header {
                chip_id: "test".into(),
                version: 4,
                width: 4,
                params,
                tiles: vec![("11101".into(), 1), ("11102".into(), 4)],
            };
            let path = d.join(n.to_string());
            let mut index =
                IndexWriter::<12>::new(File::create_new(&path).unwrap(), &header, layout).unwrap();
            emit(&p, &mut Vec::new(), n, &mut index).unwrap();
            assert_eq!(index.finish().unwrap(), [3, 0, 0, 0, 0]);
            fs::read(path).unwrap()
        };
        let spilled = write(2);
        let whole = write(5);
        fs::remove_dir_all(d).unwrap();
        assert_eq!(spilled, whole);
    }
}
