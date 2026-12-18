// ------------------
// 1. std
// ------------------
use std::{
    fs::File,
    io::{Read, Seek, SeekFrom, Write},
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

use crate::io::external_sort;

// A skewed prefix need not fit in memory. Reuse the scratch partition
// itself for sorted runs, then k-way merge them across run boundaries.
pub(super) fn emit<const N: usize>(
    path: &Path,
    buffer: &mut Vec<[u8; N]>,
    limit: usize,
    out: &mut IndexWriter<N>,
) -> ResultBox<()> {
    let mut input = File::options().read(true).write(true).open(path)?;
    let total = external_sort::records(&input, N)?;
    let read_sorted = |input: &mut File, len: usize, buffer: &mut Vec<[u8; N]>| -> ResultBox<()> {
        if len > buffer.capacity() {
            buffer.reserve_exact(len - buffer.len());
        }
        buffer.resize(len, [0; N]);
        input.read_exact(buffer.as_flattened_mut())?;
        buffer.par_sort_unstable();
        Ok(())
    };
    if total <= limit {
        read_sorted(&mut input, total, buffer)?;
        for &row in buffer.iter() {
            out.push(row)?;
        }
        return Ok(());
    }
    external_sort::merge(
        input,
        N,
        limit,
        |f, n| {
            read_sorted(f, n, buffer)?;
            f.seek(SeekFrom::Current(-((n * N) as i64)))?;
            f.write_all(buffer.as_flattened())?;
            Ok(())
        },
        |row| <[u8; N]>::try_from(row).expect("fixed-width index record"),
        |row| out.push(row.try_into()?),
    )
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
        let params = codec::Parameters::choose(4, 5, 2);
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
