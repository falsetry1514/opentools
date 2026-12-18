// ------------------
// 1. std
// ------------------
use std::{collections::HashSet, path::PathBuf};

// ------------------
// 2. external crates
// ------------------
use seq_io::fastq::Record;

// ------------------
// 3. inner crate
// ------------------
use crate::{
    barcode::iter::BarcodesIter,
    utils::{fastq_iter, position::Position},
};

use crate::utils::error::ResultBox;
pub(crate) fn sample(
    paths: &[Option<PathBuf>; 4],
    positions: &[Position],
    limit: usize,
) -> ResultBox<(HashSet<String>, usize)> {
    let (barcodes, width) = if let [pos] = positions {
        let path = paths.iter().flatten().next().ok_or("missing FASTQ")?;
        BarcodesIter::new(fastq_iter::open(path)?, pos).sample_keys(limit)?
    } else {
        sample_fragments(paths, positions, limit)?
    };
    Ok((barcodes, width))
}

fn sample_fragments(
    paths: &[Option<PathBuf>; 4],
    positions: &[Position],
    limit: usize,
) -> ResultBox<(HashSet<String>, usize)> {
    let mut reads = fastq_iter::SynchronizedFastqs::open(paths.each_ref().map(|p| p.as_deref()))?;
    let mut keys = HashSet::new();
    let mut width = 0;
    let mut buffer = [0u8; 64];
    while let Some(records) = reads.next_borrowed()? {
        let mut head = None;
        let used = crate::sequence::append_barcode(
            positions,
            |pos| {
                let read = records[pos.source(0, 1, 2, 3)].as_ref()?;
                head = Some(read.head());
                Some(read.seq())
            },
            &mut buffer,
        )
        .map_err(|e| match head {
            Some(h) => format!("{e} at {}", String::from_utf8_lossy(h)),
            None => e,
        })?;
        if width != 0 && width != used {
            return Err(format!("Mixed barcode widths: expected {width}, got {used}").into());
        }
        width = used;
        let key = std::str::from_utf8(&buffer[..used])?;
        if !keys.contains(key) {
            keys.insert(key.to_owned());
        }
        if keys.len() == limit {
            break;
        }
    }
    Ok((keys, width))
}
