// ------------------
// 1. std
// ------------------
use std::{collections::HashSet, io::Read, path::PathBuf};

// ------------------
// 2. external crates
// ------------------
use seq_io::fastq::Record;

// ------------------
// 3. inner crate
// ------------------
use crate::{
    barcode::iter::BarcodesIter,
    utils::{
        error::{AppError, ResultBox},
        fastq_iter,
        position::Position,
    },
};

/// Both input paths validate the width before filtering. Zero means unlimited.
fn insert_and_check_limit(keys: &mut HashSet<String>, bases: &[u8], limit: usize) -> bool {
    if bases.iter().all(|&b| b == b'N') {
        return false;
    }
    let key = std::str::from_utf8(bases).expect("validated nucleotide alphabet");
    if !keys.contains(key) {
        keys.insert(key.to_owned());
    }
    limit != 0 && keys.len() == limit
}
impl<R: Read> BarcodesIter<'_, R> {
    pub(crate) fn sample_keys(
        mut self,
        limit: usize,
    ) -> Result<(HashSet<String>, usize), AppError> {
        let mut width = 0;
        let mut keys = HashSet::new();
        let mut buf = [0; 64];
        while let Some(read) = self.next_read()? {
            let barcode = read.barcode(&mut width, &mut buf)?;
            if insert_and_check_limit(&mut keys, barcode, limit) {
                break;
            }
        }
        Ok((keys, width))
    }
}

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
    if limit > 0 && barcodes.len() < limit {
        return Err(format!(
            "requested {limit} distinct usable barcodes, found only {} after skipping all-N barcodes and duplicates. Reduce -n or use -n 0 for all available barcodes",
            barcodes.len()
        ).into());
    }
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
        if insert_and_check_limit(&mut keys, &buffer[..used], limit) {
            break;
        }
    }
    Ok((keys, width))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn only_distinct_informative_keys_consume_the_limit() {
        let mut keys = HashSet::new();
        for key in [b"NN", b"AN", b"AN"] {
            assert!(!insert_and_check_limit(&mut keys, key, 2));
        }
        assert!(insert_and_check_limit(&mut keys, b"AA", 2));
        assert_eq!(keys.len(), 2);
        assert!(!insert_and_check_limit(&mut keys, b"TT", 0));
        assert_eq!(keys.len(), 3);
    }
}
