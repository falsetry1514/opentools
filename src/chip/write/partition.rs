// ------------------
// 1. std
// ------------------
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{
    ChipType, progress,
    reads::{Spot, SpotReader},
};
use crate::{
    chip::{geometry::ChipPatterns, input::Fastqs},
    io::{external_sort, partition::Partition},
    utils,
};

const BUCKETS: usize = 128;
use crate::utils::error::ResultBox;
type Writer = BufWriter<Partition>;

/// Existing standalone text partition API.
pub fn scan(
    input: PathBuf,
    tmp: PathBuf,
    pos: utils::position::Position,
    by_tile: bool,
) -> ResultBox<(u64, [u32; 4], usize)> {
    let mut bounds = [u32::MAX, u32::MAX, 0, 0];
    let (count, width) = partition(
        &Fastqs {
            paths: [Some(input), None, None, None],
            positions: vec![pos],
        },
        &tmp,
        None,
        ChipType::GeneMind,
        None,
        |writers, record| {
            let address = record.address;
            let (tile, lane, x, y) = (address.key, address.lane, address.x, address.y);
            let [xmin, ymin, xmax, ymax] = bounds;
            bounds = [xmin.min(x), ymin.min(y), xmax.max(x), ymax.max(y)];
            let bc = record.barcode;
            let key = if by_tile { tile } else { bc };
            writeln!(
                writers[bucket(key)],
                "{}\t{lane}\t{tile}\t{x}\t{y}\t{bc}",
                record.id
            )?;
            Ok(())
        },
    )?;
    Ok((count, bounds, width))
}

fn bucket(key: &str) -> usize {
    crc32fast::hash(key.as_bytes()) as usize % BUCKETS
}

fn partition(
    input: &Fastqs,
    tmp: &Path,
    rules: Option<&ChipPatterns>,
    chip: ChipType,
    selected: Option<&HashSet<String>>,
    mut write: impl FnMut(&mut [Writer], Spot<'_>) -> ResultBox<()>,
) -> ResultBox<(u64, usize)> {
    let mut reader = SpotReader::new(chip, rules, selected);
    let mut writers = Vec::new();

    let keep = utils::resources::file_budget();
    for i in 0..BUCKETS {
        writers.push(BufWriter::with_capacity(
            131072,
            Partition::create(tmp.join(i.to_string()), i < keep)?,
        ));
    }

    let bar = progress::bytes("Partition FASTQ", input.size()?);
    reader.read(input, &bar, |record| {
        if record.id.is_multiple_of(1 << 20) {
            // Already buffered bytes must still reach disk even if this is the last row.
            let pending = writers.iter().map(|w| w.buffer().len() as u64).sum::<u64>();
            utils::resources::require_space(tmp, pending + 1)?;
        }
        write(&mut writers, record)
    })?;

    for mut out in writers {
        out.flush()?;
    }

    if reader.count() == 0 {
        return Err("empty FASTQ".into());
    }

    bar.finish_with_message(format!("{} reads", reader.count()));
    Ok((reader.count(), reader.width()))
}

pub(crate) struct TileParts {
    pub lane: String,
    pub count: u64,
    pub width: usize,
    labels: Vec<String>,
}

pub(crate) struct Row<'a> {
    pub x: u32,
    pub y: u32,
    pub barcode: &'a str,
}

// Only temporary files use this layout. Barcode width is validated by SpotReader.
// Each row stores a tile index, X, Y, then the barcode bytes.
const PREFIX: usize = 4 + 4 + 4;

pub(crate) fn split_tiles(
    input: &Fastqs,
    tmp: &Path,
    rules: Option<&ChipPatterns>,
    chip: ChipType,
    selected: Option<&HashSet<String>>,
) -> ResultBox<TileParts> {
    let mut lane = String::new();
    let mut labels = Vec::<String>::new();
    let mut routes = HashMap::<String, (usize, u32)>::new();
    let mut current = (0usize, 0u32);
    let mut count = 0;
    let (_, width) = partition(input, tmp, rules, chip, selected, |writers, record| {
        let addr = record.address;
        if labels.get(current.1 as usize).map(String::as_str) != Some(addr.key) {
            if labels.is_empty() {
                lane = addr.lane.to_owned();
            }
            current = match routes.get(addr.key) {
                Some(&route) => route,
                None => {
                    let route = (bucket(addr.key), u32::try_from(labels.len())?);
                    labels.push(addr.key.to_owned());
                    routes.insert(addr.key.to_owned(), route);
                    route
                }
            };
        }
        let out = &mut writers[current.0];
        out.write_all(&current.1.to_le_bytes())?;
        out.write_all(&addr.x.to_le_bytes())?;
        out.write_all(&addr.y.to_le_bytes())?;
        out.write_all(record.barcode.as_bytes())?;
        count += 1;
        Ok(())
    })?;
    Ok(TileParts {
        lane,
        count,
        width,
        labels,
    })
}

impl TileParts {
    pub(crate) fn buckets(&self) -> impl Iterator<Item = usize> {
        0..BUCKETS
    }

    /// Preserve the same lexical tile order and stable Y ties on both paths.
    pub(super) fn visit<'a>(
        &'a self,
        path: &Path,
        budget: usize,
        mut emit: impl FnMut(&'a str, Row<'_>) -> ResultBox<()>,
    ) -> ResultBox<()> {
        let stride = PREFIX + self.width;
        let bytes = usize::try_from(fs::metadata(path)?.len())?;
        let rows = bytes / stride;
        // Include grouping capacity and stable sort scratch.
        if rows <= budget / (stride + 3 * size_of::<Row>()) {
            let data = fs::read(path)?;
            fs::remove_file(path)?;
            for (label, mut group) in self.group(&data)? {
                if !group.is_sorted_by_key(|r| r.y) {
                    group.sort_by_key(|r| r.y);
                }
                for row in group {
                    emit(label, row)?;
                }
            }
            return Ok(());
        }
        eprintln!("External chip sort: {rows} records, {budget} byte workspace");
        let file = File::options().read(true).write(true).open(path)?;
        // The temporary ordinal follows first occurrence, not lexical order.
        // Rank labels once so comparisons need only two integer fields.
        let mut ids: Vec<_> = (0..self.labels.len()).collect();
        ids.sort_unstable_by_key(|&i| &self.labels[i]);
        let mut ranks = vec![0u32; ids.len()];
        for (rank, id) in ids.into_iter().enumerate() {
            ranks[id] = rank as u32;
        }
        let key = |row: &[u8]| {
            let id = u32::from_le_bytes(row[..4].try_into().unwrap()) as usize;
            // Invalid ordinals are rejected during decode.
            (
                ranks.get(id).copied().unwrap_or(u32::MAX),
                u32::from_le_bytes(row[8..12].try_into().unwrap()),
            )
        };
        external_sort::stable(file, stride, budget, key, |bytes| {
            let (label, row) = self.decode(bytes)?;
            emit(label, row)
        })?;
        fs::remove_file(path)?;
        Ok(())
    }

    fn decode<'a>(&self, row: &'a [u8]) -> ResultBox<(&str, Row<'a>)> {
        let index = u32::from_le_bytes(row[..4].try_into()?) as usize;
        let label = self.labels.get(index).ok_or("invalid partition tile")?;
        Ok((
            label,
            Row {
                x: u32::from_le_bytes(row[4..8].try_into()?),
                y: u32::from_le_bytes(row[8..12].try_into()?),
                barcode: std::str::from_utf8(&row[PREFIX..])?,
            },
        ))
    }

    fn group<'a>(&self, data: &'a [u8]) -> ResultBox<BTreeMap<&str, Vec<Row<'a>>>> {
        let mut groups = BTreeMap::<&str, Vec<Row<'_>>>::new();
        let rows = data.chunks_exact(PREFIX + self.width);
        if !rows.remainder().is_empty() {
            return Err("incomplete partition row".into());
        }
        for row in rows {
            let (label, record) = self.decode(row)?;
            groups.entry(label).or_default().push(record);
        }
        Ok(groups)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn external_and_grouped_tile_order_match() {
        let parts = TileParts {
            lane: String::new(),
            count: 4,
            width: 2,
            labels: vec!["z".to_owned(), "a".to_owned()],
        };
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join("bucket");
        let collect = |budget| {
            let mut file = File::create(&path).unwrap();
            for (id, x, y) in [(0u32, 3u32, 2u32), (1, 5, 2), (0, 1, 2), (1, 9, 0)] {
                for n in [id, x, y] {
                    file.write_all(&n.to_le_bytes()).unwrap();
                }
                file.write_all(b"AN").unwrap();
            }
            drop(file);
            let mut out = Vec::new();
            parts
                .visit(&path, budget, |label, row| {
                    out.push((label.to_string(), row.x));
                    Ok(())
                })
                .unwrap();
            out
        };
        let fast = collect(10000);
        assert_eq!(collect(24), fast);
        assert_eq!(fast.iter().map(|p| p.1).collect::<Vec<_>>(), [9, 5, 3, 1]);
    }
}
