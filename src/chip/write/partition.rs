// ------------------
// 1. std
// ------------------
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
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
    utils,
};

const BUCKETS: usize = 128;
use crate::utils::error::ResultBox;
type Writer = BufWriter<File>;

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

    for i in 0..BUCKETS {
        writers.push(BufWriter::with_capacity(
            131072,
            File::create(tmp.join(i.to_string()))?,
        ));
    }

    let bar = progress::bytes("Partition FASTQ", input.size()?);
    reader.read(input, &bar, |record| write(&mut writers, record))?;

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

    pub(crate) fn group<'a>(
        &'a self,
        data: &'a [u8],
    ) -> ResultBox<BTreeMap<&'a str, Vec<Row<'a>>>> {
        let mut groups = BTreeMap::<&str, Vec<Row<'_>>>::new();
        let rows = data.chunks_exact(PREFIX + self.width);
        if !rows.remainder().is_empty() {
            return Err("incomplete partition row".into());
        }
        for row in rows {
            let index = u32::from_le_bytes(row[..4].try_into()?) as usize;
            let label = self.labels.get(index).ok_or("invalid partition tile")?;
            groups.entry(label).or_default().push(Row {
                x: u32::from_le_bytes(row[4..8].try_into()?),
                y: u32::from_le_bytes(row[8..12].try_into()?),
                barcode: std::str::from_utf8(&row[PREFIX..])?,
            });
        }
        Ok(groups)
    }
}
