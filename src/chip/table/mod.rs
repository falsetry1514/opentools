//! Open a chip directory or its indexed barcodes.txt.gz using the adjacent chip.json.

// ------------------
// 1. std
// ------------------
use std::collections::HashSet;

use std::path::{Path, PathBuf};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::chip::{Chip, ChipType, manifest::ChipManifest, spot_id};

use crate::utils::error::ResultBox;

mod reader;
mod region;
pub(crate) use reader::TileCounts;
mod tabix;
pub(crate) use region::{Region, RegionTile};
pub(crate) use tabix::ChipReader;

/// An indexed four-column chip with a matching v4 manifest.
pub(crate) struct ChipTable {
    pub path: PathBuf,
    pub chip: Chip,
    pub info: ChipManifest,
}

impl ChipTable {
    pub(crate) fn input_paths(&self) -> [PathBuf; 3] {
        [
            self.path.clone(),
            self.path.with_file_name("chip.json"),
            self.path.with_file_name("barcodes.txt.gz.tbi"),
        ]
    }

    pub(crate) fn open(input: &Path) -> ResultBox<Self> {
        let path = if input.is_dir() {
            input.join("barcodes.txt.gz")
        } else {
            input.to_owned()
        };
        if path
            .file_name()
            .is_none_or(|name| name != "barcodes.txt.gz")
        {
            return Err(
                "expected a chip directory or barcodes.txt.gz with adjacent chip.json".into(),
            );
        }
        let sidecar = path.with_file_name("chip.json");
        if !sidecar.is_file() {
            return Err(format!(
                "missing {}. Supply a complete build-chip directory",
                sidecar.display()
            )
            .into());
        }
        let info = ChipManifest::read(&sidecar)?;
        if info.version != ChipManifest::VERSION
            || info.columns != ChipManifest::COLUMNS
            || info.spot_id_encoding != spot_id::ENCODING
        {
            return Err(
                "expected a version 4 chip with four columns and tile20_x22_y22 spot IDs".into(),
            );
        }
        if info.coordinate_space.is_none()
            || info.barcode_pos.is_none()
            || (info.chip_type() == ChipType::IlluminaS4 && !info.is_local())
            || (info.chip_type() == ChipType::GeneMind && info.is_local())
        {
            return Err("incomplete or inconsistent chip.json".into());
        }
        if !path.is_file() {
            return Err(format!("missing chip table {}", path.display()).into());
        }
        let chip = Chip::from_manifest(&info)?;
        Ok(Self { path, chip, info })
    }

    pub(crate) fn open_for_export(input: &Path) -> ResultBox<Self> {
        let table = Self::open(input)?;
        if table.info.is_local() {
            let mut names = HashSet::new();
            for tile in table.info.tiles.values() {
                tile.dx.ok_or("missing tile dx")?;
                tile.dy.ok_or("missing tile dy")?;
                if !names.insert(&tile.name) {
                    return Err("duplicate tile name".into());
                }
            }
        }
        Ok(table)
    }
}

#[inline]
pub(crate) fn barcode<'a>(row: &'a [u8], tile: &str, width: usize) -> ResultBox<&'a str> {
    Ok(parse_row(row, tile, width)?.barcode)
}

pub(crate) struct ChipRow<'a> {
    x: &'a [u8],
    y: &'a [u8],
    pub(crate) barcode: &'a str,
}
impl ChipRow<'_> {
    pub(crate) fn coordinates(&self) -> ResultBox<(u32, u32)> {
        Ok((
            std::str::from_utf8(self.x)?.parse()?,
            std::str::from_utf8(self.y)?.parse()?,
        ))
    }
}

#[inline]
pub(crate) fn parse_row<'a>(row: &'a [u8], tile: &str, width: usize) -> ResultBox<ChipRow<'a>> {
    // v4 stores the fixed-width barcode last. Validate all four fields,
    // without parsing coordinates or allocating a new record.
    let start = row.len().checked_sub(width + 1).ok_or("short chip row")?;
    let (prefix, tail) = row.split_at(start);
    let coords = prefix
        .strip_prefix(tile.as_bytes())
        .and_then(|s| s.strip_prefix(b"\t"))
        .ok_or("invalid chip tile")?;
    let mut fields = coords.split(|&b| b == b'\t');
    let x = fields.next().unwrap_or_default();
    let y = fields.next().ok_or("missing chip coordinate")?;
    if tail[0] != b'\t' || tail[1..].contains(&b'\t') || fields.next().is_some() {
        return Err(format!("invalid chip columns or barcode width in tile {tile}").into());
    }
    Ok(ChipRow {
        x,
        y,
        barcode: std::str::from_utf8(&tail[1..])?,
    })
}

#[cfg(test)]
mod tests {
    use super::{barcode, parse_row};

    #[test]
    fn only_export_requires_numeric_coordinates() {
        let row = parse_row(b"R001C004\t123\t456\tACNT", "R001C004", 4).unwrap();
        assert_eq!(row.coordinates().unwrap(), (123, 456));
        assert_eq!(row.barcode, "ACNT");
        let raw = b"11101\tx\t456\tACNT";
        assert_eq!(barcode(raw, "11101", 4).unwrap(), "ACNT");
        assert!(parse_row(raw, "11101", 4).unwrap().coordinates().is_err());
    }

    #[test]
    fn reads_four_fields_with_fixed_barcode_width() {
        assert_eq!(barcode(b"32604\t0\t25\tACNT", "32604", 4).unwrap(), "ACNT");
        for line in [
            b"32605\t0\t25\tACNT".as_slice(),
            b"32604\t0\t25\tACN",
            b"32604\t0\t25\tACNTA",
            b"32604\t0\t25\tACNT\t1345",
            b"32604\t25\tACNT",
            b"",
        ] {
            assert!(barcode(line, "32604", 4).is_err());
        }
    }
}
