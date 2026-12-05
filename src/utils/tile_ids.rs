// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
// (none)

/// Validate an Illumina S4 tile id (the layout used by this toolbox).
///
/// A tile id is `lane * 10000 + surface * 1000 + swath * 100 + tile`, where
/// lane is 1..=4, surface is 1..=2, swath is 1..=6 and tile is 1..=78.
/// This is exactly the 3744-tile S4 layout; no other layout is accepted.
pub fn is_valid_tile_id(value: &str) -> Result<u64, String> {
    let tile_id: u64 = value
        .parse()
        .map_err(|_| format!("`{value}` is not a valid integer tile id"))?;

    let lane = tile_id / 10000;
    let remainder = tile_id % 10000;
    let surface = remainder / 1000;
    let swath = (remainder / 100) % 10;
    let tile = remainder % 100;

    if (1..=4).contains(&lane)
        && (1..=2).contains(&surface)
        && (1..=6).contains(&swath)
        && (1..=78).contains(&tile)
    {
        Ok(tile_id)
    } else {
        Err(format!(
            "tile_id {tile_id} is outside the Illumina S4 layout \
             (expected lane 1-4, surface 1-2, swath 1-6, tile 1-78)"
        ))
    }
}

/// Accept `3_2604` or `32604` and normalise to the `lane_tile` form used by
/// RunInfo.xml and the per-tile FASTQ directories.
pub(crate) fn normalize_tile_id(value: &str) -> Result<String, String> {
    let value = value.trim();
    let (lane, tile) = match value.split_once('_') {
        Some(pair) => pair,
        None if value.len() == 5 && value.bytes().all(|b| b.is_ascii_digit()) => value.split_at(1),
        None => {
            return Err(format!(
                "invalid tile id '{value}', expected e.g. 3_2604 or 32604"
            ));
        }
    };

    if !matches!(lane, "1" | "2" | "3" | "4") {
        return Err(format!(
            "invalid lane '{lane}' in tile id '{value}' (expected 1-4)"
        ));
    }
    if tile.len() != 4 || !tile.chars().all(|c| c.is_ascii_digit()) {
        return Err(format!("invalid tile number '{tile}' in tile id '{value}'"));
    }

    let numeric = format!("{lane}{tile}");
    is_valid_tile_id(&numeric)?;
    Ok(format!("{lane}_{tile}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn accepts_s4_tile_ids() {
        assert_eq!(is_valid_tile_id("11101").unwrap(), 11101);
        assert_eq!(is_valid_tile_id("32604").unwrap(), 32604);
        assert_eq!(is_valid_tile_id("42678").unwrap(), 42678);
    }

    #[test]
    fn rejects_non_s4_tile_ids() {
        assert!(is_valid_tile_id("51101").is_err()); // lane 5
        assert!(is_valid_tile_id("13101").is_err()); // surface 3
        assert!(is_valid_tile_id("11701").is_err()); // swath 7
        assert!(is_valid_tile_id("11179").is_err()); // tile 79
        assert!(is_valid_tile_id("abc").is_err());
    }
}
