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

#[cfg(test)]
mod tests {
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
