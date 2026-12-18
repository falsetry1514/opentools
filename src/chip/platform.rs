//! Validate input against the selected chip.

// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
use clap::ValueEnum;

// ------------------
// 3. inner crate
// ------------------
use super::geometry::ChipPatterns;

#[derive(Clone, Copy, Debug, ValueEnum, PartialEq, Eq, serde::Deserialize)]
pub enum ChipType {
    /// BCL run directory or a run-level FASTQ file. Add tile offsets once.
    #[value(name = "illumina-s4")]
    #[serde(rename = "illumina-s4")]
    IlluminaS4,
    /// One run-level FASTQ with global X/Y. Defaults to openst32bc.
    #[value(name = "genemind")]
    #[serde(rename = "genemind")]
    GeneMind,
    /// Run-level FASTQ with configurable lane and tile patterns. Supply offsets for tile-local X/Y.
    #[serde(rename = "custom")]
    Custom,
}

impl ChipType {
    pub fn name(self) -> &'static str {
        match self {
            Self::IlluminaS4 => "illumina-s4",
            Self::GeneMind => "genemind",
            Self::Custom => "custom",
        }
    }

    pub fn from_name(name: &str) -> Result<Self, String> {
        Self::from_str(name, false).map_err(|_| format!("unknown chip type {name}"))
    }

    pub(crate) fn validate_tile(
        rules: &ChipPatterns,
        lane: &str,
        label: &str,
    ) -> Result<(), String> {
        if lane.is_empty() {
            return Err("missing FASTQ lane".into());
        }
        rules.tile_id(lane, label).map(|_| ())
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
    use super::ChipType;

    #[test]
    fn fastq_and_table_match_selected_platform() {
        for (lane, label, table, chip) in [
            ("1", "1101", "11101", ChipType::IlluminaS4),
            ("4", "42678", "42678", ChipType::IlluminaS4),
            ("L01", "R001C045", "R001C045", ChipType::GeneMind),
        ] {
            let rules = chip.patterns().unwrap();
            ChipType::validate_tile(rules, lane, label).unwrap();
            rules.tile_id("", table).unwrap();
            assert_eq!(chip.parse_tile(label, lane).unwrap().id, table);
        }
    }

    #[test]
    fn reject_inconsistent_or_missing_lane_and_out_of_range_tiles() {
        for (lane, label) in [
            ("", "R001C045"),
            ("1", "21101"),
            ("1", "1679"),
            ("L01", "1101"),
            ("1", "R001C045"),
        ] {
            for chip in [ChipType::IlluminaS4, ChipType::GeneMind] {
                assert!(ChipType::validate_tile(chip.patterns().unwrap(), lane, label).is_err());
            }
        }
        assert!(
            ChipType::IlluminaS4
                .patterns()
                .unwrap()
                .tile_id("", "1101")
                .is_err()
        );
    }

    #[test]
    fn custom_requires_two_explicit_patterns() {
        let lane = ChipType::GeneMind.lane_pattern();
        let tile = ChipType::GeneMind.tile_pattern();
        assert!(ChipType::Custom.patterns().is_none());
        assert!(ChipType::Custom.parse_tile("R001C045", "L01").is_err());
        for (l, t) in [
            (None, None),
            (lane, None),
            (None, tile),
            (Some(" "), tile),
            (lane, Some("")),
        ] {
            assert!(ChipType::Custom.custom_patterns(l, t).is_err());
        }
        assert!(ChipType::Custom.custom_patterns(Some("["), tile).is_err());
        assert!(
            ChipType::Custom
                .custom_patterns(lane, Some("R[0-9]+"))
                .is_err()
        );
        assert!(ChipType::GeneMind.custom_patterns(lane, tile).is_err());
        let rules = ChipType::Custom.custom_patterns(lane, tile).unwrap();
        assert_eq!(ChipType::validate_tile(&rules, "L01", "R001C045"), Ok(()));
    }

    #[test]
    fn custom_patterns_take_precedence_over_builtin_formats() {
        let patterns = ChipType::Custom
            .custom_patterns(Some("[0-9]"), Some("(?P<row>[0-9]{2})(?P<col>[0-9]{2})"))
            .unwrap();
        assert_eq!(ChipType::validate_tile(&patterns, "9", "1101"), Ok(()));
        assert_eq!(ChipType::validate_tile(&patterns, "1", "1101"), Ok(()));
        assert!(ChipType::validate_tile(&patterns, "L01", "R001C045").is_err());
    }
}
