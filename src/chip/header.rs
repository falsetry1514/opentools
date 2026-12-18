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
use crate::utils::error::AppError;

/// Normalize both 1:1101 and 1:11101 before filtering, partitioning or indexing.
pub(super) fn tile_key(lane: &str, tile: &str) -> Result<[u8; 5], &'static str> {
    if !matches!(lane, "1" | "2" | "3" | "4")
        || !matches!(tile.len(), 4 | 5)
        || !tile.bytes().all(|b| b.is_ascii_digit())
    {
        return Err("invalid S4 lane or tile");
    }

    if tile.len() == 5 && !tile.starts_with(lane) {
        return Err("mixed lane and tile ID");
    }

    let mut key = [0u8; 5];
    key[0] = lane.as_bytes()[0];
    key[1..].copy_from_slice(&tile.as_bytes()[tile.len() - 4..]);

    Ok(key)
}

fn valid_label(s: &str) -> bool {
    !s.is_empty()
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
}

/// Borrow the header fields, even when the instrument prefix contains colons.
pub struct Header<'a> {
    pub run: &'a str,
    pub lane: &'a str,
    pub tile: &'a str,
    pub x: &'a str,
    pub y: &'a str,
}

impl<'a> Header<'a> {
    pub fn parse(id: &'a str) -> Result<Self, AppError> {
        let mut fields = id.rsplitn(5, ':');
        let (Some(y), Some(x), Some(tile), Some(lane), Some(run)) = (
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
        ) else {
            return Err(AppError::InvalidInput(format!(
                "expected FASTQ header ending in lane:tile:x:y at {id}"
            )));
        };
        Ok(Self {
            run,
            lane,
            tile,
            x,
            y,
        })
    }

    pub fn coordinates(&self) -> Result<(u32, u32), AppError> {
        self.x
            .parse()
            .and_then(|x| self.y.parse().map(|y| (x, y)))
            .map_err(|_| AppError::InvalidInput("invalid FASTQ coordinates".into()))
    }
}

pub(crate) struct Address<'a> {
    pub lane: &'a str,
    pub key: &'a str,
    pub x: u32,
    pub y: u32,
}

/// Track one run across files. Only S4 permits multiple lanes per build.
#[derive(Default)]
pub(crate) struct RunIdentity {
    run: Option<String>,
    lane: Option<String>,
}

impl ChipType {
    pub(crate) fn parse_header<'a>(
        self,
        id: &'a str,
        run: &mut RunIdentity,
        buffer: &'a mut [u8; 5],
    ) -> Result<Address<'a>, AppError> {
        let header = Header::parse(id)?;
        if run.run.get_or_insert_with(|| header.run.to_owned()) != header.run {
            return Err(AppError::InvalidInput(
                "mixed flow cells in FASTQ input".into(),
            ));
        }
        let key = match self {
            ChipType::IlluminaS4 => {
                *buffer = tile_key(header.lane, header.tile)
                    .map_err(|e| AppError::InvalidInput(e.into()))?;
                std::str::from_utf8(buffer).expect("ASCII S4 key")
            }
            ChipType::GeneMind | ChipType::Custom => {
                if !valid_label(header.lane)
                    || !valid_label(header.tile)
                    || run.lane.get_or_insert_with(|| header.lane.to_owned()) != header.lane
                {
                    return Err(AppError::InvalidInput(format!(
                        "invalid header or mixed lanes at {id}"
                    )));
                }
                header.tile
            }
        };
        let (x, y) = header.coordinates()?;
        Ok(Address {
            lane: header.lane,
            key,
            x,
            y,
        })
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
    fn identity_is_scoped_to_run_and_platform() {
        let mut buf = [0; 5];
        let mut run = RunIdentity::default();
        let s4 = ChipType::IlluminaS4;
        for (id, key) in [
            ("instrument:run:flow:1:1101:5:6", "11101"),
            ("instrument:run:flow:2:21101:5:6", "21101"),
        ] {
            assert_eq!(s4.parse_header(id, &mut run, &mut buf).unwrap().key, key);
        }
        assert!(
            s4.parse_header("instrument:run:other:2:1101:5:6", &mut run, &mut buf)
                .is_err()
        );
        let mut run = RunIdentity::default();
        let custom = ChipType::Custom;
        assert_eq!(
            custom
                .parse_header("run:Z1:A1B2:5:6", &mut run, &mut buf)
                .unwrap()
                .key,
            "A1B2"
        );
        assert!(
            custom
                .parse_header("run:Z2:A1B2:5:6", &mut run, &mut buf)
                .is_err()
        );
    }
}
