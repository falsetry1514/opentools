//! A spot is identified within its chip by the numeric tile and raw integer XY.
// ------------------
// 1. std
// ------------------
use std::io;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
// (none)

pub const ENCODING: &str = "tile20_x22_y22";
const XY_BITS: u32 = 22;
const XY_LIMIT: u32 = 1 << XY_BITS;

fn validate(x: u32, y: u32) -> io::Result<()> {
    if x >= XY_LIMIT || y >= XY_LIMIT {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("raw XY ({x},{y}) exceed the 22-bit spot_id range"),
        ));
    }
    Ok(())
}

pub fn encode(tile_id: u32, x: u32, y: u32) -> io::Result<u64> {
    if tile_id >= 1 << 20 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "tile_id exceeds the 20-bit spot_id range",
        ));
    }
    validate(x, y)?;
    Ok((u64::from(tile_id) << 44) | (u64::from(x) << XY_BITS) | u64::from(y))
}

pub(crate) fn decode(spot: u64) -> (u32, u32, u32) {
    let mask = XY_LIMIT - 1;
    (
        (spot >> (2 * XY_BITS)) as u32,
        (spot >> XY_BITS) as u32 & mask,
        spot as u32 & mask,
    )
}

// Both writers emit a single run per tile with nondecreasing Y. Keep the last
// Y plus one at each X, so even nonadjacent duplicates in a row are detected.
#[derive(Default)]
pub(crate) struct UniqueXY {
    last: Vec<u32>,
}
impl UniqueXY {
    pub fn reset(&mut self) {
        self.last.clear();
    }
    pub fn check(&mut self, x: u32, y: u32) -> io::Result<()> {
        validate(x, y)?;
        let i = x as usize;
        if i >= self.last.len() {
            self.last.resize(i + 1, 0);
        }
        if self.last[i] == y + 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("duplicate spot XY ({x},{y})"),
            ));
        }
        self.last[i] = y + 1;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn spot_id_limits() {
        assert_eq!(encode(0, 0, 0).unwrap(), 0);
        assert_eq!(
            encode((1 << 20) - 1, XY_LIMIT - 1, XY_LIMIT - 1).unwrap(),
            u64::MAX
        );
        assert_eq!(
            decode(u64::MAX),
            ((1 << 20) - 1, XY_LIMIT - 1, XY_LIMIT - 1)
        );
        assert!(encode(1 << 20, 0, 0).is_err());
        assert!(encode(0, XY_LIMIT, 0).is_err());
        assert!(encode(0, 0, XY_LIMIT).is_err());
        let id = encode(999999, 123, 456).unwrap();
        assert_eq!(
            (id >> 44, (id >> 22) & 0x3fffff, id & 0x3fffff),
            (999999, 123, 456)
        );
    }
}
