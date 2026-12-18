// ------------------
// 1. std
// ------------------
use std::ops::Range;
use std::str::FromStr;

// ------------------
// 2. external crates
// ------------------
use thiserror::Error;

// ------------------
// 3. inner crate
// ------------------
// (none)

#[derive(Debug, Error, PartialEq)]
pub enum PositionError {
    #[error("Expected source:strand:start-stop, e.g. read2:-:6-end")]
    InvalidFormat,
    #[error("Invalid read/index specifier, must be 'read1', 'read2', 'index1', or 'index2'")]
    InvalidReadOrIndex,
    #[error("Invalid strand, must be '+' or '-'")]
    InvalidStrand,
    #[error("Invalid start position, must be integer 0..150")]
    InvalidStart,
    #[error("Invalid end position, must be integer 0..150 or 'end'")]
    InvalidEnd,
    #[error("End position must be greater than start position")]
    EndBeforeStart,
}

/// A zero-based, half-open sequence interval on a read or index.
#[derive(Debug, Copy, Clone)]
pub struct Position {
    /// false for index, true for read
    read_type: bool,
    /// false for read1, true for read2
    read_number: bool,
    /// false stand for positive, true stand for negative
    strand: bool,
    /// Range in 0..150
    start: usize,
    /// Exclusive end. None resolves to the length of each input record.
    end: Option<usize>,
}

/// Complement a single base. Unknown or ambiguous bases become `N`.
pub(crate) fn complement(b: &u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'T' | b't' => b'A',
        b'G' | b'g' => b'C',
        b'C' | b'c' => b'G',
        _ => b'N',
    }
}

impl Position {
    /// Select the same source for paths, open records and input validation.
    pub fn source<T>(&self, read1: T, read2: T, index1: T, index2: T) -> T {
        match (self.is_read(), self.is_first()) {
            (true, true) => read1,
            (true, false) => read2,
            (false, true) => index1,
            (false, false) => index2,
        }
    }

    /// Orient bases and quality together. Forward output preserves input case.
    pub fn append_read(
        &self,
        bases: &[u8],
        scores: &[u8],
        seq: &mut Vec<u8>,
        qual: &mut Vec<u8>,
    ) -> Option<()> {
        let range = self.read_range(bases.len())?;
        let scores = scores.get(range.clone())?;
        let bases = &bases[range];
        if self.is_revcomp() {
            seq.extend(bases.iter().rev().map(complement));
            qual.extend(scores.iter().rev());
        } else {
            seq.extend_from_slice(bases);
            qual.extend_from_slice(scores);
        }
        Some(())
    }

    /// Chip and sample keys use a stricter alphabet than demultiplexed reads.
    pub(crate) fn barcode<'a>(
        &self,
        seq: &[u8],
        width: &mut usize,
        out: &'a mut [u8; 64],
    ) -> Result<&'a [u8], String> {
        let bases = barcode_slice(*self, seq, width)?;
        self.orient_barcode(bases, out)
    }

    /// A fragment may be one base. The caller validates the concatenated width.
    pub(crate) fn barcode_fragment<'a>(
        &self,
        seq: &[u8],
        out: &'a mut [u8],
    ) -> Result<&'a [u8], String> {
        let range = self
            .read_range(seq.len())
            .ok_or_else(|| format!("{self} outside {} bp read", seq.len()))?;
        self.orient_barcode(&seq[range], out)
    }

    fn orient_barcode<'a>(&self, bases: &[u8], out: &'a mut [u8]) -> Result<&'a [u8], String> {
        let dest = out
            .get_mut(..bases.len())
            .ok_or("barcode exceeds 64 bases")?;

        for (i, base) in bases.iter().enumerate() {
            let base = base.to_ascii_uppercase();
            if !matches!(base, b'A' | b'C' | b'G' | b'T' | b'N') {
                return Err("invalid barcode".into());
            }

            if self.is_revcomp() {
                dest[bases.len() - 1 - i] = complement(&base);
            } else {
                dest[i] = base;
            }
        }
        Ok(dest)
    }

    pub fn new(
        read_type: bool,
        read_number: bool,
        strand: bool,
        start: usize,
        end: Option<usize>,
    ) -> Self {
        Self {
            read_type,
            read_number,
            strand,
            start,
            end,
        }
    }

    #[inline]
    pub fn is_index(&self) -> bool {
        !self.read_type
    }

    #[inline]
    pub fn is_read(&self) -> bool {
        self.read_type
    }

    #[inline]
    pub fn is_first(&self) -> bool {
        !self.read_number
    }

    #[inline]
    pub fn is_second(&self) -> bool {
        self.read_number
    }

    #[inline]
    pub fn is_index1(&self) -> bool {
        self.is_index() && self.is_first()
    }

    #[inline]
    pub fn is_index2(&self) -> bool {
        self.is_index() && self.is_second()
    }

    #[inline]
    pub fn is_read1(&self) -> bool {
        self.is_read() & self.is_first()
    }

    #[inline]
    pub fn is_read2(&self) -> bool {
        self.is_read() & self.is_second()
    }

    #[inline]
    pub fn is_revcomp(&self) -> bool {
        self.strand
    }

    #[inline]
    pub fn start(&self) -> usize {
        self.start
    }

    #[inline]
    pub fn end(&self) -> Option<usize> {
        self.end
    }

    /// A variable-width interval has no length until a record is available.
    #[inline]
    pub fn length(&self) -> Option<usize> {
        self.end.map(|end| end.saturating_sub(self.start))
    }

    /// Resolve an explicit or open-ended interval against this FASTQ record.
    pub fn read_range(&self, read_len: usize) -> Option<Range<usize>> {
        let end = self.end.unwrap_or(read_len);
        (self.start < end && end <= read_len).then_some(self.start..end)
    }

    pub fn fixed_length(&self) -> Result<usize, crate::utils::error::AppError> {
        self.length().ok_or_else(|| {
            crate::utils::error::AppError::InvalidInput(
                "A whitelist has no read length. Supply a numeric end for its barcode width."
                    .into(),
            )
        })
    }

    pub fn range(&self) -> Option<Range<usize>> {
        self.end.map(|end| self.start..end)
    }

    #[inline]
    pub fn safe_slice<'a, T>(&self, data: &'a [T]) -> &'a [T] {
        let start = self.start.min(data.len());
        let end = self.end.unwrap_or(data.len()).clamp(start, data.len());
        &data[start..end]
    }
}

// Dynamic end is resolved for every record. Chip/index keys still need one width.
pub fn barcode_slice<'a>(
    pos: Position,
    seq: &'a [u8],
    width: &mut usize,
) -> Result<&'a [u8], String> {
    let range = pos
        .read_range(seq.len())
        .ok_or_else(|| format!("{pos} outside {} bp read", seq.len()))?;

    if !(2..=64).contains(&range.len()) {
        return Err("Expected a barcode of 2 to 64 bases".into());
    }

    if *width != 0 && *width != range.len() {
        return Err(format!(
            "Mixed barcode widths: expected {}, got {}",
            width,
            range.len()
        ));
    }

    *width = range.len();

    Ok(&seq[range])
}

impl FromStr for Position {
    type Err = PositionError;

    /// Parse the string from std::io::input into Position
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        // split str into parts
        let parts: Vec<&str> = s.split(':').collect();
        if parts.len() != 3 {
            return Err(PositionError::InvalidFormat);
        }

        // split range
        let range_parts: Vec<&str> = parts[2].split('-').collect();
        if range_parts.len() != 2 {
            return Err(PositionError::InvalidFormat);
        }

        // read/index parsing
        let (read_type, read_number) = match parts[0].to_lowercase().as_str() {
            "read1" => (true, false),
            "read2" => (true, true),
            "index1" => (false, false),
            "index2" => (false, true),
            _ => {
                return Err(PositionError::InvalidReadOrIndex);
            }
        };

        // parse the part of strand in position string ( + or - )
        let strand = match parts[1] {
            "+" => false,
            "-" => true,
            _ => {
                return Err(PositionError::InvalidStrand);
            }
        };

        // parse the part of range in position string ( start-end )
        let start = match range_parts[0].parse::<usize>() {
            Err(_) => {
                return Err(PositionError::InvalidStart);
            }
            Ok(v) if v > 150 => {
                return Err(PositionError::InvalidStart);
            }
            Ok(v) => v,
        };
        let end = if range_parts[1].eq_ignore_ascii_case("end") {
            None
        } else {
            let value = range_parts[1]
                .parse::<usize>()
                .map_err(|_| PositionError::InvalidFormat)?;
            if value > 150 {
                return Err(PositionError::InvalidEnd);
            }
            if value <= start {
                return Err(PositionError::EndBeforeStart);
            }
            Some(value)
        };

        Ok(Self::new(read_type, read_number, strand, start, end))
    }
}

impl std::fmt::Display for Position {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let read_type = if self.is_index() { "index" } else { "read" };
        let read_number = if self.is_second() { '2' } else { '1' };
        let strand = if self.strand { '-' } else { '+' };
        write!(f, "{read_type}{read_number}:{strand}:{}-", self.start)?;
        match self.end {
            Some(end) => write!(f, "{end}"),
            None => f.write_str("end"),
        }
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
    use super::Position;

    #[test]
    fn numeric_150_is_distinct_from_record_end() {
        let fixed: Position = "read1:+:62-150".parse().unwrap();
        let dynamic: Position = "read1:+:62-END".parse().unwrap();
        assert_eq!(fixed.end(), Some(150));
        assert_eq!(fixed.range(), Some(62..150));
        assert_eq!(fixed.fixed_length().unwrap(), 88);
        assert_eq!(fixed.read_range(189), Some(62..150));
        assert_eq!(fixed.read_range(149), None);
        assert_eq!(fixed.to_string(), "read1:+:62-150");
        assert_eq!(dynamic.end(), None);
        assert_eq!(dynamic.range(), None);
        assert_eq!(dynamic.length(), None);
        assert!(dynamic.fixed_length().is_err());
        assert_eq!(dynamic.to_string(), "read1:+:62-end");
        for size in [62, 63, 149, 150, 189] {
            assert_eq!(dynamic.read_range(size), (size > 62).then_some(62..size));
        }
    }

    #[test]
    fn open_slice_uses_each_record_and_handles_short_reads() {
        let pos = Position::new(true, false, false, 2, None);
        assert_eq!(pos.safe_slice(b"A"), b"");
        assert_eq!(pos.safe_slice(b"AAC"), b"C");
        assert_eq!(pos.safe_slice(b"AACGT"), b"CGT");
        assert_eq!(pos.read_range(1), None);
    }
}

impl<'de> serde::Deserialize<'de> for Position {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let text = <String as serde::Deserialize>::deserialize(d)?;
        text.parse().map_err(serde::de::Error::custom)
    }
}
