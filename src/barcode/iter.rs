// ------------------
// 1. std
// ------------------
use std::borrow::Cow;
use std::collections::HashSet;
use std::io::{Read, Write};

// ------------------
// 2. external crates
// ------------------
use seq_io::fastq::{Reader, Record};

// ------------------
// 3. inner crate
// ------------------
use crate::utils::{error::AppError, position::Position};

/// Complement a single base. Unknown/IUPAC/lowercase characters become `N`.
pub(crate) fn complement(b: &u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'T' | b't' => b'A',
        b'G' | b'g' => b'C',
        b'C' | b'c' => b'G',
        _ => b'N',
    }
}

pub(crate) fn parse_id(id: &str) -> Result<(&str, &str, &str, &str), AppError> {
    let mut parts = id.splitn(7, ':');
    match (parts.nth(3), parts.next(), parts.next(), parts.next()) {
        (Some(lane), Some(tile), Some(x), Some(y)) => Ok((lane, tile, x, y)),
        _ => Err(AppError::InvalidInput(format!(
            "invalid FASTQ id (expected lane:tile:x:y colon fields): {id}"
        ))),
    }
}

pub fn process_sequence(seq: &[u8], revcomp: bool) -> Cow<'_, str> {
    if revcomp {
        let sequence: String = seq
            .iter()
            .rev()
            .map(|base| char::from(complement(base)))
            .collect();

        Cow::Owned(sequence)
    } else {
        String::from_utf8_lossy(seq)
    }
}

pub struct BarcodesIter<'a, R: Read> {
    inner: Reader<R>,
    pos: &'a Position,
}

impl<'a, R: Read> BarcodesIter<'a, R> {
    #[inline]
    pub fn new(inner: Reader<R>, pos: &'a Position) -> Self {
        Self { inner, pos }
    }

    #[inline]
    pub fn pos(&self) -> &Position {
        &self.pos
    }

    pub fn inner(&mut self) -> &mut Reader<R> {
        &mut self.inner
    }

    fn for_each_barcode<F>(inner: &mut Reader<R>, pos: &Position, mut f: F) -> Result<(), AppError>
    where
        F: FnMut(BarcodeRecord) -> Result<(), AppError>,
    {
        while let Some(rec) = inner.next() {
            let rec = rec?;
            let id = rec
                .id()
                .map_err(|e| AppError::InvalidInput(format!("invalid UTF-8 in FASTQ id: {e}")))?;
            let (lane, tile, x_pos, y_pos) = parse_id(id)?;

            if rec.seq().len() < pos.end() || rec.qual().len() < pos.end() {
                return Err(AppError::BarcodeRangeOutOfBounds {
                    start: pos.start(),
                    end: pos.end(),
                    read_len: rec.seq().len().min(rec.qual().len()),
                    read_id: id.to_string(),
                });
            }

            let seq = pos.safe_slice(rec.seq());
            f(BarcodeRecord::new(
                seq,
                lane,
                tile,
                x_pos,
                y_pos,
                pos.is_revcomp(),
            ))?;
        }
        Ok(())
    }

    /// Extract every barcode.
    pub fn extract_chip_barcodes<W: Write>(mut self, mut writer: W) -> Result<u64, AppError> {
        let mut total_count: u64 = 0;
        let mut buffer = Vec::with_capacity(1000);

        Self::for_each_barcode(&mut self.inner, self.pos, |br| {
            total_count += 1;
            buffer.push(format!(
                "{}{}\t{}\t{}\t{}",
                br.lane(),
                br.tile(),
                br.x_pos(),
                br.y_pos(),
                br.process_sequence()
            ));

            if buffer.len() >= 1000 {
                for line in &buffer {
                    writer.write_all(line.as_bytes())?;
                    writer.write_all(b"\n")?;
                }
                buffer.clear();
            }
            Ok(())
        })?;

        for line in &buffer {
            writer.write_all(line.as_bytes())?;
            writer.write_all(b"\n")?;
        }
        writer.flush()?;

        Ok(total_count)
    }

    pub fn extract_sample_barcodes(mut self, capacity: usize) -> Result<HashSet<String>, AppError> {
        let mut barcode_set = HashSet::new();
        let mut unique_barcode_num = 0;

        Self::for_each_barcode(&mut self.inner, self.pos, |br| {
            if barcode_set.insert(br.process_sequence().into_owned()) {
                unique_barcode_num += 1;
                if capacity != 0 && unique_barcode_num >= capacity {
                    return Err(AppError::EarlyStop);
                }
            }
            Ok(())
        })
        .or_else(|e| {
            if matches!(e, AppError::EarlyStop) {
                Ok(())
            } else {
                Err(e)
            }
        })?;

        Ok(barcode_set)
    }
}

impl<'a, R: Read> Iterator for BarcodesIter<'a, R> {
    type Item = Result<String, AppError>;

    fn next(&mut self) -> Option<Self::Item> {
        let rec = match self.inner.next() {
            Some(Ok(rec)) => rec,
            Some(Err(e)) => {
                return Some(Err(e.into()));
            }
            None => {
                return None;
            }
        };

        let id = match rec.id() {
            Ok(id) => id,
            Err(e) => {
                return Some(Err(AppError::InvalidInput(format!(
                    "invalid UTF-8 in FASTQ id: {e}"
                ))));
            }
        };
        let (lane, tile, x_pos, y_pos) = match parse_id(id) {
            Ok(v) => v,
            Err(e) => {
                return Some(Err(e));
            }
        };
        if rec.seq().len() < self.pos.end() || rec.qual().len() < self.pos.end() {
            return Some(Err(AppError::BarcodeRangeOutOfBounds {
                start: self.pos.start(),
                end: self.pos.end(),
                read_len: rec.seq().len().min(rec.qual().len()),
                read_id: id.to_string(),
            }));
        }
        let seq = self.pos.safe_slice(rec.seq());

        Some(Ok(BarcodeRecord::new(
            seq,
            lane,
            tile,
            x_pos,
            y_pos,
            self.pos.is_revcomp(),
        )
        .process_sequence()
        .into_owned()))
    }
}

pub struct BarcodeRecord<'a> {
    seq: &'a [u8],
    lane: &'a str,
    tile: &'a str,
    x: &'a str,
    y: &'a str,
    revcomp: bool,
}

impl<'a> BarcodeRecord<'a> {
    #[inline]
    pub fn new(
        seq: &'a [u8],
        lane: &'a str,
        tile: &'a str,
        x: &'a str,
        y: &'a str,
        revcomp: bool,
    ) -> Self {
        Self {
            seq,
            lane,
            tile,
            x,
            y,
            revcomp,
        }
    }

    #[inline]
    pub fn seq(&self) -> &[u8] {
        self.seq
    }

    #[inline]
    pub fn lane(&self) -> &str {
        self.lane
    }

    #[inline]
    pub fn tile(&self) -> &str {
        self.tile
    }

    #[inline]
    pub fn x_pos(&self) -> &str {
        self.x
    }

    #[inline]
    pub fn y_pos(&self) -> &str {
        self.y
    }

    #[inline]
    pub fn revcomp(&self) -> bool {
        self.revcomp
    }

    pub fn process_sequence(&self) -> Cow<'_, str> {
        process_sequence(self.seq, self.revcomp)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seq_io::fastq::Reader;
    use std::io::Cursor;

    fn test_fastq() -> String {
        // Valid, N-containing, low-quality, and duplicate-position reads.
        let id = |x: &str, y: &str| format!("@A00199:1715:AH2WCGDSXG:3:1101:{x}:{y} 1:N:0:ACGT");
        let mut s = String::new();
        s.push_str(&format!("{}\nACGTACGT\n+\nIIIIIIII\n", id("1000", "2000")));
        s.push_str(&format!("{}\nACGTNCGT\n+\nIIIIIIII\n", id("1001", "2001")));
        s.push_str(&format!("{}\nACGTACGT\n+\nIIII!III\n", id("1002", "2002")));
        s.push_str(&format!("{}\nTTTTTTTT\n+\nIIIIIIII\n", id("1000", "2000")));
        s
    }

    fn run() -> (u64, String) {
        let pos = Position::new(true, false, false, 0, 8);
        let reader = Reader::new(Cursor::new(test_fastq().into_bytes()));
        let iter = BarcodesIter::new(reader, &pos);
        let mut out = Vec::new();
        let count = iter.extract_chip_barcodes(&mut out).unwrap();
        (count, String::from_utf8(out).unwrap())
    }

    #[test]
    fn extract_chip_barcodes_keeps_every_read() {
        let (count, out) = run();
        assert_eq!(count, 4);
        assert_eq!(out.lines().count(), 4);
        assert!(out.contains("ACGTNCGT"));
        assert!(out.contains("TTTTTTTT"));
    }

    #[test]
    fn short_read_is_an_error() {
        let id = "@A00199:1715:AH2WCGDSXG:3:1101:1000:2000 1:N:0:ACGT";
        let fastq = format!("{id}\nACGT\n+\nIIII\n");
        let pos = Position::new(true, false, false, 0, 8);
        let reader = Reader::new(Cursor::new(fastq.into_bytes()));
        let err = BarcodesIter::new(reader, &pos)
            .extract_chip_barcodes(Vec::new())
            .unwrap_err();
        assert!(err.to_string().contains("exceeds sequence length"));
    }
}
