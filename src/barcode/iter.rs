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
use crate::chip::header::Header;
use crate::utils::position::complement;
use crate::utils::{error::AppError, fastq_iter::FastqRecords, position::Position};

/// Valid until the next read. Sample FASTQs do not need a spatial header.
pub struct ReadView<'a> {
    record: seq_io::fastq::RefRecord<'a>,
    pos: Position,
}
impl<'a> ReadView<'a> {
    pub fn id(&self) -> Result<&str, AppError> {
        self.record
            .id()
            .map_err(|e| AppError::InvalidInput(format!("invalid FASTQ id: {e}")))
    }

    pub fn sequence(&self) -> &[u8] {
        self.record.seq()
    }

    pub fn quality(&self) -> &[u8] {
        self.record.qual()
    }

    pub fn barcode<'b>(
        &self,
        width: &mut usize,
        out: &'b mut [u8; 64],
    ) -> Result<&'b [u8], AppError> {
        self.pos
            .barcode(self.record.seq(), width, out)
            .map_err(|e| {
                AppError::InvalidInput(format!(
                    "{e} at {}",
                    String::from_utf8_lossy(self.record.head())
                ))
            })
    }

    fn spatial(&self) -> Result<BarcodeRecord<'_>, AppError> {
        let id = self.id()?;
        let header = Header::parse(id)?;
        let read_len = self.record.seq().len().min(self.record.qual().len());
        let range =
            self.pos
                .read_range(read_len)
                .ok_or_else(|| AppError::BarcodeRangeOutOfBounds {
                    start: self.pos.start(),
                    end: self.pos.end().unwrap_or(self.record.seq().len()),
                    read_len,
                    read_id: id.to_owned(),
                })?;
        Ok(BarcodeRecord::new(
            &self.record.seq()[range],
            header.lane,
            header.tile,
            header.x,
            header.y,
            self.pos.is_revcomp(),
        ))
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

    pub fn next_read(&mut self) -> Result<Option<ReadView<'_>>, AppError> {
        let Some(rec) = self.inner.next_record()? else {
            return Ok(None);
        };
        Ok(Some(ReadView {
            record: rec,
            pos: *self.pos,
        }))
    }

    fn for_each_barcode<F>(&mut self, mut f: F) -> Result<(), AppError>
    where
        F: FnMut(BarcodeRecord) -> Result<(), AppError>,
    {
        while let Some(read) = self.next_read()? {
            f(read.spatial()?)?;
        }
        Ok(())
    }

    /// Extract every barcode.
    pub fn extract_chip_barcodes<W: Write>(
        mut self,
        mut writer: W,
        width: usize,
    ) -> Result<u64, AppError> {
        let mut total_count: u64 = 0;
        let mut buffer = Vec::with_capacity(1000);

        self.for_each_barcode(|br| {
            if br.seq.len() != width {
                return Err(AppError::InvalidInput("Mixed chip barcode widths".into()));
            }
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

    pub fn extract_sample_barcodes(self, capacity: usize) -> Result<HashSet<String>, AppError> {
        self.sample_keys(capacity).map(|(keys, _)| keys)
    }

    pub(crate) fn sample_keys(
        mut self,
        limit: usize,
    ) -> Result<(HashSet<String>, usize), AppError> {
        let mut width = 0;
        let mut keys = HashSet::new();
        let mut buf = [0; 64];
        while let Some(read) = self.next_read()? {
            let barcode = read.barcode(&mut width, &mut buf)?;
            let key = std::str::from_utf8(barcode).expect("validated nucleotide alphabet");
            if !keys.contains(key) {
                keys.insert(key.to_owned());
            }
            if keys.len() == limit {
                break;
            }
        }
        Ok((keys, width))
    }
}

impl<'a, R: Read> Iterator for BarcodesIter<'a, R> {
    type Item = Result<String, AppError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_read()
            .transpose()
            .map(|view| Ok(view?.spatial()?.process_sequence().into_owned()))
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
    // ------------------
    // 1. std
    // ------------------
    use std::io::Cursor;

    // ------------------
    // 2. external crates
    // ------------------
    use seq_io::fastq::Reader;

    // ------------------
    // 3. inner crate
    // ------------------
    use super::*;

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
        let pos = Position::new(true, false, false, 0, Some(8));
        let reader = Reader::new(Cursor::new(test_fastq().into_bytes()));
        let iter = BarcodesIter::new(reader, &pos);
        let mut out = Vec::new();
        let count = iter
            .extract_chip_barcodes(&mut out, pos.fixed_length().unwrap())
            .unwrap();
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
        let pos = Position::new(true, false, false, 0, Some(8));
        let reader = Reader::new(Cursor::new(fastq.into_bytes()));
        let err = BarcodesIter::new(reader, &pos)
            .extract_chip_barcodes(Vec::new(), pos.fixed_length().unwrap())
            .unwrap_err();
        assert!(err.to_string().contains("exceeds sequence length"));
    }

    #[test]
    fn sample_view_orients_qualities_and_checks_dynamic_width() {
        let data = b"@sample\nTacgN\n+\n12345\n@next\nTACG\n+\n1234\n";
        let pos: Position = "read1:-:1-end".parse().unwrap();
        let mut iter = BarcodesIter::new(Reader::new(Cursor::new(data)), &pos);
        let mut width = 0;
        let mut buf = [0; 64];
        let read = iter.next_read().unwrap().unwrap();
        assert_eq!(read.barcode(&mut width, &mut buf).unwrap(), b"NCGT");
        let (mut bases, mut quals) = (Vec::new(), Vec::new());
        pos.append_read(read.sequence(), read.quality(), &mut bases, &mut quals)
            .unwrap();
        assert_eq!(bases, b"NCGT");
        assert_eq!(quals, b"5432");
        let next = iter.next_read().unwrap().unwrap();
        assert!(next.barcode(&mut width, &mut buf).is_err());
    }
}
