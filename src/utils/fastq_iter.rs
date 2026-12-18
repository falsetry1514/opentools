// ------------------
// 1. std
// ------------------
use std::fs::File;
use std::io::{self, Read};
use std::path::Path;

// ------------------
// 2. external crates
// ------------------

use seq_io::fastq::{OwnedRecord, Reader as FastqReader, Record, RefRecord};

// ------------------
// 3. inner crate
// ------------------
use super::{error::AppError, position::Position};

pub fn open<P>(path: P) -> io::Result<FastqReader<Box<dyn Read>>>
where
    P: AsRef<Path>,
{
    open_with_progress(path.as_ref(), None)
}

pub(crate) fn open_with_progress(
    path: &Path,
    progress: Option<&indicatif::ProgressBar>,
) -> io::Result<FastqReader<Box<dyn Read>>> {
    let f = File::open(path)
        .map_err(|e| io::Error::new(e.kind(), format!("cannot open {}: {e}", path.display())))?;
    let input: Box<dyn Read> = match progress {
        Some(bar) => Box::new(bar.wrap_read(f)),
        None => Box::new(f),
    };
    let reader = crate::io::compression::by_magic(input)?;
    Ok(FastqReader::new(reader))
}

/// Lending iterator shared by spatial reads, sample reads and synchronized inputs.
/// A record borrows the decompression buffer until the next call.
pub(crate) trait FastqRecords {
    fn next_record(&mut self) -> Result<Option<seq_io::fastq::RefRecord<'_>>, AppError>;
}
impl<R: Read> FastqRecords for FastqReader<R> {
    fn next_record(&mut self) -> Result<Option<seq_io::fastq::RefRecord<'_>>, AppError> {
        Ok(self.next().transpose()?)
    }
}

pub(crate) struct Reads {
    pub r1: OwnedRecord,
    pub r2: Option<OwnedRecord>,
    pub index1: Option<OwnedRecord>,
    pub index2: Option<OwnedRecord>,
}

fn invalid(message: &str) -> AppError {
    AppError::InvalidInput(message.into())
}

pub(crate) fn id(head: &[u8]) -> &[u8] {
    head.split(u8::is_ascii_whitespace)
        .next()
        .unwrap_or_default()
}

fn same_pair(a: &[u8], b: &[u8]) -> bool {
    let (a, b) = (id(a), id(b));
    a == b || matches!((a.strip_suffix(b"/1"), b.strip_suffix(b"/2")), (Some(x),Some(y)) if x == y)
}

impl Reads {
    pub fn source(&self, p: &Position) -> &OwnedRecord {
        p.source(
            Some(&self.r1),
            self.r2.as_ref(),
            self.index1.as_ref(),
            self.index2.as_ref(),
        )
        .expect("validated FASTQ input")
    }

    pub fn append(&self, p: &Position, seq: &mut Vec<u8>, qual: &mut Vec<u8>) -> Option<()> {
        let read = self.source(p);
        p.append_read(&read.seq, &read.qual, seq, qual)
    }
}

type Input = FastqReader<Box<dyn Read>>;
type Records = [Option<OwnedRecord>; 4];

/// Read one synchronized set. Sampling can start with R2, I1 or I2 alone.
pub(crate) struct SynchronizedFastqs {
    inputs: [Option<Input>; 4],
}

impl SynchronizedFastqs {
    pub(crate) fn open(paths: [Option<&Path>; 4]) -> Result<Self, AppError> {
        Self::with_progress(paths, None)
    }
    pub(crate) fn with_progress(
        paths: [Option<&Path>; 4],
        progress: Option<&indicatif::ProgressBar>,
    ) -> Result<Self, AppError> {
        let mut inputs = [None, None, None, None];
        for (slot, path) in inputs.iter_mut().zip(paths) {
            *slot = path.map(|p| open_with_progress(p, progress)).transpose()?;
        }
        Ok(Self { inputs })
    }

    pub(crate) fn next_records(&mut self) -> Result<Option<Records>, AppError> {
        Ok(self
            .next_borrowed()?
            .map(|reads| reads.map(|read| read.map(|r| r.to_owned_record()))))
    }

    pub(crate) fn next_borrowed(&mut self) -> Result<Option<[Option<RefRecord<'_>>; 4]>, AppError> {
        let mut records = [None, None, None, None];
        let mut present = None;
        for (slot, input) in self.inputs.iter_mut().enumerate() {
            let Some(reader) = input else { continue };
            let record = reader.next_record()?;
            if present.is_some_and(|p| p != record.is_some()) {
                return Err(invalid(if slot == 1 {
                    "paired FASTQ record counts differ"
                } else {
                    "index FASTQ record counts differ"
                }));
            }
            present = Some(record.is_some());
            records[slot] = record;
        }
        if present != Some(true) {
            return Ok(None);
        }
        let [r1, r2, i1, i2] = &records;
        if let (Some(a), Some(b)) = (r1, r2)
            && !same_pair(a.head(), b.head())
        {
            return Err(invalid("paired FASTQ identifiers differ"));
        }
        let anchor = r1
            .as_ref()
            .or(r2.as_ref())
            .or(i1.as_ref())
            .or(i2.as_ref())
            .expect("one read");
        let name = id(anchor.head());
        let base = if r1.is_some() {
            name.strip_suffix(b"/1")
        } else if r2.is_some() {
            name.strip_suffix(b"/2")
        } else {
            None
        };
        for index in i1.iter().chain(i2.iter()) {
            let other = id(index.head());
            if other != name && Some(other) != base {
                return Err(invalid("index FASTQ identifiers differ"));
            }
        }
        Ok(Some(records))
    }
}

pub(crate) struct ReadPairs(SynchronizedFastqs);

impl ReadPairs {
    pub fn open(
        r1: &Path,
        r2: Option<&Path>,
        index1: Option<&Path>,
        index2: Option<&Path>,
    ) -> Result<Self, AppError> {
        Ok(Self(SynchronizedFastqs::open([
            Some(r1),
            r2,
            index1,
            index2,
        ])?))
    }
}

impl Iterator for ReadPairs {
    type Item = Result<Reads, AppError>;
    fn next(&mut self) -> Option<Self::Item> {
        self.0.next_records().transpose().map(|result| {
            let [r1, r2, index1, index2] = result?;
            Ok(Reads {
                r1: r1.expect("demux requires read1"),
                r2,
                index1,
                index2,
            })
        })
    }
}
