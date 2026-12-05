// ------------------
// 1. std
// ------------------
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::Path;

// ------------------
// 2. external crates
// ------------------
use flate2::bufread::MultiGzDecoder;
use seq_io::fastq::Reader as FastqReader;

// ------------------
// 3. inner crate
// ------------------
// (none)

pub fn open<P>(path: P) -> io::Result<FastqReader<Box<dyn Read>>>
where
    P: AsRef<Path>,
{
    let f = File::open(&path).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("cannot open {}: {e}", path.as_ref().display()),
        )
    })?;
    let buf = BufReader::with_capacity(64 * 1024, f);

    let reader: Box<dyn Read> = if path.as_ref().extension().and_then(|s| s.to_str()) == Some("gz")
    {
        Box::new(MultiGzDecoder::new(buf))
    } else {
        Box::new(buf)
    };

    Ok(FastqReader::new(reader))
}
