// ------------------
// 1. std
// ------------------
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
};

// ------------------
// 2. external crates
// ------------------
use flate2::bufread::MultiGzDecoder;

// ------------------
// 3. inner crate
// ------------------
use crate::utils::error::AppError;

pub(crate) fn by_magic(input: Box<dyn Read>) -> io::Result<Box<dyn Read>> {
    let mut buf = BufReader::with_capacity(64 * 1024, input);
    if buf.fill_buf()?.starts_with(&[31, 139]) {
        Ok(Box::new(MultiGzDecoder::new(buf)))
    } else {
        Ok(Box::new(buf))
    }
}
/// Open a plain-text or gzip-compressed input.  `-` means stdin.
pub fn open_text(path: &str) -> Result<Box<dyn BufRead>, AppError> {
    if path == "-" {
        return Ok(Box::new(BufReader::new(io::stdin())));
    }

    let file = File::open(path)?;
    let buf = BufReader::with_capacity(1 << 20, file);

    if path.ends_with(".gz") || path.ends_with(".bgz") || path.ends_with(".bgzf") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(buf))))
    } else {
        Ok(Box::new(buf))
    }
}
