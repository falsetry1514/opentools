//! Whitelist and query barcode readers used by `correctbarcode`.
//!
//! The indexed correction itself wants 32 bp uppercase `A/T/C/G/N` barcodes;
//! these readers keep the historical CLI compatibility: gzip or plain text,
//! `#`/header lines, an optional count column in the whitelist, and
//! padding/truncation of query rows to the whitelist length.

// ------------------
// 1. std
// ------------------
use std::fs::File;
use std::io::{self, BufRead, BufReader};

// ------------------
// 2. external crates
// ------------------
use flate2::bufread::MultiGzDecoder;

// ------------------
// 3. inner crate
// ------------------
use crate::utils::error::AppError;

pub const MAX_BARCODE_LEN: usize = 32;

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

/// A whitelist stored as one flat ASCII buffer plus optional occurrence counts.
#[derive(Debug, Clone)]
pub struct Whitelist {
    l: usize,
    data: Vec<u8>,
    counts: Vec<u32>,
}

impl Whitelist {
    #[cfg(test)]
    pub(crate) fn from_ascii(seqs: &[&str]) -> Result<Self, AppError> {
        let Some(first) = seqs.first() else {
            return Err(AppError::CommandError("whitelist is empty".to_string()));
        };
        let l = first.len();
        if l == 0 || l > MAX_BARCODE_LEN || seqs.iter().any(|seq| seq.len() != l) {
            return Err(AppError::CommandError(
                "test whitelist has invalid lengths".to_string(),
            ));
        }

        let mut data = Vec::with_capacity(seqs.len() * l);
        for seq in seqs {
            data.extend_from_slice(seq.as_bytes());
        }
        Ok(Self {
            l,
            data,
            counts: vec![1; seqs.len()],
        })
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.counts.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.counts.is_empty()
    }

    #[inline]
    pub fn l(&self) -> usize {
        self.l
    }

    #[inline]
    pub fn seq(&self, i: usize) -> &[u8] {
        &self.data[i * self.l..(i + 1) * self.l]
    }

    #[inline]
    pub fn count(&self, i: usize) -> u32 {
        self.counts[i]
    }

    #[inline]
    pub fn n_bases(&self, i: usize) -> usize {
        self.seq(i).iter().filter(|&&b| b == b'N').count()
    }
}

fn parse_barcode_line(
    line: &str,
    l: Option<usize>,
) -> Result<Option<(Vec<u8>, u32, usize)>, AppError> {
    let line = line.trim();
    if line.is_empty() || line.starts_with('#') {
        return Ok(None);
    }

    let mut fields = line.split_ascii_whitespace();
    let raw = match fields.next() {
        Some(value) => value,
        None => return Ok(None),
    };

    // `cb_correct.py` writes this header for some inputs.
    if raw.eq_ignore_ascii_case("cell_bc") || raw.eq_ignore_ascii_case("barcode") {
        return Ok(None);
    }

    let len = l.unwrap_or(raw.len());
    if len == 0 || len > MAX_BARCODE_LEN {
        return Err(AppError::CommandError(format!(
            "invalid barcode length {len}; supported range is 1..={MAX_BARCODE_LEN}"
        )));
    }

    if let Some(expected) = l
        && raw.len() != expected
    {
        return Err(AppError::CommandError(format!(
            "barcode length {} differs from the expected length {expected}: {line}",
            raw.len()
        )));
    }

    let mut seq = Vec::with_capacity(len);
    for &b in raw.as_bytes().iter().take(len) {
        seq.push(match b {
            b'A' | b'a' => b'A',
            b'C' | b'c' => b'C',
            b'G' | b'g' => b'G',
            b'T' | b't' => b'T',
            b'N' | b'n' => b'N',
            _ => {
                return Err(AppError::CommandError(format!(
                    "invalid barcode character '{}' in line: {line}",
                    b as char
                )));
            }
        });
    }

    let count = fields
        .next()
        .and_then(|value| value.parse::<u32>().ok())
        .unwrap_or(1)
        .max(1);

    Ok(Some((seq, count, len)))
}

/// Read a whitelist.  The first field is the barcode; an optional second field
/// is treated as an occurrence count.  Duplicate barcodes are merged and the
/// result is sorted lexicographically.
pub fn read_whitelist(path: &str) -> Result<Whitelist, AppError> {
    let mut reader = open_text(path)?;
    let mut data: Vec<u8> = Vec::new();
    let mut counts: Vec<u32> = Vec::new();
    let mut l: Option<usize> = None;
    let mut line = String::new();
    let mut line_no = 0usize;

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        line_no += 1;

        let parsed = parse_barcode_line(&line, l)
            .map_err(|e| AppError::CommandError(format!("whitelist line {line_no}: {e}")))?;

        let Some((seq, count, len)) = parsed else {
            continue;
        };

        if l.is_none() {
            l = Some(len);
        }

        data.extend_from_slice(&seq);
        counts.push(count);
    }

    let l = l.ok_or_else(|| AppError::CommandError("whitelist is empty".to_string()))?;

    let n = counts.len();
    if n > (u32::MAX as usize) {
        return Err(AppError::CommandError(
            "whitelist has more than 2^32 entries".to_string(),
        ));
    }

    let mut order: Vec<u32> = (0..n as u32).collect();
    order.sort_unstable_by(|&a, &b| {
        let a = a as usize;
        let b = b as usize;
        data[a * l..(a + 1) * l].cmp(&data[b * l..(b + 1) * l])
    });

    let mut new_data = Vec::with_capacity(n * l);
    let mut new_counts: Vec<u32> = Vec::with_capacity(n);
    let mut last_start: Option<usize> = None;

    for &idx in &order {
        let idx = idx as usize;
        let seq = &data[idx * l..(idx + 1) * l];

        if let Some(start) = last_start
            && &new_data[start..start + l] == seq
        {
            let slot = new_counts.last_mut().expect("counts is non-empty");
            *slot = slot.saturating_add(counts[idx]);
            continue;
        }

        last_start = Some(new_data.len());
        new_data.extend_from_slice(seq);
        new_counts.push(counts[idx]);
    }

    Ok(Whitelist {
        l,
        data: new_data,
        counts: new_counts,
    })
}

/// Query barcodes stored as one flat buffer, `l` ASCII bytes per row.
#[derive(Debug, Clone)]
pub struct QuerySet {
    l: usize,
    data: Vec<u8>,
    n: usize,
}

impl QuerySet {
    #[inline]
    pub fn len(&self) -> usize {
        self.n
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    #[inline]
    pub fn l(&self) -> usize {
        self.l
    }

    #[inline]
    pub fn seq(&self, i: usize) -> &[u8] {
        &self.data[i * self.l..(i + 1) * self.l]
    }
}

/// Read query barcodes.  The first field of every non-header/non-empty line is
/// used; longer barcodes are truncated to `l` and shorter ones padded with `N`.
pub fn read_queries(path: &str, l: usize) -> Result<QuerySet, AppError> {
    let mut reader = open_text(path)?;
    let mut data: Vec<u8> = Vec::new();
    let mut line = String::new();
    let mut line_no = 0usize;

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        line_no += 1;

        let parsed = parse_barcode_line(&line, Some(l))
            .map_err(|e| AppError::CommandError(format!("query line {line_no}: {e}")))?;

        if let Some((seq, _count, _len)) = parsed {
            data.extend_from_slice(&seq);
        }
    }

    let n = data.len() / l;
    Ok(QuerySet { l, data, n })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn whitelist_rejects_mixed_lengths() {
        let parsed = parse_barcode_line("ACGT\n", Some(8));
        assert!(parsed.is_err());
    }

    #[test]
    fn comment_and_header_lines_are_skipped() {
        assert!(
            parse_barcode_line("#comment\n", None)
                .unwrap()
                .is_none()
        );
        assert!(
            parse_barcode_line("barcode\t1\n", None)
                .unwrap()
                .is_none()
        );
    }
}
