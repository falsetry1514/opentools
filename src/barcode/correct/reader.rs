//! Plain or gzip barcode tables. Query widths must match the loaded index.
// ------------------
// 1. std
// ------------------
use std::io::BufRead;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::barcode::collection::BarcodeCollection;
use crate::io::compression::open_text;
use crate::utils::error::AppError;

pub use crate::barcode::packed::MAX_BARCODE_LEN;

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
) -> Result<Option<([u8; MAX_BARCODE_LEN], Option<&str>, usize)>, AppError> {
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

    let mut seq = [0; MAX_BARCODE_LEN];
    for (dst, b) in seq.iter_mut().zip(raw.bytes()) {
        *dst = match b {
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
        };
    }

    Ok(Some((seq, fields.next(), len)))
}

fn visit_whitelist(
    path: &str,
    mut visit: impl FnMut(&[u8], Option<&str>) -> Result<(), AppError>,
) -> Result<usize, AppError> {
    let mut reader = open_text(path)?;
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

        visit(&seq[..len], count)?;
    }

    let l = l.ok_or_else(|| AppError::CommandError("whitelist is empty".to_string()))?;

    Ok(l)
}

/// The CLI needs only sequence identity. Counts remain available to Rust callers.
pub(crate) fn read_collection(path: &str) -> Result<BarcodeCollection, AppError> {
    let mut collection = BarcodeCollection::default();
    visit_whitelist(path, |seq, _| collection.push(seq))?;
    collection.sort_and_dedup();
    Ok(collection)
}

/// Read a whitelist.  The first field is the barcode; an optional second field
/// is treated as an occurrence count.  Duplicate barcodes are merged and the
/// result is sorted lexicographically.
pub fn read_whitelist(path: &str) -> Result<Whitelist, AppError> {
    let mut data = Vec::new();
    let mut counts = Vec::new();
    let l = visit_whitelist(path, |seq, count| {
        data.extend_from_slice(seq);
        counts.push(
            count
                .and_then(|v| v.parse::<u32>().ok())
                .unwrap_or(1)
                .max(1),
        );
        Ok(())
    })?;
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

/// Physical line numbers include skipped rows and continue across batches.
pub(super) struct QueryReader {
    input: Box<dyn BufRead>,
    line: String,
    line_no: usize,
    batch: QuerySet,
}
impl QueryReader {
    pub(super) fn open(path: &str, l: usize) -> Result<Self, AppError> {
        if !(1..=MAX_BARCODE_LEN).contains(&l) {
            return Err(AppError::InvalidInput(format!("invalid query width {l}")));
        }
        Ok(Self {
            input: open_text(path)?,
            line: String::new(),
            line_no: 0,
            batch: QuerySet {
                l,
                data: Vec::new(),
                n: 0,
            },
        })
    }

    pub(super) fn read_batch(&mut self, limit: usize) -> Result<&QuerySet, AppError> {
        let batch = &mut self.batch;
        batch.data.clear();
        batch.n = 0;
        while batch.n < limit {
            self.line.clear();
            if self.input.read_line(&mut self.line)? == 0 {
                break;
            }
            self.line_no += 1;
            let parsed = parse_barcode_line(&self.line, Some(batch.l))
                .map_err(|e| AppError::CommandError(format!("query line {}: {e}", self.line_no)))?;
            if let Some((seq, _, len)) = parsed {
                batch.data.extend_from_slice(&seq[..len]);
                batch.n += 1;
            }
        }
        Ok(batch)
    }
}

/// Collect all rows for callers explicitly requesting an in-memory query set.
pub fn read_queries(path: &str, l: usize) -> Result<QuerySet, AppError> {
    let mut reader = QueryReader::open(path, l)?;
    reader.read_batch(usize::MAX)?;
    Ok(reader.batch)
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
    fn whitelist_rejects_mixed_lengths() {
        let parsed = parse_barcode_line("ACGT\n", Some(8));
        assert!(parsed.is_err());
    }

    #[test]
    fn comment_and_header_lines_are_skipped() {
        assert!(parse_barcode_line("#comment\n", None).unwrap().is_none());
        assert!(parse_barcode_line("barcode\t1\n", None).unwrap().is_none());
    }
}

#[cfg(test)]
mod collection_tests {
    use super::*;

    #[test]
    fn cli_deduplicates_and_public_reader_preserves_saturated_counts() {
        let tmp = tempfile::tempdir().unwrap();
        let file = tmp.path().join("counts");
        std::fs::write(
            &file,
            "barcode count\nact 4294967295\nACT 2\nANT 0\nACN foo\n",
        )
        .unwrap();
        let path = file.to_str().unwrap();
        let counted = read_whitelist(path).unwrap();
        assert_eq!(counted.counts, [1, u32::MAX, 1]);
        let rows = read_collection(path).unwrap();
        assert_eq!(rows.len(), 3);
        for (i, row) in rows.iter().enumerate() {
            assert_eq!(&row.to_ascii()[..3], counted.seq(i));
        }
    }
}
