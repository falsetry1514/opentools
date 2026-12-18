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
use crate::utils::{fastq_iter::Reads, position::Position};

/// Each consumer retains its own short-read and normalization policy.
#[inline]
fn fragments<E>(
    positions: &[Position],
    mut append: impl FnMut(&Position) -> Result<(), E>,
) -> Result<(), E> {
    positions.iter().try_for_each(&mut append)
}

pub(crate) fn append_reads(
    reads: &Reads,
    positions: &[Position],
    seq: &mut Vec<u8>,
    qual: &mut Vec<u8>,
) -> Option<()> {
    fragments(positions, |pos| reads.append(pos, seq, qual).ok_or(())).ok()
}

pub(crate) fn append_barcode<'a>(
    positions: &[Position],
    mut source: impl FnMut(&Position) -> Option<&'a [u8]>,
    out: &mut [u8; 64],
) -> Result<usize, String> {
    let mut n = 0;
    fragments(positions, |pos| {
        let seq = source(pos).ok_or("missing barcode source")?;
        n += pos.barcode_fragment(seq, &mut out[n..])?.len();
        Ok::<_, String>(())
    })?;
    Ok(n)
}

pub(crate) fn assemble<'a>(
    positions: &[Position],
    seqs: [Option<&[u8]>; 4],
    width: &mut usize,
    out: &'a mut [u8; 64],
) -> Result<&'a str, String> {
    if let [pos] = positions {
        let seq = pos
            .source(seqs[0], seqs[1], seqs[2], seqs[3])
            .ok_or("missing barcode source")?;
        return std::str::from_utf8(pos.barcode(seq, width, out)?).map_err(|e| e.to_string());
    }
    let n = append_barcode(positions, |pos| seqs[pos.source(0, 1, 2, 3)], out)?;
    if !(2..=64).contains(&n) {
        return Err("expected a barcode of 2 to 64 bases".into());
    }
    if *width != 0 && *width != n {
        return Err(format!(
            "Mixed barcode widths: expected {}, got {n}",
            *width
        ));
    }
    *width = n;
    std::str::from_utf8(&out[..n]).map_err(|e| e.to_string())
}
