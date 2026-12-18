// ------------------
// 1. std
// ------------------
use std::io::Write;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::Demultiplexer;
use crate::utils::{fastq_iter::Reads, position::complement};

#[derive(Default)]
pub(super) struct DemuxQuality {
    pub(super) exact: u64,
    pub(super) corrected: u64,
    barcode_n: u64,
    valid_umi: u64,
    // Columns are bases, Q30 bases, N bases, sum of Phred scores.
    segments: [[u64; 4]; 4],
    cycles: [Vec<[u64; 4]>; 4],
}

impl DemuxQuality {
    fn base(values: &mut [u64; 4], base: u8, quality: u8) {
        let q = quality.saturating_sub(33);
        values[0] += 1;
        values[1] += u64::from(q >= 30);
        values[2] += u64::from(base.eq_ignore_ascii_case(&b'N'));
        values[3] += u64::from(q);
    }

    pub(super) fn observe(&mut self, pair: &Reads, args: &Demultiplexer) {
        if args.cycle_stats.is_some() {
            for (i, read) in [
                Some(&pair.r1),
                pair.r2.as_ref(),
                pair.index1.as_ref(),
                pair.index2.as_ref(),
            ]
            .into_iter()
            .enumerate()
            {
                let Some(read) = read else { continue };
                let cycles = &mut self.cycles[i];
                cycles.resize(cycles.len().max(read.seq.len()), [0; 4]);
                for ((base, quality), values) in read.seq.iter().zip(&read.qual).zip(cycles) {
                    Self::base(values, *base, *quality);
                }
            }
        }
        if args.stats.is_none() {
            return;
        }
        let mut valid = !args.umi.is_empty();
        let mut first = None;
        let mut diverse = false;
        let mut cb_n = false;
        let segments = [
            args.barcode.as_slice(),
            args.umi.as_slice(),
            std::slice::from_ref(&args.seq1),
            args.seq2.as_slice(),
        ];
        for (i, regions) in segments.iter().enumerate() {
            for p in *regions {
                let read = pair.source(p);
                let Some(range) = p.read_range(read.seq.len()) else {
                    if i == 1 {
                        valid = false;
                    }
                    continue;
                };
                for j in range {
                    let base = read.seq[j].to_ascii_uppercase();
                    Self::base(&mut self.segments[i], base, read.qual[j]);
                    if i == 0 {
                        cb_n |= base == b'N';
                    }
                    if i == 1 {
                        let oriented = if p.is_revcomp() {
                            complement(&base)
                        } else {
                            base
                        };
                        valid &= matches!(oriented, b'A' | b'C' | b'G' | b'T');
                        diverse |= *first.get_or_insert(oriented) != oriented;
                    }
                }
            }
        }
        self.valid_umi += u64::from(valid && diverse);
        self.barcode_n += u64::from(cb_n);
    }

    pub(super) fn merge(&mut self, other: Self) {
        self.exact += other.exact;
        self.corrected += other.corrected;
        self.barcode_n += other.barcode_n;
        self.valid_umi += other.valid_umi;
        for (to, from) in self.cycles.iter_mut().zip(&other.cycles) {
            to.resize(to.len().max(from.len()), [0; 4]);
        }

        // Cycle lengths can differ across chunks. Merge each mate separately.
        for (a, b) in self.segments.iter_mut().zip(other.segments) {
            for j in 0..4 {
                a[j] += b[j];
            }
        }
        for (to, from) in self.cycles.iter_mut().zip(other.cycles) {
            for (a, b) in to.iter_mut().zip(from) {
                for j in 0..4 {
                    a[j] += b[j];
                }
            }
        }
    }

    pub(super) fn write_stats(&self, out: &mut impl Write, umi: bool) -> std::io::Result<()> {
        writeln!(out, "barcode_exact\t{}", self.exact)?;
        writeln!(out, "barcode_corrected\t{}", self.corrected)?;
        writeln!(out, "barcode_with_n\t{}", self.barcode_n)?;
        if umi {
            writeln!(out, "valid_umi\t{}", self.valid_umi)?;
        }
        for (name, values) in ["barcode", "umi", "seq1", "seq2"].iter().zip(self.segments) {
            for (key, value) in ["bases", "q30", "n", "phred_sum"].iter().zip(values) {
                writeln!(out, "{name}_{key}\t{value}")?;
            }
        }
        Ok(())
    }

    pub(super) fn write_cycles(&self, out: &mut impl Write) -> std::io::Result<()> {
        writeln!(out, "mate\tcycle\tbases\tq30\tn\tphred_sum")?;
        for (mate, rows) in self.cycles.iter().enumerate() {
            for (cycle, [n, q30, ns, sum]) in rows.iter().enumerate() {
                writeln!(
                    out,
                    "{}\t{}\t{n}\t{q30}\t{ns}\t{sum}",
                    ["R1", "R2", "I1", "I2"][mate],
                    cycle + 1
                )?;
            }
        }
        Ok(())
    }
}
