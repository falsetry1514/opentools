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
use super::{Demultiplexer, DemuxQuality, Outcome};
use crate::{
    barcode::correct::{Corrector, EditKind},
    utils::fastq_iter::{Reads, id},
};

impl Demultiplexer {
    pub(super) fn process(
        &self,
        pair: &Reads,
        corrector: &Corrector<'_>,
        qc: &mut Option<DemuxQuality>,
    ) -> Outcome {
        if let Some(metrics) = qc {
            metrics.observe(pair, self);
        }
        let (mut seq, mut qual) = (Vec::new(), Vec::new());

        if crate::sequence::append_reads(pair, &self.barcode, &mut seq, &mut qual).is_none() {
            return Outcome::Short;
        }
        if seq.len() != self.index.l() {
            return Outcome::Short;
        }

        let correction = corrector.apply(&seq);
        let Some(hit) = correction.matched else {
            return if correction.edit == EditKind::Ambiguous {
                Outcome::Ambiguous
            } else {
                Outcome::NoMatch
            };
        };

        if let Some(metrics) = qc {
            if correction.edit == EditKind::Exact {
                metrics.exact += 1;
            } else {
                metrics.corrected += 1;
            }
        }

        let mut tags = b" CB:Z:".to_vec();
        tags.extend_from_slice(&hit[..correction.len]);

        if let Err(reason) = self.append_umi(pair, &mut tags, &mut seq, &mut qual) {
            return reason;
        }
        self.render_reads(pair, &tags, seq, qual)
    }

    fn append_umi(
        &self,
        pair: &Reads,
        tags: &mut Vec<u8>,
        seq: &mut Vec<u8>,
        qual: &mut Vec<u8>,
    ) -> Result<(), Outcome> {
        if !self.umi.is_empty() {
            seq.clear();
            qual.clear();

            crate::sequence::append_reads(pair, &self.umi, seq, qual).ok_or(Outcome::Short)?;
            if self.filter_umi_n && seq.iter().any(|b| b.eq_ignore_ascii_case(&b'N')) {
                return Err(Outcome::UmiContainsN);
            }
            if self.filter_umi_homopolymer
                && let Some(first) = seq.first()
                && matches!(first.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
                && seq.iter().all(|b| b.eq_ignore_ascii_case(first))
            {
                return Err(Outcome::UmiHomopolymer);
            }
            tags.extend_from_slice(b"\tUR:Z:");
            tags.extend_from_slice(seq);
            tags.extend_from_slice(b"\tUY:Z:");
            tags.extend_from_slice(qual);
        }

        Ok(())
    }

    fn render_reads(
        &self,
        pair: &Reads,
        tags: &[u8],
        mut seq: Vec<u8>,
        mut qual: Vec<u8>,
    ) -> Outcome {
        let mut records = Vec::new();
        for region in std::iter::once(&self.seq1).chain(self.seq2.iter()) {
            seq.clear();
            qual.clear();

            if pair.append(region, &mut seq, &mut qual).is_none() {
                return Outcome::Short;
            }

            // Use the common template name for both outputs, including PE-to-SE extraction.
            let name = id(&pair.r1.head);
            let name = if pair.r2.is_some() {
                name.strip_suffix(b"/1").unwrap_or(name)
            } else {
                name
            };

            let mut record = vec![b'@'];

            record.extend_from_slice(name);

            record.extend_from_slice(tags);
            record.push(b'\n');

            record.extend_from_slice(&seq);

            record.extend_from_slice(b"\n+\n");

            record.extend_from_slice(&qual);
            record.push(b'\n');

            records.push(record);
        }
        Outcome::Hit(records)
    }
}
