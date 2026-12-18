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
use crate::{
    argparse::demux::DemuxArgs,
    demux::Demultiplexer,
    utils::{cores::resolve_cores, error::AppError, position::Position},
};

fn invalid(message: &str) -> AppError {
    AppError::InvalidInput(message.into())
}

pub struct InitDemuxArgs(Demultiplexer);
impl DemuxArgs {
    pub fn init(self) -> Result<InitDemuxArgs, AppError> {
        if self.cores == Some(0) {
            return Err(invalid("--cores must be positive"));
        }
        let preset = crate::preset::Preset::load(self.preset.as_deref())?;
        let sample = preset.sample_layout()?;
        if sample.umi.is_empty() && (self.filter_umi_n || self.filter_umi_homopolymer) {
            return Err(invalid("UMI filters require at least one sample.umi"));
        }
        if sample.seq2.is_some() && self.out2.is_none() {
            return Err(invalid("sample.seq2 requires --paired-output"));
        }

        if self.out2.is_some() && self.r2.is_none() {
            return Err(invalid("--paired-output requires --read2"));
        }
        let mut paths = std::collections::HashSet::new();
        for path in [
            Some(&self.out1),
            self.out2.as_ref(),
            self.stats.as_ref(),
            self.cycle_stats.as_ref(),
        ]
        .into_iter()
        .flatten()
        {
            if !paths.insert(path) {
                return Err(invalid(
                    "--output, --paired-output, --stats and --cycle-stats must be distinct",
                ));
            }
        }

        let seq1 = sample
            .seq1
            .unwrap_or_else(|| "read1:+:0-end".parse().expect("valid default"));

        let seq2 = self.out2.as_ref().map(|_| {
            sample
                .seq2
                .unwrap_or_else(|| "read2:+:0-end".parse().expect("valid default"))
        });

        let positions = sample
            .barcode
            .iter()
            .chain(&sample.umi)
            .chain([&seq1])
            .chain(&seq2);
        let (_, missing) = super::fastq::sources(
            positions,
            [
                true,
                self.r2.is_some(),
                self.index1.is_some(),
                self.index2.is_some(),
            ],
        );
        if missing.is_some() {
            return Err(invalid(
                "position refers to a FASTQ input that was not supplied",
            ));
        }
        let (index, rules) = preset.correction.load_index(&self.index)?;

        // A segment ending at the read boundary must be checked per record.
        let width: Option<usize> = sample.barcode.iter().map(Position::length).sum();
        if width.is_some_and(|length| length != index.l()) {
            return Err(invalid("concatenated barcode length does not match index"));
        }

        Ok(InitDemuxArgs(Demultiplexer {
            r1: self.r1,
            r2: self.r2,
            index1: self.index1,
            index2: self.index2,
            index,
            barcode: sample.barcode.clone(),
            umi: sample.umi.clone(),
            filter_umi_n: self.filter_umi_n,
            filter_umi_homopolymer: self.filter_umi_homopolymer,
            seq1,
            seq2,
            out1: self.out1,
            out2: self.out2,
            stats: self.stats,
            cycle_stats: self.cycle_stats,
            rules,
            cores: resolve_cores(self.cores),
        }))
    }
}

impl InitDemuxArgs {
    pub fn run(self) -> Result<(), AppError> {
        self.0.execute()
    }
}
