// ------------------
// 1. std
// ------------------
use std::{collections::BTreeMap, io::Write, path::PathBuf};

// ------------------
// 2. external crates
// ------------------
use serde_json::json;

// ------------------
// 3. inner crate
// ------------------
use super::{
    ResultBox,
    regions::{Block, ratio},
};
use crate::{
    argparse::tilesmatch::ReportMode,
    chip::table::{ChipTable, TileCounts},
    utils::position::Position,
};

pub(crate) struct MatchRun {
    pub sampled: usize,
    pub parameters: MatchParameters,
}

#[derive(serde::Serialize)]
pub(crate) struct MatchParameters {
    pub num_barcode: usize,
    pub threshold: f64,
    pub min_block_tiles: usize,
    pub search_mode: &'static str,
    pub full: bool,
    pub tile_list: Option<Vec<String>>,
}

pub(crate) struct TilesMatchReport {
    pub files: crate::io::output::Outputs,
    pub output: Option<PathBuf>,
    pub json: bool,
    pub quiet: bool,
    pub report: ReportMode,
}
impl TilesMatchReport {
    pub(crate) fn write(
        mut self,
        table: &ChipTable,
        fastq: &[Option<PathBuf>; 4],
        positions: &[Position],
        run: MatchRun,
        scores: &[TileCounts],
        regions: &[Block<'_>],
    ) -> ResultBox<()> {
        let MatchRun {
            sampled,
            parameters,
        } = run;
        let result = if self.output.is_some() || self.json {
            let candidates = regions
                .iter()
                .enumerate()
                .map(|(index, block)| {
                    let (lane, surface) = block.scores[0].tile.group();
                    json!({
                        "candidate_id": index + 1,
                        "lane": lane,
                        "surface": surface,
                        "tiles": block.ids(),
                        "n_tiles": block.scores.len(),
                        "matched": block.matched,
                        "avg_matched": block.avg(),
                        "avg_ratio": block.ratio,
                        "grid": block.grid(),
                    })
                })
                .collect::<Vec<_>>();

            let score_rows = scores
                .iter()
                .map(|score| {
                    json!({
                        "tile": score.tile.tile_id,
                        "geometry": score.tile,
                        "matched": score.matched,
                        "total": score.total,
                        "ratio": ratio(score),
                    })
                })
                .collect::<Vec<_>>();

            let names = ["read1", "read2", "index1", "index2"];
            let sources = names
                .into_iter()
                .zip(fastq)
                .filter_map(|(name, path)| path.as_ref().map(|p| (name, p)))
                .collect::<BTreeMap<_, _>>();
            let sample = if sources.len() == 1 {
                json!(sources.values().next())
            } else {
                json!(sources)
            };
            let layout = positions
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>();
            Some(json!({
                "chip_type": table.chip.platform.name(),
                "chip_id": table.info.chip_id,
                "sample": sample,
                "sample_barcode_pos": if layout.len()==1 {json!(layout[0])} else {json!(layout)},
                "opentools_version": env!("CARGO_PKG_VERSION"),
                "parameters": parameters,
                "sampled": sampled,
                "candidates": candidates,
                "scores": score_rows,
            }))
        } else {
            None
        };
        if let Some(path) = &self.output {
            let mut out = self.files.create(path)?;
            serde_json::to_writer_pretty(&mut out, &result)?;
            writeln!(out)?;
            out.flush()?;
            drop(out);
            self.files.commit()?;
        }

        if !self.json
            && !self.quiet
            && self.output.is_some()
            && std::env::var_os("OPENTOOLS_PROGRESS_STDOUT").is_some()
        {
            return Ok(());
        }
        if self.json {
            println!("{}", result.as_ref().expect("JSON requested"));
        } else if self.quiet {
            if let Some(first) = regions.first() {
                println!(
                    "{}",
                    first
                        .ids()
                        .iter()
                        .map(u32::to_string)
                        .collect::<Vec<_>>()
                        .join(" ")
                );
            }
        } else {
            super::display::print_candidates(regions, sampled, self.report);
        }
        Ok(())
    }
}
