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

pub(crate) struct TilesMatchReport {
    pub output: Option<PathBuf>,
    pub json: bool,
    pub quiet: bool,
    pub report: ReportMode,
}
impl TilesMatchReport {
    pub(crate) fn write(
        &self,
        table: &ChipTable,
        fastq: &[Option<PathBuf>; 4],
        positions: &[Position],
        sampled: usize,
        scores: &[TileCounts],
        regions: &[Block<'_>],
    ) -> ResultBox<()> {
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
                "sampled": sampled,
                "candidates": candidates,
                "scores": score_rows,
            }))
        } else {
            None
        };
        if let Some(path) = &self.output {
            let mut files = crate::io::output::Outputs::default();
            let mut out = files.create(path)?;
            serde_json::to_writer_pretty(&mut out, &result)?;
            writeln!(out)?;
            out.flush()?;
            drop(out);
            files.commit()?;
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
        } else if regions.is_empty() {
            println!("No connected candidate passed the filters");
        } else {
            for (i, b) in regions.iter().enumerate() {
                let t = &b.scores[0].tile;
                let group = match t.group() {
                    (Some(lane), Some(surface)) => format!(", lane={lane}, surface={surface}"),
                    _ => String::new(),
                };
                println!(
                    "candidate {}: tiles={}, matched={}, avg_matched={:.1}, avg_ratio={:.6}{group}",
                    i + 1,
                    b.scores.len(),
                    b.matched,
                    b.avg(),
                    b.ratio,
                );
                println!(
                    "  tiles:\n    {}",
                    result
                        .as_ref()
                        .and_then(|r| r["candidates"][i]["grid"].as_str())
                        .map(std::borrow::Cow::Borrowed)
                        .unwrap_or_else(|| std::borrow::Cow::Owned(b.grid()))
                        .replace('\n', "\n    ")
                );
                if self.report == ReportMode::Full {
                    println!("  Tile id\tTotal number\tMatched number\tMatch ratio\tPass");
                    for s in &b.scores {
                        println!(
                            "  {}\t{}\t{}\t{:.6}\t1",
                            s.tile.id,
                            s.total,
                            s.matched,
                            ratio(s)
                        );
                    }
                }
            }
        }

        Ok(())
    }
}
