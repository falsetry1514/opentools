//! Human-readable candidate maps. JSON retains the full tile labels.

// ------------------
// 1. std
// ------------------
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};

// ------------------
// 2. external crates
// ------------------
use console::Term;

// ------------------
// 3. inner crate
// ------------------
use super::regions::{Block, ratio};
use crate::argparse::tilesmatch::ReportMode;

pub(super) fn print_candidates(regions: &[Block<'_>], sampled: usize, mode: ReportMode) {
    let width = Term::stdout()
        .size_checked()
        .map_or(80, |(_, w)| usize::from(w));
    println!("Sampled {sampled} barcodes");
    if regions.is_empty() {
        println!("No connected candidate passed the filters");
    }
    for (i, block) in regions.iter().enumerate() {
        println!("\nCandidate {}  |  {} tiles", i + 1, block.scores.len());
        if let (Some(lane), Some(surface)) = block.scores[0].tile.group() {
            println!("Lane {lane}  |  Surface {surface}");
        }
        println!("{} matches  |  {:.1} per tile", block.matched, block.avg());
        println!("Mean tile ratio  {:.6}", block.ratio);
        print!("{}", tile_map(block, width));
        if mode == ReportMode::Full {
            if width < 45 {
                for s in &block.scores {
                    println!("\n{}  {:.6}", s.tile.id, ratio(s));
                    println!("  {} / {} hits", s.matched, s.total);
                }
                continue;
            }
            println!(
                "\n  {:<10} {:>10} {:>8} {:>10}",
                "Tile", "Total", "Hits", "Ratio"
            );
            for score in &block.scores {
                println!(
                    "  {:<10} {:>10} {:>8} {:>10.6}",
                    score.tile.id,
                    score.total,
                    score.matched,
                    ratio(score)
                );
            }
        }
    }
}

fn tile_map(block: &Block<'_>, width: usize) -> String {
    let mut out = String::new();
    let mut rows = BTreeSet::new();
    let mut cols = BTreeSet::new();
    let mut hits = BTreeMap::new();
    let mut longest = 0;
    for score in &block.scores {
        let t = &score.tile;
        rows.insert(t.row);
        cols.insert(t.col);
        hits.insert((t.row, t.col), score.matched);
        longest = longest.max(t.id.len());
    }
    if cols.len() * (longest + 1) + 2 <= width && block.scores.len() <= 32 {
        return format!("\n  {}\n", block.grid().replace('\n', "\n  "));
    }
    let cols: Vec<_> = cols.into_iter().collect();
    let digits = cols.last().unwrap().to_string().len().max(3);
    let margin = rows.last().unwrap().to_string().len().max(3) + 2;
    let available = width.saturating_sub(margin + 1).max(1);
    let step = if cols.len() * 2 <= available { 2 } else { 1 };
    for panel in cols.chunks(available / step) {
        out.push('\n');
        // Label every fifth column and keep the first one visible in each panel.
        let mut axis = " ".repeat(margin);
        for (i, c) in panel.iter().enumerate() {
            let start = margin + i * step;
            if i == 0 || (c % 5 == 0 && start > axis.len() && start + digits < width) {
                axis.push_str(&" ".repeat(start - axis.len()));
                axis.push_str(&format!("{c:0digits$}"));
            }
        }
        axis.replace_range(margin - 2..margin - 1, "C");
        writeln!(out, "{axis}").unwrap();
        let row_digits = margin - 2;
        for &r in &rows {
            write!(out, "R{r:0row_digits$} ").unwrap();
            for &c in panel {
                let cell = match hits.get(&(r, c)) {
                    None => '·',
                    Some(0..=1) => '░',
                    Some(2..=4) => '▒',
                    Some(5..=19) => '▓',
                    Some(_) => '█',
                };
                write!(out, "{cell:<step$}").unwrap();
            }
            out.push('\n');
        }
    }
    if width < 30 {
        out.push_str("\nHits\n░ 1\n▒ 2–4\n▓ 5–19\n█ 20+\n· outside\n");
    } else {
        out.push_str("\nHits   ░ 1    ▒ 2–4    ▓ 5–19\n       █ 20+  · outside block\n");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chip::{geometry::Tile, table::TileCounts};

    #[test]
    fn candidate_map_fits_narrow_and_wide_terminals() {
        let scores: Vec<_> = (1..=80)
            .map(|col| TileCounts {
                tile: Tile {
                    id: format!("R001C{col:03}"),
                    row: 1,
                    col,
                    tile_id: 1000 + col,
                    lane: None,
                    surface: None,
                },
                matched: 21,
                total: 100,
            })
            .collect();
        let mut block = Block {
            scores: scores.iter().collect(),
            matched: 1680,
            ratio: 0.21,
        };
        for width in [10, 20, 29, 30, 44, 45, 80, 160, 240] {
            let s = tile_map(&block, width);
            assert!(
                s.lines().all(|l| l.chars().count() <= width),
                "{width}: {s}"
            );
            assert_eq!(
                s.lines()
                    .filter(|s| s.starts_with("R001 "))
                    .map(|l| l.matches('█').count())
                    .sum::<usize>(),
                80
            );
        }
        block.scores.truncate(6);
        assert!(tile_map(&block, 56).contains("R001C006"));
        assert!(!tile_map(&block, 55).contains("R001C006"));
        for width in [0, 1, 5] {
            assert!(tile_map(&block, width).contains('█'));
        }
    }
}
