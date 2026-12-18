// ------------------
// 1. std
// ------------------
use std::collections::{BTreeMap, BTreeSet, HashMap};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use crate::chip::table::TileCounts;

/// Both search paths use distinct matched chip barcodes over the tile's full read count.
pub(super) fn ratio(counts: &TileCounts) -> f64 {
    if counts.total == 0 {
        0.0
    } else {
        counts.matched as f64 / counts.total as f64
    }
}

pub(crate) struct Block<'a> {
    pub(crate) scores: Vec<&'a TileCounts>,
    pub(crate) matched: usize,
    pub(crate) ratio: f64,
}

impl Block<'_> {
    pub(crate) fn avg(&self) -> f64 {
        self.matched as f64 / self.scores.len() as f64
    }

    pub(crate) fn ids(&self) -> Vec<u32> {
        self.scores.iter().map(|s| s.tile.tile_id).collect()
    }

    pub(crate) fn grid(&self) -> String {
        let mut rows = BTreeSet::new();
        let mut cols = BTreeSet::new();
        let mut labels = HashMap::new();
        let mut width = 0;
        for s in &self.scores {
            let t = &s.tile;
            rows.insert(t.row);
            cols.insert(t.col);
            labels.insert((t.row, t.col), t.id.as_str());
            width = width.max(t.id.len());
        }
        rows.iter()
            .map(|r| {
                cols.iter()
                    .map(|c| format!("{:>width$}", labels.get(&(*r, *c)).unwrap_or(&"·")))
                    .collect::<Vec<_>>()
                    .join(" ")
            })
            .collect::<Vec<_>>()
            .join("\n")
    }
}

pub(crate) fn blocks(scores: &[TileCounts], threshold: f64, minimum: usize) -> Vec<Block<'_>> {
    let mut remaining = BTreeMap::new();
    for score in scores
        .iter()
        .filter(|s| s.matched > 0 && ratio(s) >= threshold)
    {
        let tile = &score.tile;
        remaining.insert((tile.group(), tile.row, tile.col), score);
    }
    let mut result = Vec::new();
    while let Some((_, seed)) = remaining.pop_first() {
        let mut stack = vec![seed];
        let mut region = Vec::new();
        while let Some(score) = stack.pop() {
            region.push(score);
            let tile = &score.tile;
            for (dr, dc) in [(-1, 0), (1, 0), (0, -1), (0, 1)] {
                if let (Some(row), Some(col)) = (
                    tile.row.checked_add_signed(dr),
                    tile.col.checked_add_signed(dc),
                ) {
                    if let Some(next) = remaining.remove(&(tile.group(), row, col)) {
                        stack.push(next);
                    }
                }
            }
        }
        if region.len() < minimum {
            continue;
        }
        region.sort_by_key(|s| s.tile.tile_id);
        result.push(Block {
            matched: region.iter().map(|s| s.matched).sum(),
            ratio: region.iter().map(|s| ratio(s)).sum::<f64>() / region.len() as f64,
            scores: region,
        });
    }
    result.sort_by(|a, b| {
        b.matched
            .cmp(&a.matched)
            .then_with(|| b.avg().total_cmp(&a.avg()))
            .then_with(|| b.ratio.total_cmp(&a.ratio))
            .then_with(|| b.scores.len().cmp(&a.scores.len()))
            .then_with(|| a.scores[0].tile.tile_id.cmp(&b.scores[0].tile.tile_id))
    });
    result
}
