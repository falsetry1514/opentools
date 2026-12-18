// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
use serde_json::{Value, json};

// ------------------
// 3. inner crate
// ------------------
use super::{Reference, ResultBox, coordinates::Counts, partition};
use crate::chip::{calibration::Calibration, table::ChipTable};

fn record_calibration(info: &mut Value, calibration: &Calibration) {
    info["unit"] = json!("um");
    if let Some(fit) = &calibration.fit {
        let observed = fit.bounds;
        let (w, h) = fit.size_um;
        let [sx, sy] = calibration.scale;
        info["calibration"] = json!("fit_observed_bounds");
        info["raw_origin"] = json!(calibration.origin);
        info["raw_bounds"] = json!(observed);
        info["width_um"] = json!(w);
        info["height_um"] = json!(h);
        info["scale_factor_x"] = json!(sx);
        info["scale_factor_y"] = json!(sy);
        info["scale_factor"] = json!([sx, sy]);
    } else {
        info["scale_factor"] = json!(calibration.scale[0]);
    }
}

pub(super) fn initial(
    table: &ChipTable,
    matches: &Value,
    ids: &[u32],
    candidate_id: Option<u64>,
    prefix_len: Option<usize>,
    calibration: &Calibration,
) -> Value {
    let manifest = &table.info;
    let chip_id = &manifest.chip_id;
    let width = manifest.barcode_length;
    let mut info = json!({
        "version": 1,
        "coordinate_schema": "six_columns_v1",
        "transform": {
            "global": "raw + tile_offset",
            "origin": calibration.origin,
            "scale": calibration.scale,
            "position": "(global - origin) / scale",
            "rounding": "ties_even",
            "decimal_places": 5,
        },
        "spot_id_encoding": manifest.spot_id_encoding,
        "barcode_length": width,
        "prefix_len": prefix_len,
        "partition": "crc32",
        "parts": partition::PARTS,
        "groups": {},
        "chip_id": chip_id,
        "sample_fastq": matches["sample"],
        "sample_barcode_pos": matches["sample_barcode_pos"],
        "candidate_id": candidate_id,
        "tile_ids": ids,
        "n_tiles": ids.len(),
        "coordinate_space": "global",
        "offset_file": manifest.offset_file,
        "unit": "raw",
        "scale_factor": null,
    });
    info["chip_type"] = json!(table.chip.platform.name());
    info["barcode_pos"] = json!(manifest.barcode_pos);
    if let Some(v) = &manifest.tile_encoding {
        info["tile_encoding"] = json!(v);
    }
    if let Some((lane, tile)) = manifest.patterns() {
        info["lane_pattern"] = json!(lane);
        info["tile_pattern"] = json!(tile);
    }
    if let Some(v) = manifest.raw_coordinate_space {
        info["raw_coordinate_space"] = json!(v);
    }
    record_calibration(&mut info, calibration);
    info
}
impl Reference {
    pub(super) fn record_layout(&mut self, layout: &partition::Layout) -> ResultBox<()> {
        for (label, tile) in &self.region.tiles {
            let &(n, x0, x1, y0, y1) = layout.get(label).ok_or("missing tile records")?;
            if n != tile.reads {
                return Err("per-tile count differs from manifest".into());
            }
            let (dx, dy) = tile.offset();
            self.reference_meta["tiles"][label] =
                json!({"tile_id":tile.id,"dx":dx,"dy":dy,"reads":n,"bounds":[x0,y0,x1,y1]});
        }
        self.reference_meta["lane"] = json!(self.region.lane);
        Ok(())
    }
    pub(super) fn record_counts(&mut self, counts: Counts) {
        self.reference_meta["n_barcodes"] = json!(counts.barcodes);
        self.reference_meta["n_multi_spots"] = json!(counts.multi_spots);
        self.reference_meta["n_multi_barcodes"] = json!(counts.multi_barcodes);
        self.reference_meta["n_barcodes_with_n"] = json!(counts.ambiguous);
    }
}
