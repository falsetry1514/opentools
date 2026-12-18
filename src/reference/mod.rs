// ------------------
// 1. std
// ------------------
use std::path::Path;

// ------------------
// 2. external crates
// ------------------
use ::parquet::data_type::ByteArray;
use serde_json::{Value, json};

// ------------------
// 3. inner crate
// ------------------
use crate::{
    barcode::{
        collection::BarcodeCollection,
        correct::{BarcodeIndex, WhitelistN},
    },
    chip::{
        calibration::Calibration,
        table::{ChipTable, Region},
    },
    index::barcode::IndexPlan,
    io::staging::Staging,
    utils::error::ResultBox,
};

mod coordinates;
mod metadata;
use coordinates::Counts;
mod parquet;
mod partition;
mod selection;

pub(crate) struct Reference {
    table: ChipTable,
    prefix_len: Option<usize>,
    whitelist_n: Option<WhitelistN>,
    reference_meta: Value,
    region: Region,
    width: usize,
    calibration: Calibration,
}
impl Reference {
    pub(crate) fn prepare(
        table: ChipTable,
        matches: Option<&Path>,
        candidate_id: Option<u64>,
        tile_list: &[String],
        prefix_len: Option<usize>,
        no_index: bool,
        preset: Option<&str>,
    ) -> ResultBox<Self> {
        let manifest = &table.info;

        let chip_id = manifest.chip_id.as_str();
        if chip_id.is_empty() {
            return Err("missing chip_id".into());
        }
        let (matches, ids) = selection::resolve(&table, chip_id, matches, candidate_id, tile_list)?;
        let region = table.region(&ids)?;
        let width = manifest.barcode_length;
        if !(2..=64).contains(&width) {
            return Err("invalid barcode length".into());
        }
        if width > 32 && !no_index {
            return Err("correction index supports up to 32 bases. Use --no-index".into());
        }
        if let Some(prefix) = prefix_len {
            BarcodeIndex::validate(width, prefix)?;
        }
        let calibration = table.chip.calibration(manifest)?;
        let info = metadata::initial(
            &table,
            &matches,
            &ids,
            candidate_id,
            prefix_len,
            &calibration,
        );
        let whitelist_n = if no_index {
            None
        } else {
            Some(crate::preset::Preset::load(preset)?.correction.whitelist_n)
        };
        Ok(Self {
            table,

            prefix_len,
            whitelist_n,
            reference_meta: info,
            region,
            width,
            calibration,
        })
    }
}

impl Reference {
    fn export(&mut self, dest: &Path) -> ResultBox<()> {
        let parts = self.extract_spots(dest)?;
        let mut writer = parquet::open(&dest.join("coordinates.parquet"))?;
        let mut collection = self.whitelist_n.map(|_| BarcodeCollection::default());
        self.write_coordinates(parts, &mut writer, &mut collection)?;

        let plan = collection
            .zip(self.whitelist_n)
            .map(|(rows, kind)| self.prepare_index(rows, kind))
            .transpose()?;
        parquet::finish(writer, &self.reference_meta)?;
        if let Some(plan) = plan {
            plan.build().save(&dest.join("barcode.index"))?;
        }
        Ok(())
    }

    fn extract_spots(&mut self, dest: &Path) -> ResultBox<partition::Buckets> {
        let (parts, layout, total) = partition::extract(&self.table, &self.region, dest)?;
        self.record_layout(&layout)?;
        self.reference_meta["n_spots"] = json!(total);
        Ok(parts)
    }

    fn write_coordinates(
        &mut self,
        parts: partition::Buckets,
        file: &mut parquet::Writer,
        barcodes: &mut Option<BarcodeCollection>,
    ) -> ResultBox<()> {
        let mut counts = Counts::default();
        let mut group_index = 0;
        let tiles = self
            .region
            .tiles
            .values()
            .map(|tile| (tile.id, tile))
            .collect();
        for (bucket, part) in parts.into_iter().enumerate() {
            let data = ByteArray::from(part.read()?);
            if data.is_empty() {
                continue;
            }
            let mut rows = coordinates::parse_spots(&data, self.width, &tiles)?;
            self.group_barcodes(&mut rows, &mut counts, barcodes)?;
            self.write_group(file, &rows)?;
            self.reference_meta["groups"][bucket.to_string()] = json!(group_index);
            group_index += 1;
        }
        self.record_counts(counts);
        Ok(())
    }

    fn prepare_index(
        &mut self,
        mut rows: BarcodeCollection,
        kind: WhitelistN,
    ) -> ResultBox<IndexPlan> {
        if self.reference_meta["n_barcodes"] != rows.len() as u64 {
            return Err("index and coordinate barcode counts differ".into());
        }
        rows.sort_groups();
        let plan = IndexPlan::new(rows, self.prefix_len, kind)?;
        self.reference_meta["prefix_len"] = json!(plan.prefix());
        self.reference_meta["index_layout"] = json!(plan.layout());
        self.reference_meta["n_barcodes_with_n"] = json!(plan.ambiguous());
        Ok(plan)
    }

    pub(crate) fn publish(mut self, output: &Path) -> ResultBox<Value> {
        let stage = Staging::new(output, ".reference-")?;
        self.export(stage.path())?;
        stage.publish(output)?;
        Ok(self.reference_meta)
    }
}
