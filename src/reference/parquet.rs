//! One CRC32 bucket per Parquet row group. Only one partition is expanded for sorting at a time.

// ------------------
// 1. std
// ------------------
use std::fs::File;
use std::path::Path;
use std::sync::Arc;

// ------------------
// 2. external crates
// ------------------
use parquet::basic::{Compression, ZstdLevel};
use parquet::data_type::{ByteArray, ByteArrayType, DoubleType, Int32Type, Int64Type};
use parquet::file::metadata::KeyValue;
use parquet::file::{properties::WriterProperties, writer::SerializedFileWriter};
use parquet::schema::parser::parse_message_type;
use serde_json::Value;

// ------------------
// 3. inner crate
// ------------------
use super::{Reference, ResultBox, codec, coordinates::Row};

const SCHEMA: &str = "message coordinates {
 required int64 spot_id (UINT_64);
 required int32 tile_id (UINT_32);
 required binary barcode (UTF8);
 required double x_pos;
 required double y_pos;
 required int32 n_coordinates (UINT_32);
}";

pub(super) type Writer = SerializedFileWriter<File>;
pub(super) fn open(path: &Path) -> ResultBox<Writer> {
    let schema = Arc::new(parse_message_type(SCHEMA)?);
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::try_new(3)?))
        .set_column_dictionary_enabled("barcode".into(), false)
        .set_column_dictionary_enabled("spot_id".into(), false)
        .build();
    let file = SerializedFileWriter::new(File::create(path)?, schema, Arc::new(props))?;
    Ok(file)
}

pub(super) fn finish(mut file: Writer, meta: &Value) -> ResultBox<()> {
    file.append_key_value_metadata(KeyValue::new(
        "opentools.reference".into(),
        meta.to_string(),
    ));
    file.close()?;
    Ok(())
}

impl Reference {
    pub(super) fn write_group(
        &self,
        file: &mut SerializedFileWriter<File>,
        rows: &[Row],
    ) -> ResultBox<()> {
        let mut group = file.next_row_group()?;
        macro_rules! column {
            ($kind:ty,$r:ident,$value:expr) => {{
                let mut col = group.next_column()?.ok_or("missing Parquet column")?;
                for chunk in rows.chunks(16384) {
                    let values = chunk.iter().map(|$r| $value).collect::<Vec<_>>();
                    col.typed::<$kind>().write_batch(&values, None, None)?;
                }
                col.close()?;
            }};
        }
        column!(Int64Type, r, r.spot as i64);
        column!(Int32Type, r, r.id as i32);
        // Limit decoded ASCII storage to one Parquet batch.
        {
            let mut col = group.next_column()?.ok_or("missing Parquet column")?;
            for chunk in rows.chunks(16384) {
                let mut ascii = vec![0; chunk.len() * self.width];
                for (row, out) in chunk.iter().zip(ascii.chunks_exact_mut(self.width)) {
                    codec::decode(row.barcode, out)?;
                }
                let data = ByteArray::from(ascii);
                let values: Vec<_> = (0..chunk.len())
                    .map(|i| data.slice(i * self.width, self.width))
                    .collect();
                col.typed::<ByteArrayType>()
                    .write_batch(&values, None, None)?;
            }
            col.close()?;
        }
        column!(DoubleType, r, self.calibration.micrometers(0, r.gx));
        column!(DoubleType, r, self.calibration.micrometers(1, r.gy));
        column!(Int32Type, r, r.n);
        group.close()?;
        Ok(())
    }
}
