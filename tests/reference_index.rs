//! A coordinate group and a text whitelist must yield identical OTBC payloads.
// ------------------
// 1. std
// ------------------
use std::{fs, path::Path, process::Command};

// ------------------
// 2. external crates
// ------------------
use parquet::file::reader::{FileReader, SerializedFileReader};
use tempfile::tempdir;

// ------------------
// 3. inner crate
// ------------------
// (none)

fn run(root: &Path, args: &[&str]) -> Vec<u8> {
    let output = Command::new(env!("CARGO_BIN_EXE_opentools"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

#[test]
fn identical_index_from_repeated_rows_and_counted_whitelist() {
    for (width, extra, layout) in [
        (8, &[][..], "direct+linear"),
        (17, &[][..], "hash+linear"),
        (32, &["--prefix-len", "2"][..], "dense"),
    ] {
        let tmp = tempdir().unwrap();
        let root = tmp.path();
        fs::write(
            root.join("p.toml"),
            "[chip]\nbarcode=\"read1:+:0-end\"\n[sample]\nbarcode=[\"read1:+:0-end\"]\n",
        )
        .unwrap();
        let mut reads = String::new();
        let mut whitelist = String::new();
        for (i, b) in ["T", "A", "N", "C", "G", "A"].iter().enumerate() {
            let seq = format!("{}{b}", "A".repeat(width - 1));
            reads.push_str(&format!(
                "@a:b:c:1:1101:{i}:1\n{seq}\n+\n{}\n",
                "I".repeat(width)
            ));
            whitelist.insert_str(0, &format!("{} 3\n", seq.to_lowercase()));
        }
        fs::write(root.join("reads"), reads).unwrap();
        fs::write(root.join("w"), whitelist).unwrap();
        run(
            root,
            &[
                "build-chip",
                "--chip-preset",
                "illumina-s4",
                "-1",
                "reads",
                "--preset",
                "p.toml",
                "-o",
                "chip",
            ],
        );
        let mut a = vec!["build-index", "-w", "w", "-o", "index"];
        let mut b = vec![
            "build-reference",
            "-I",
            "chip",
            "--tile-list",
            "11101",
            "-o",
            "ref",
            "--json",
        ];
        a.extend_from_slice(extra);
        b.extend_from_slice(extra);
        run(root, &a);
        let meta: serde_json::Value = serde_json::from_slice(&run(root, &b)).unwrap();
        let pq = SerializedFileReader::new(
            fs::File::open(root.join("ref/coordinates.parquet")).unwrap(),
        )
        .unwrap();
        let footer = pq.metadata().file_metadata();
        let columns = footer
            .schema_descr()
            .columns()
            .iter()
            .map(|c| c.name())
            .collect::<Vec<_>>();
        assert_eq!(
            columns,
            [
                "spot_id",
                "tile_id",
                "barcode",
                "x_pos",
                "y_pos",
                "n_coordinates"
            ]
        );
        let kv = footer
            .key_value_metadata()
            .unwrap()
            .iter()
            .find(|kv| kv.key == "opentools.reference")
            .unwrap();
        assert_eq!(
            serde_json::from_str::<serde_json::Value>(kv.value.as_ref().unwrap()).unwrap(),
            meta
        );
        assert_eq!(meta["transform"]["scale"], serde_json::json!([26.5, 26.5]));
        assert_eq!(meta["tiles"].as_object().unwrap().len(), 1);
        for tile in meta["tiles"].as_object().unwrap().values() {
            assert!(tile["dx"].is_number() && tile["dy"].is_number());
        }
        assert_eq!(meta["index_layout"], layout);
        assert_eq!(meta["n_barcodes"], 5);
        assert_eq!(meta["n_barcodes_with_n"], 1);
        assert_eq!(meta["n_multi_spots"], 2);
        assert_eq!(
            fs::read(root.join("index")).unwrap(),
            fs::read(root.join("ref/barcode.index")).unwrap()
        );
    }
}
