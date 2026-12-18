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

fn snapshot_reference(dir: &Path) -> [Vec<u8>; 2] {
    ["coordinates.parquet", "barcode.index"].map(|name| fs::read(dir.join(name)).unwrap())
}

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

#[test]
fn reuse_sample_directory_and_replace_only_requested_results() {
    let tmp = tempdir().unwrap();
    let root = tmp.path();
    let sample = root.join("sample");
    fs::create_dir(&sample).unwrap();
    let read = format!(
        "@run:L02:R001C012:12:34\n{}\n+\n{}\n",
        "ACGT".repeat(8),
        "I".repeat(32)
    );
    fs::write(sample.join("R1.fq"), &read).unwrap();
    run(
        root,
        &[
            "build-chip",
            "--chip-preset",
            "genemind",
            "-1",
            "sample/R1.fq",
            "-o",
            "chip",
        ],
    );
    run(
        root,
        &[
            "tilesmatch",
            "-I",
            "chip",
            "-1",
            "sample/R1.fq",
            "-n",
            "1",
            "--min-block-tiles",
            "1",
            "-o",
            "sample/match.json",
        ],
    );
    let matches = fs::read(sample.join("match.json")).unwrap();
    let mut args = vec![
        "build-reference",
        "--preset",
        "openst32bc",
        "-I",
        "chip/barcodes.txt.gz",
        "--matches",
        "sample/match.json",
        "--candidate-id",
        "1",
        "-o",
        "fresh",
    ];
    run(root, &args);
    *args.last_mut().unwrap() = "sample";
    run(root, &args);
    let check = || {
        for name in ["coordinates.parquet", "barcode.index"] {
            assert_eq!(
                fs::read(root.join("fresh").join(name)).unwrap(),
                fs::read(sample.join(name)).unwrap()
            );
        }
    };
    check();
    let reject = |args: &[&str], msg: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_opentools"))
            .current_dir(root)
            .args(args)
            .output()
            .unwrap();
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(msg),
            "{:?}",
            out
        );
    };
    let pq = sample.join("coordinates.parquet");
    let index = sample.join("barcode.index");
    fs::write(&pq, "old coordinates").unwrap();
    fs::write(&index, "old index").unwrap();
    reject(&args, "--force");
    assert_eq!(fs::read(&pq).unwrap(), b"old coordinates");
    args.push("--force");
    run(root, &args);
    check();
    let before = snapshot_reference(&sample);
    reject(
        &[
            "build-reference",
            "-I",
            "chip",
            "--tile-list",
            "999999",
            "--no-index",
            "--force",
            "-o",
            "sample",
        ],
        "tile",
    );
    assert_eq!(snapshot_reference(&sample), before);
    run(
        root,
        &[
            "build-reference",
            "-I",
            "chip",
            "--tile-list",
            "R001C012",
            "--no-index",
            "--force",
            "-o",
            "sample",
        ],
    );
    assert!(pq.is_file() && !index.exists());
    fs::write(&pq, &matches).unwrap();
    args[6] = "sample/coordinates.parquet";
    reject(&args, "overwrite input");
    assert_eq!(fs::read(&pq).unwrap(), matches);
    assert_eq!(fs::read(sample.join("match.json")).unwrap(), matches);
    assert_eq!(fs::read_to_string(sample.join("R1.fq")).unwrap(), read);
    assert_eq!(fs::read_dir(&sample).unwrap().count(), 3);
}
