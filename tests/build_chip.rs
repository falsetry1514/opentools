//! Exercise the packaged binary with no Python installation or runtime offset table.

// ------------------
// 1. std
// ------------------
use std::fs;
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

// ------------------
// 2. external crates
// ------------------
use rust_htslib::tbx::{Read, Reader};
use serde_json::Value;

// ------------------
// 3. inner crate
// ------------------
// (none)

#[test]
fn chip_tables_preserve_raw_coordinates() {
    let stamp = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let root = std::env::temp_dir().join(format!("ot-chip-{}-{stamp}", std::process::id()));
    fs::create_dir(&root).unwrap();
    for (platform, source, tile, expected) in [
        ("illumina-s4", "1:1101", "11101", "11101\t12\t34\tACGT"),
        (
            "genemind",
            "L02:R001C012",
            "R001C012",
            "R001C012\t12\t34\tACGT",
        ),
    ] {
        fs::write(
            root.join("run.fq"),
            format!("@a:b:c:{source}:12:34\nACGT\n+\nIIII\n"),
        )
        .unwrap();
        std::fs::write(
            root.join("layout.toml"),
            r#"[chip]
barcode="read1:+:0-end"
[sample]
barcode=["read1:+:0-end"]"#,
        )
        .unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_opentools"))
            .current_dir(&root)
            .env("PATH", "")
            .args([
                "build-chip",
                "-1",
                "run.fq",
                "--chip-preset",
                platform,
                "--preset",
                "layout.toml",
                "-o",
                platform,
            ])
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let dest = root.join(platform);
        let info: Value =
            serde_json::from_slice(&fs::read(dest.join("chip.json")).unwrap()).unwrap();
        let (_, _, manifest) = opentools::chip::manifest::load(&dest).unwrap();
        assert_eq!(serde_json::to_value(&manifest).unwrap(), info);
        assert_eq!(
            info["coordinate_space"],
            if platform == "illumina-s4" {
                "tile_local"
            } else {
                "global"
            }
        );
        assert_eq!(info["n_spots"], 1);
        let mut table = Reader::from_path(dest.join("barcodes.txt.gz")).unwrap();
        table.fetch(table.tid(tile).unwrap(), 34, 35).unwrap();
        assert_eq!(
            table.records().next().unwrap().unwrap(),
            expected.as_bytes()
        );
    }
    fs::remove_dir_all(root).unwrap();
}

struct Fixture(tempfile::TempDir);
impl Fixture {
    fn new() -> Self {
        Self(tempfile::tempdir().unwrap())
    }
    fn fq(&self, name: &str, id: &str, seq: &str) {
        fs::write(
            self.0.path().join(name),
            format!(
                "@run:L02:R001C012:{id}\n{seq}\n+\n{}\n",
                "I".repeat(seq.len())
            ),
        )
        .unwrap();
    }
    fn run(&self, args: &[&str], ok: bool) {
        let out = Command::new(env!("CARGO_BIN_EXE_opentools"))
            .current_dir(&self.0)
            .args([
                "build-chip",
                "--chip-preset",
                "genemind",
                "-@",
                "1",
                "-o",
                "out",
            ])
            .args(args)
            .output()
            .unwrap();
        assert_eq!(
            out.status.success(),
            ok,
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(self.0.path().join("out").exists(), ok);
        assert!(!fs::read_dir(&self.0).unwrap().any(|x| {
            x.unwrap()
                .file_name()
                .to_string_lossy()
                .starts_with(".build-chip-")
        }));
    }
}

#[test]
fn chip_segments_sync_before_concatenation() {
    let f = Fixture::new();
    f.fq("r1", "12:34/1", "ACGT");
    f.fq("r2", "12:35/2", "AGTC");
    fs::write(
        f.0.path().join("layout.toml"),
        r#"[chip]
barcode=["read2:-:0-3","read1:+:0-1","read1:-:2-end"]"#,
    )
    .unwrap();
    let args = ["-1", "r1", "-2", "r2", "--preset", "layout.toml"];
    f.run(&args, false);
    fs::write(f.0.path().join("r2"), "").unwrap();
    f.run(&args, false);
    f.fq("r2", "12:34/2", "AGTC");
    f.run(&args, true);
    let mut table = Reader::from_path(f.0.path().join("out/barcodes.txt.gz")).unwrap();
    table.fetch(table.tid("R001C012").unwrap(), 34, 35).unwrap();
    assert_eq!(
        table.records().next().unwrap().unwrap(),
        b"R001C012\t12\t34\tACTAAC"
    );
}
#[test]
fn genemind_accepts_openst28_and_rejects_implicit_bcl() {
    let f = Fixture::new();
    fs::write(f.0.path().join("RunInfo.xml"), "").unwrap();
    f.fq("r1", "12:34", &"A".repeat(32));
    f.run(&["-1", "."], false);
    f.run(&["--bcl", ".", "-1", "r1"], false);
    f.run(&["-1", "r1", "--preset", "openst28bc"], true);
    let info: Value =
        serde_json::from_slice(&fs::read(f.0.path().join("out/chip.json")).unwrap()).unwrap();
    assert_eq!(info["barcode_length"], 28);
    assert_eq!(info["scale_factor"], 3.7);
    assert_eq!(info["barcode_pos"], "read1:-:2-30");
}

#[test]
fn manifest_round_trip_multi_segment_custom() {
    use opentools::chip::manifest::ChipManifest;
    let data = serde_json::json!({
        "chip_type":"custom","chip_id":"demo","version":4,"spot_id_encoding":"tile20_x22_y22",
        "columns":["tile_id","x_raw","y_raw","barcode"],
        "tile_encoding":"row * 1000 + column","coordinate_space":"tile_local",
        "raw_coordinate_space":"tile_local","offset_file":"shifts.csv",
        "barcode_pos":["read2:-:0-2","read1:+:0-2"],"barcode_length":4,
        "lane":"Z2","n_tiles":1,"n_spots":2,
        "tiles":{"1001":{"name":"A1B1","label":"A1B1","reads":2,"dx":-5.5,"dy":2.0}},
        "lane_pattern":"Z2","tile_pattern":"A(?P<row>[0-9])B(?P<col>[0-9])",
        "width_um":7500.0,"height_um":5500.0,"global_bounds":[-4.5,4.0,94.5,202.0]
    });
    let manifest: ChipManifest = serde_json::from_value(data.clone()).unwrap();
    assert_eq!(manifest.physical_size_um(), Some((7500.0, 5500.0)));
    assert_eq!(manifest.bounds(true), Some([-4.5, 4., 94.5, 202.]));
    assert_eq!(serde_json::to_value(&manifest).unwrap(), data);
    for key in ["tile_pattern", "width_um", "height_um"] {
        let mut invalid = data.clone();
        invalid.as_object_mut().unwrap().remove(key);
        assert!(serde_json::from_value::<ChipManifest>(invalid).is_err());
    }
    let mut invalid = data;
    invalid["tiles"]["1001"]["reads"] = serde_json::json!("2");
    assert!(serde_json::from_value::<ChipManifest>(invalid).is_err());
}

#[test]
fn downstream_requires_manifest_and_rejects_chip_preset() {
    let f = Fixture::new();
    f.fq("input", "10:20", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT");
    f.run(&["-1", "input"], true);
    for args in [
        vec![
            "tilesmatch",
            "-n",
            "1",
            "-1",
            "input",
            "--tile-list",
            "1012",
            "--json",
        ],
        vec!["build-reference", "--tile-list", "1012", "-o", "ref"],
    ] {
        let run = |path: &str, extra: &[&str]| {
            Command::new(env!("CARGO_BIN_EXE_opentools"))
                .current_dir(&f.0)
                .args(&args)
                .args(["-I", path])
                .args(extra)
                .output()
                .unwrap()
        };
        let rejected = run("out", &["--chip-preset", "genemind"]);
        assert!(
            !rejected.status.success()
                && String::from_utf8_lossy(&rejected.stderr).contains("--chip-preset")
        );
        let meta = f.0.path().join("out/chip.json");
        let saved = f.0.path().join("held.json");
        fs::rename(&meta, &saved).unwrap();
        for path in ["out", "out/barcodes.txt.gz"] {
            let missing = run(path, &[]);
            assert!(
                !missing.status.success()
                    && String::from_utf8_lossy(&missing.stderr).contains("chip.json")
            );
            assert!(!f.0.path().join("ref").exists());
        }
        fs::rename(saved, meta).unwrap();
        let ok = run("out/barcodes.txt.gz", &[]);
        assert!(
            ok.status.success(),
            "{}",
            String::from_utf8_lossy(&ok.stderr)
        );
    }
}

#[test]
fn reject_duplicate_positions_and_overflow() {
    for positions in [
        ["12:34", "13:34", "12:34"],
        ["4194304:1", "0:1", "2:2"],
        ["1:4194304", "0:1", "2:2"],
    ] {
        let f = Fixture::new();
        let text = positions
            .iter()
            .map(|xy| {
                format!(
                    "@run:L01:R001C012:{xy}\n{}\n+\n{}\n",
                    "T".repeat(32),
                    "I".repeat(32)
                )
            })
            .collect::<String>();
        fs::write(f.0.path().join("input"), text).unwrap();
        f.run(&["-1", "input"], false);
    }
}

#[test]
fn unique_xy_is_scoped_to_each_tile() {
    for (kind, a, b) in [
        ("illumina-s4", "1:1101", "2:1101"),
        ("custom.toml", "Z2:A1B1", "Z2:A1B2"),
    ] {
        let f = Fixture::new();
        fs::write(f.0.path().join("custom.toml"),"[chip]\ntype='custom'\nlane_pattern='Z2'\ntile_pattern='A(?P<row>[0-9])B(?P<col>[0-9])'\n").unwrap();
        let build = |last: &str| {
            let text = [(a, 12), (a, 13), (last, 12)]
                .into_iter()
                .map(|(key, x)| {
                    format!(
                        "@run:{key}:{x}:34\n{}\n+\n{}\n",
                        "A".repeat(32),
                        "I".repeat(32)
                    )
                })
                .collect::<String>();
            fs::write(f.0.path().join("input"), text).unwrap();
            Command::new(env!("CARGO_BIN_EXE_opentools"))
                .current_dir(&f.0)
                .args([
                    "build-chip",
                    "--chip-preset",
                    kind,
                    "-1",
                    "input",
                    "-o",
                    "out",
                    "-@",
                    "1",
                ])
                .output()
                .unwrap()
        };
        let err = build(a);
        assert!(!err.status.success());
        assert!(String::from_utf8_lossy(&err.stderr).contains("duplicate spot XY"));
        assert!(!f.0.path().join("out").exists());
        let ok = build(b);
        assert!(
            ok.status.success(),
            "{}",
            String::from_utf8_lossy(&ok.stderr)
        );
        let path = f.0.path().join("out/chip.json");
        let mut meta: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
        assert_eq!(meta["version"], 4);
        assert_eq!(
            meta["columns"],
            serde_json::json!(["tile_id", "x_raw", "y_raw", "barcode"])
        );
        meta["version"] = serde_json::json!(3);
        fs::write(&path, serde_json::to_vec(&meta).unwrap()).unwrap();
        assert!(opentools::chip::manifest::load(&f.0.path().join("out")).is_err());
    }
}
