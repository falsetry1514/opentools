// ------------------
// 1. std
// ------------------
use std::{
    fs,
    path::PathBuf,
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

// ------------------
// 2. external crates
// ------------------
use serde_json::Value;

// ------------------
// 3. inner crate
// ------------------
// (none)

struct Work(PathBuf);
impl Drop for Work {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap()
    }
}

#[test]
fn full_and_reverse_agree_across_n_windows_and_tiles() {
    let path = std::env::temp_dir().join(format!(
        "tiles-cli-{}-{}",
        std::process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir(&path).unwrap();
    let d = Work(path);
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_opentools"))
            .current_dir(&d.0)
            .args(args)
            .output()
            .unwrap()
    };
    let ok = |args: &[&str]| {
        let p = run(args);
        assert!(p.status.success(), "{}", String::from_utf8_lossy(&p.stderr));
        p.stdout
    };
    let fq = |id: &str, s: &str| format!("@{id}\n{s}\n+\n{}\n", "I".repeat(s.len()));
    let mut rows = String::new();
    for t in 1101..=1104 {
        for (i, b) in [
            "A".repeat(32),
            "A".repeat(32),
            "T".repeat(32),
            "A".repeat(10) + &"N".repeat(22),
            "N".repeat(10) + &"A".repeat(22),
            "N".repeat(20) + &"A".repeat(12),
            "N".repeat(32),
        ]
        .iter()
        .enumerate()
        {
            rows += &fq(&format!("inst:1:fc:1:{t}:12:{i}"), b)
        }
    }
    fs::write(d.0.join("chip.fq"), rows).unwrap();
    fs::write(
        d.0.join("sample.fq"),
        fq("x", &"A".repeat(32)) + &fq("y", &("N".to_owned() + &"A".repeat(31))),
    )
    .unwrap();
    fs::write(
        d.0.join("layout.toml"),
        "[chip]\nbarcode='read1:+:0-32'\n[sample]\nbarcode=['read1:+:0-32']\n",
    )
    .unwrap();
    ok(&[
        "build-chip",
        "-1",
        "chip.fq",
        "--preset",
        "layout.toml",
        "--chip-preset",
        "illumina-s4",
        "-o",
        "chip",
    ]);
    let build = [
        "build-tile-index",
        "-I",
        "chip",
        "--temp-dir",
        ".",
        "-@",
        "2",
    ];

    let mut args = vec![
        "tilesmatch",
        "-1",
        "sample.fq",
        "-I",
        "chip",
        "--json",
        "-@",
        "2",
    ];
    // These four tiles have no passing coarse-grid dependency.
    let absent = ok(&args);
    ok(&build);
    assert!(!run(&build).status.success());
    let indexed = ok(&args);
    assert_eq!(absent, indexed);
    let v: Value = serde_json::from_slice(&indexed).unwrap();
    assert_eq!(v["scores"].as_array().unwrap().len(), 4);
    for score in v["scores"].as_array().unwrap() {
        assert_eq!(score["total"], 7);
        assert_eq!(score["matched"], 5);
    }
    args.push("--full");
    assert_eq!(ok(&args), indexed);
    let tbi = d.0.join("chip/barcodes.txt.gz.tbi");
    fs::rename(&tbi, d.0.join("held.tbi")).unwrap();
    let mut subset = args[..args.len() - 1].to_vec();
    subset.extend(["--tile-list", "11101", "11102"]);
    let selected: Value = serde_json::from_slice(&ok(&subset)).unwrap();
    assert_eq!(selected["scores"].as_array().unwrap().len(), 2);
    subset.push("11109");
    assert!(!run(&subset).status.success());
    fs::rename(d.0.join("held.tbi"), &tbi).unwrap();
    fs::write(d.0.join("chip/tiles.index"), b"bad").unwrap();
    assert_eq!(ok(&args), indexed);
    args.pop();
    assert!(!run(&args).status.success());
}
