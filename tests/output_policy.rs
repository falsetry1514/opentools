//! Reuse directories, preserve inputs and commit only complete output sets.
// ------------------
// 1. std
// ------------------
use std::{fs, path::Path, process::Command};

// ------------------
// 2. external crates
// ------------------
use tempfile::tempdir;

// ------------------
// 3. inner crate
// ------------------
// (none)

fn invoke(root: &Path, args: &[&str], ok: bool) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_opentools"))
        .current_dir(root)
        .env("HOME", root)
        .env("TMPDIR", root)
        .args(args)
        .output()
        .unwrap();
    let msg = String::from_utf8_lossy(&out.stderr).into_owned();
    assert_eq!(out.status.success(), ok, "{args:?}: {msg}");
    msg
}

fn snapshot(root: &Path, names: &[&str]) -> Vec<Vec<u8>> {
    names
        .iter()
        .map(|p| fs::read(root.join(p)).unwrap())
        .collect()
}

fn check_replace(root: &Path, args: &[&str], names: &[&str]) {
    invoke(root, args, true);
    let expected = snapshot(root, names);
    for name in names {
        fs::write(root.join(name), "old").unwrap();
    }
    assert!(invoke(root, args, false).contains("--force"));
    assert!(snapshot(root, names).iter().all(|b| b == b"old"));
    let mut force = args.to_vec();
    force.push("--force");
    invoke(root, &force, true);
    assert_eq!(snapshot(root, names), expected);
}

fn read() -> String {
    format!(
        "@inst:1:fc:1:1101:12:34\n{}\n+\n{}\n",
        "ACGT".repeat(8),
        "I".repeat(32)
    )
}

#[test]
fn chip_rebuild_invalidates_only_after_success() {
    let d = tempdir().unwrap();
    let root = d.path();
    fs::create_dir(root.join("chip")).unwrap();
    fs::write(root.join("chip/reads"), read()).unwrap();
    fs::write(root.join("chip/notes"), "keep").unwrap();
    let mut build = vec![
        "build-chip",
        "--chip-preset",
        "illumina-s4",
        "-1",
        "chip/reads",
        "-o",
        "chip",
    ];
    invoke(root, &build, true);
    check_replace(
        root,
        &["build-tile-index", "-I", "chip", "-@", "1"],
        &["chip/tiles.index"],
    );
    let files = [
        "chip/chip.json",
        "chip/barcodes.txt.gz",
        "chip/barcodes.txt.gz.tbi",
        "chip/barcode_stats.tsv",
        "chip/tiles.index",
    ];
    let before = snapshot(root, &files);
    assert!(invoke(root, &build, false).contains("--force"));
    build.push("--force");
    fs::write(root.join("chip/reads"), "invalid").unwrap();
    invoke(root, &build, false);
    assert_eq!(snapshot(root, &files), before);
    fs::write(root.join("chip/reads"), read()).unwrap();
    invoke(root, &build, true);
    assert!(!root.join("chip/tiles.index").exists());
    assert_ne!(fs::read(root.join(files[0])).unwrap(), before[0]);
    assert_eq!(fs::read(root.join(files[1])).unwrap(), before[1]);
    assert_eq!(fs::read_to_string(root.join("chip/reads")).unwrap(), read());
    assert_eq!(fs::read(root.join("chip/notes")).unwrap(), b"keep");
    assert_eq!(fs::read_dir(root.join("chip")).unwrap().count(), 6);
}

#[test]
fn correction_and_paired_outputs_are_preserved_on_errors() {
    let d = tempdir().unwrap();
    let root = d.path();
    let seq = "ACGT".repeat(8);
    fs::write(root.join("w"), format!("{seq}\n")).unwrap();
    check_replace(
        root,
        &["build-index", "-w", "w", "-o", "nested/idx"],
        &["nested/idx"],
    );
    let mut correct = vec![
        "correctbarcode",
        "--index",
        "nested/idx",
        "-i",
        "q",
        "-o",
        "out/hits",
        "--stats-out",
        "stats/counts",
    ];
    fs::write(root.join("q"), format!("{seq}\n")).unwrap();
    let pair = ["out/hits", "stats/counts"];
    check_replace(root, &correct, &pair);
    let before = snapshot(root, &pair);
    assert!(String::from_utf8_lossy(&before[0]).contains(&format!("{seq}\t{seq}\t=")));
    correct.push("--force");
    fs::write(
        root.join("q"),
        format!("{}BAD!\n", format!("{seq}\n").repeat(65536)),
    )
    .unwrap();
    assert!(invoke(root, &correct, false).contains("65537"));
    assert_eq!(snapshot(root, &pair), before);

    for n in ["r1", "r2"] {
        fs::write(root.join(n), read()).unwrap();
    }
    let mut demux = vec![
        "demux",
        "-1",
        "r1",
        "-2",
        "r2",
        "-x",
        "nested/idx",
        "-o",
        "a/r1",
        "-p",
        "b/r2",
        "--stats",
        "stats/summary",
        "--cycle-stats",
        "stats/cycles",
    ];
    let names = ["a/r1", "b/r2", "stats/summary", "stats/cycles"];
    check_replace(root, &demux, &names);
    let expected = snapshot(root, &names);
    assert!(String::from_utf8_lossy(&expected[0]).contains(&format!("CB:Z:{seq}")));
    demux.push("--force");
    fs::write(root.join("r2"), "").unwrap();
    invoke(root, &demux, false);
    assert_eq!(snapshot(root, &names), expected);
    fs::write(root.join("r2"), read()).unwrap();
    demux[10] = "a/../a/r1";
    assert!(invoke(root, &demux, false).contains("distinct"));
    demux[10] = "r2";
    assert!(invoke(root, &demux, false).contains("overwrite input"));
    assert_eq!(fs::read_to_string(root.join("r2")).unwrap(), read());
    assert_eq!(snapshot(root, &names), expected);
}

#[test]
fn presets_are_installed_and_exported_as_a_set() {
    let d = tempdir().unwrap();
    let root = d.path();
    let import = ["preset", "import", "layout.toml", "--force"];
    let file = root.join("layout.toml");
    let installed = root.join(".config/opentools/presets/library/demo.toml");
    let preset = include_str!("../presets/library/openst32bc.toml");
    fs::write(&file, preset).unwrap();
    assert!(invoke(root, &import, false).contains("built-in"));
    let custom = preset.replace("openst32bc", "demo");
    fs::write(&file, &custom).unwrap();
    invoke(root, &import[..3], true);
    let revised = custom.replace("OpenST 32 bp", "Revised");
    fs::write(&file, &revised).unwrap();
    invoke(root, &import[..3], false);
    assert_eq!(fs::read_to_string(&installed).unwrap(), custom);
    invoke(root, &import, true);
    assert_eq!(fs::read_to_string(&installed).unwrap(), revised);
    fs::write(&file, "name='demo'\n[chip]\ntype='genemind'\n").unwrap();
    invoke(root, &import, false);
    assert_eq!(fs::read_to_string(&installed).unwrap(), revised);
    check_replace(
        root,
        &["preset", "export", "demo", "-o", "copy/demo.toml"],
        &["copy/demo.toml"],
    );
    let all = ["preset", "export", "--all", "-o", "copies", "--force"];
    fs::create_dir_all(root.join("copies/library")).unwrap();
    let last = root.join("copies/library/openst32bc.toml");
    fs::write(&last, "keep").unwrap();
    invoke(root, &all[..5], false);
    assert_eq!(fs::read(&last).unwrap(), b"keep");
    assert!(!root.join("copies/chip/genemind.toml").exists());
    invoke(root, &all, true);
    assert_eq!(fs::read_to_string(&last).unwrap(), preset);
    assert_eq!(
        fs::read_to_string(root.join("copies/library/demo.toml")).unwrap(),
        revised
    );
}

#[cfg(unix)]
#[test]
fn force_rejects_linked_inputs_and_symlinks() {
    let d = tempdir().unwrap();
    let root = d.path();
    fs::write(root.join("w"), "AAAA\n").unwrap();
    fs::hard_link(root.join("w"), root.join("hard")).unwrap();
    std::os::unix::fs::symlink("w", root.join("sym")).unwrap();
    std::os::unix::fs::symlink("missing", root.join("dangling")).unwrap();
    for name in ["w", "hard", "sym", "dangling", "."] {
        invoke(
            root,
            &["build-index", "-w", "w", "-o", name, "--force"],
            false,
        );
    }
    assert_eq!(fs::read(root.join("w")).unwrap(), b"AAAA\n");
    assert!(root.join("sym").is_symlink() && root.join("dangling").is_symlink());
}

#[cfg(unix)]
#[test]
fn bcl_stage_merges_only_generated_files() {
    use std::os::unix::fs::PermissionsExt;
    let d = tempdir().unwrap();
    let root = d.path();
    let tool = root.join("bcl-convert");
    fs::write(
        &tool,
        r#"#!/bin/sh
set -eu
while [ "$1" != "--output-directory" ]; do shift; done
out="$2"
mkdir -p "$out/Reports"
echo converted > "$out/Reports/summary.txt"
gzip -c reads > "$out/Undetermined_S0_R1_001.fastq.gz"
echo log
"#,
    )
    .unwrap();
    fs::set_permissions(&tool, fs::Permissions::from_mode(0o755)).unwrap();
    fs::create_dir(root.join("run")).unwrap();
    fs::write(root.join("run/RunInfo.xml"), "<RunInfo/>").unwrap();
    fs::write(root.join("reads"), read()).unwrap();
    fs::create_dir_all(root.join("chip/fastq/Reports")).unwrap();
    let report = root.join("chip/fastq/Reports/summary.txt");
    fs::write(&report, b"old").unwrap();
    let unrelated = root.join("chip/fastq/user.fastq");
    fs::write(&unrelated, b"keep").unwrap();
    let run = |extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_opentools"))
            .current_dir(root)
            .env("PATH", format!("{}:/bin:/usr/bin", root.display()))
            .env("HOME", root)
            .env("TMPDIR", root)
            .args([
                "build-chip",
                "--bcl",
                "run",
                "--chip-preset",
                "illumina-s4",
                "-o",
                "chip",
            ])
            .args(extra)
            .output()
            .unwrap()
    };
    let conflict = run(&[]);
    assert!(!conflict.status.success());
    assert!(String::from_utf8_lossy(&conflict.stderr).contains("summary.txt"));
    assert_eq!(fs::read(&report).unwrap(), b"old");
    assert!(!root.join("chip/chip.json").exists());
    let ok = run(&["--force"]);
    assert!(
        ok.status.success(),
        "{}",
        String::from_utf8_lossy(&ok.stderr)
    );
    assert_eq!(fs::read(&report).unwrap(), b"converted\n");
    assert_eq!(fs::read(&unrelated).unwrap(), b"keep");
    assert!(
        root.join("chip/fastq/Undetermined_S0_R1_001.fastq.gz")
            .is_file()
    );
    assert!(root.join("chip/chip.json").is_file());
}

#[test]
fn s4_statistics_retire_only_on_successful_platform_change() {
    let d = tempdir().unwrap();
    let root = d.path();
    fs::write(root.join("s4"), read()).unwrap();
    invoke(
        root,
        &[
            "build-chip",
            "--chip-preset",
            "illumina-s4",
            "-1",
            "s4",
            "-o",
            "chip",
        ],
        true,
    );
    let stats = root.join("chip/barcode_stats.tsv");
    let before = fs::read(&stats).unwrap();
    let cmd = [
        "build-chip",
        "--chip-preset",
        "genemind",
        "-1",
        "gm",
        "-o",
        "chip",
        "--force",
    ];
    fs::write(root.join("gm"), "bad").unwrap();
    invoke(root, &cmd, false);
    assert_eq!(fs::read(&stats).unwrap(), before);
    fs::write(
        root.join("gm"),
        read().replace("inst:1:fc:1:1101", "run:L02:R001C012"),
    )
    .unwrap();
    invoke(root, &cmd, true);
    assert!(!stats.exists());
    fs::write(&stats, b"unrelated").unwrap();
    invoke(root, &cmd, true);
    assert_eq!(fs::read(&stats).unwrap(), b"unrelated");
}
