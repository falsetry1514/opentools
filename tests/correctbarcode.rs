// ------------------
// 1. std
// ------------------
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

// ------------------
// 2. external crates
// ------------------
use tempfile::{TempDir, tempdir};

// ------------------
// 3. inner crate
// ------------------
// (none)

fn run(root: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_opentools"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap()
}

fn fixture() -> TempDir {
    let temp = tempdir().unwrap();
    fs::write(temp.path().join("w"), "AAAA\n").unwrap();
    assert!(
        run(temp.path(), &["build-index", "-w", "w", "-o", "idx"])
            .status
            .success()
    );
    temp
}

const ARGS: &[&str] = &[
    "correctbarcode",
    "--index",
    "idx",
    "-i",
    "q",
    "-o",
    "out",
    "--stats-out",
    "stats",
    "-@",
    "4",
];

#[test]
fn ordered_output_and_global_stats_across_batches() {
    let temp = fixture();
    let root = temp.path();
    let input = "aaaa 8\r\nAAAT\nNNNN\nCCCC\n".repeat(32768);
    fs::write(
        root.join("q"),
        format!("barcode\tcount\n{input}#comment\n\ncell_bc\nAAAT"),
    )
    .unwrap();
    let result = run(root, ARGS);
    assert!(result.status.success(), "{:?}", result.stderr);
    let rows = "AAAA\tAAAA\t=\nAAAT\tAAAA\tS4>A\nNNNN\t*\tX\nCCCC\t*\tX\n".repeat(32768);
    assert_eq!(
        fs::read_to_string(root.join("out")).unwrap(),
        format!("barcode\tmatch\tedit\n{rows}AAAT\tAAAA\tS4>A\n")
    );
    assert_eq!(
        fs::read_to_string(root.join("stats")).unwrap(),
        "edit\tn\nX\t65536\nS4>A\t32769\n=\t32768\n"
    );
}

#[test]
fn late_error_preserves_physical_line_number_and_removes_outputs() {
    let temp = fixture();
    let root = temp.path();
    fs::write(
        root.join("q"),
        format!("{}\n#skip\ncell_bc\nAAAAZ\n", "AAAA\n".repeat(131072)),
    )
    .unwrap();
    let result = run(root, ARGS);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("query line 131076:"));
    assert!(!root.join("out").exists() && !root.join("stats").exists());
    fs::write(root.join("stats"), "keep").unwrap();
    assert!(!run(root, ARGS).status.success());
    assert_eq!(fs::read_to_string(root.join("stats")).unwrap(), "keep");
    assert!(!root.join("out").exists());
}

#[test]
fn empty_or_exact_batch_has_one_header_and_no_repeated_tail() {
    let temp = fixture();
    let root = temp.path();
    for n in [0, 65535, 65536, 65537] {
        fs::write(root.join("q"), format!("{}#end\n", "AAAA\n".repeat(n))).unwrap();
        let result = run(
            root,
            &["correctbarcode", "--index", "idx", "-i", "q", "-@", "1"],
        );
        assert!(result.status.success());
        assert_eq!(
            result.stdout,
            format!("barcode\tmatch\tedit\n{}", "AAAA\tAAAA\t=\n".repeat(n)).as_bytes()
        );
    }
}
