// End-to-end regression for split barcodes, strand-aware UMI qualities, and dynamic end.

// ------------------
// 1. std
// ------------------
use std::{
    fs,
    path::Path,
    process::{Command, Output},
    time::{SystemTime, UNIX_EPOCH},
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
// (none)

fn invoke(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_opentools"))
        .args(args)
        .current_dir(dir)
        .output()
        .unwrap()
}

fn build_reference(dir: &Path) {
    fs::write(
        dir.join("chip.fq"),
        "@a:b:c:1:1101:1:1\nACGTACGT\n+\nIIIIIIII\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("layout.toml"),
        r#"[chip]
barcode="read1:+:0-8"
[sample]
barcode=["read1:+:0-8"]"#,
    )
    .unwrap();
    for (name, text) in [
        (
            "pair",
            r#"barcode=["read1:+:0-4","read1:+:8-12"]
umi=["read2:-:0-3"]
seq1="read1:+:4-8"
seq2="read2:+:3-end""#,
        ),
        ("single", r#"barcode=["read1:+:0-4","read1:+:8-12"]"#),
        (
            "umi",
            r#"barcode=["read1:+:0-8"]
umi=["read2:+:0-2"]
seq1="read2:+:2-end""#,
        ),
    ] {
        fs::write(
            dir.join(format!("{name}.toml")),
            format!("[sample]\n{text}"),
        )
        .unwrap();
    }
    for args in [
        &[
            "build-chip",
            "--chip-preset",
            "illumina-s4",
            "-1",
            "chip.fq",
            "--preset",
            "layout.toml",
            "-o",
            "chip",
        ][..],
        &[
            "build-reference",
            "-I",
            "chip",
            "--tile-list",
            "11101",
            "--prefix-len",
            "2",
            "-o",
            "reference",
        ][..],
    ] {
        let result = invoke(dir, args);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
}

#[test]
fn split_barcode_and_paired_fastq() {
    let dir = std::env::temp_dir().join(format!(
        "opentools-demux-{}-{}",
        std::process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir(&dir).unwrap();
    build_reference(&dir);
    let tail = "C".repeat(160);
    let r1 = ["ACGTTTTTACGA", "CCCCCCCCCCCC", "ACGT"]
        .iter()
        .enumerate()
        .map(|(i, s)| format!("@p{i}/1 instrument\n{s}\n+\n{}\n", "I".repeat(s.len())))
        .collect::<String>();
    let r2 = (0..3)
        .map(|i| format!("@p{i}/2 instrument\nACG{tail}\n+\nABC{}\n", "I".repeat(160)))
        .collect::<String>();
    fs::write(dir.join("r1"), r1).unwrap();
    fs::write(dir.join("r2"), r2).unwrap();
    let args = [
        "demux",
        "--barcode-index",
        "reference/barcode.index",
        "--read1",
        "r1",
        "--read2",
        "r2",
        "--preset",
        "pair.toml",
        "--output",
        "one",
        "--paired-output",
        "two",
        "-@",
        "2",
    ];
    let out = invoke(&dir, &args);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let header = "@p0 CB:Z:ACGTACGT\tUR:Z:CGT\tUY:Z:CBA";
    assert_eq!(
        fs::read_to_string(dir.join("one")).unwrap(),
        format!("{header}\nTTTT\n+\nIIII\n")
    );
    assert_eq!(
        fs::read_to_string(dir.join("two")).unwrap(),
        format!("{header}\n{tail}\n+\n{}\n", "I".repeat(160))
    );
    assert!(
        String::from_utf8_lossy(&out.stderr)
            .contains("matched=1 no_match=1 ambiguous=0 invalid_length=1")
    );
    // The public names and short forms must produce the same records as the baseline.
    for short in [false, true] {
        let flag = |long, brief| if short { brief } else { long };
        let first = flag("long.1", "short.1");
        let second = flag("long.2", "short.2");
        let result = invoke(
            &dir,
            &[
                "demux",
                flag("--barcode-index", "-x"),
                "reference/barcode.index",
                flag("--read1", "-1"),
                "r1",
                flag("--read2", "-2"),
                "r2",
                "--preset",
                "pair.toml",
                flag("--output", "-o"),
                first,
                flag("--paired-output", "-p"),
                second,
                flag("--cores", "-@"),
                "2",
            ],
        );
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        for (actual, expected) in [(first, "one"), (second, "two")] {
            assert_eq!(
                fs::read(dir.join(actual)).unwrap(),
                fs::read(dir.join(expected)).unwrap()
            );
        }
    }

    let se = invoke(
        &dir,
        &[
            "demux",
            "--barcode-index",
            "reference/barcode.index",
            "--read1",
            "r1",
            "--preset",
            "single.toml",
            "--output",
            "single",
        ],
    );
    assert!(se.status.success());
    assert_eq!(
        fs::read_to_string(dir.join("single")).unwrap(),
        "@p0/1 CB:Z:ACGTACGT\nACGTTTTTACGA\n+\nIIIIIIIIIIII\n"
    );
    fs::write(dir.join("r2"), "@wrong/2\nACGT\n+\nIIII\n").unwrap();
    let err = invoke(
        &dir,
        &[
            "demux",
            "--barcode-index",
            "reference/barcode.index",
            "--read1",
            "r1",
            "--read2",
            "r2",
            "--preset",
            "layout.toml",
            "--output",
            "invalid",
        ],
    );
    assert!(!err.status.success());
    assert!(!dir.join("invalid").exists());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn optional_tsv_outputs_and_failure_cleanup() {
    let dir = std::env::temp_dir().join(format!(
        "opentools-stats-{}-{}",
        std::process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir(&dir).unwrap();
    build_reference(&dir);
    fs::write(
        dir.join("a"),
        "@1\nACGTACGT\n+\n????????\n@2\nCCCCCCCC\n+\n!!!!!!!!\n",
    )
    .unwrap();
    fs::write(dir.join("b"), "@1\nACGT\n+\nIIII\n@2\nNTA\n+\n!II\n").unwrap();
    let run = |name: &str, extra: &[&str]| {
        let mut args = vec![
            "demux",
            "--barcode-index",
            "reference/barcode.index",
            "--read1",
            "a",
            "--read2",
            "b",
            "--preset",
            "umi.toml",
            "--output",
            name,
        ];
        args.extend_from_slice(extra);
        invoke(&dir, &args)
    };
    for (name, opts) in [
        ("one", vec!["--stats", "s"]),
        ("two", vec!["--cycle-stats", "c"]),
        ("both", vec!["--stats", "s2", "--cycle-stats", "c2"]),
    ] {
        let out = run(name, &opts);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(
            fs::read(dir.join(name)).unwrap(),
            b"@1 CB:Z:ACGTACGT\tUR:Z:AC\tUY:Z:II\nGT\n+\nII\n"
        );
    }
    for (left, right) in [("s", "s2"), ("c", "c2")] {
        assert_eq!(
            fs::read(dir.join(left)).unwrap(),
            fs::read(dir.join(right)).unwrap()
        );
    }
    let stats = fs::read_to_string(dir.join("s")).unwrap();
    assert!(stats.starts_with(
        "metric\tvalue\ninput_templates\t2\noutput_templates\t1\ndiscarded_templates\t1\n"
    ));
    assert!(stats.contains("barcode_q30\t8\n"));
    assert!(stats.contains("valid_umi\t1\n"));
    let cycles = fs::read_to_string(dir.join("c")).unwrap();
    assert!(cycles.starts_with("mate\tcycle\tbases\tq30\tn\tphred_sum\n"));
    assert!(cycles.contains("R2\t1\t2\t1\t1\t40\n"));
    assert!(cycles.ends_with("R2\t4\t1\t1\t0\t40\n"));
    assert!(
        !run("bad", &["--stats", "new", "--cycle-stats", "c"])
            .status
            .success()
    );
    assert_eq!(fs::read_to_string(dir.join("c")).unwrap(), cycles);
    assert!(!run("bad", &["--stats", "bad"]).status.success());
    fs::write(dir.join("b"), "").unwrap();
    assert!(
        !run("bad", &["--stats", "new", "--cycle-stats", "newcycles"])
            .status
            .success()
    );
    for f in ["bad", "new", "newcycles"] {
        assert!(!dir.join(f).exists());
    }
    fs::write(dir.join("a"), "").unwrap();
    assert!(
        run("empty", &["--stats", "new", "--cycle-stats", "newcycles"])
            .status
            .success()
    );
    assert_eq!(
        fs::read_to_string(dir.join("newcycles"))
            .unwrap()
            .lines()
            .count(),
        1
    );
    assert!(
        fs::read_to_string(dir.join("new"))
            .unwrap()
            .contains("input_templates\t0\n")
    );
    fs::remove_dir_all(dir).unwrap();
}
