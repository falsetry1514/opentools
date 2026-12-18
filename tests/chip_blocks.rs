// ------------------
// 1. std
// ------------------
use std::{
    fs::{self, File},
    io::{Read, Write},
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

// ------------------
// 2. external crates
// ------------------
use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};

// ------------------
// 3. inner crate
// ------------------
// (none)

#[test]
fn preserves_partial_blocks_and_last_tile() {
    let dir = std::env::temp_dir().join(format!(
        "opentools-chip-{}-{}",
        std::process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir_all(&dir).unwrap();
    let fastq = "run.fastq.gz";
    // Check partial and full output buffers.
    for (n, input) in [
        (30, fastq),
        (20560, fastq),
        (20561, fastq),
        (20562, fastq),
        (50000, fastq),
    ] {
        let mut gz = GzEncoder::new(File::create(dir.join(fastq)).unwrap(), Compression::fast());
        for i in 0..n {
            writeln!(
                gz,
                "@inst:1:fc:1:1101:12345:{} 1:N:0:1\n{}\n+\n{}",
                10000 + i,
                "ACGT".repeat(8),
                "I".repeat(32)
            )
            .unwrap();
        }
        gz.finish().unwrap();
        std::fs::write(
            dir.join("layout.toml"),
            r#"[chip]
barcode="read1:+:0-32"
[sample]
barcode=["read1:+:0-32"]"#,
        )
        .unwrap();
        let invoke = |args: &[&str]| {
            let out = Command::new(env!("CARGO_BIN_EXE_opentools"))
                .current_dir(&dir)
                .args(args)
                .args(["--cores", "2", "--preset", "layout.toml"])
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "{}",
                String::from_utf8_lossy(&out.stderr)
            );
            String::from_utf8(out.stdout).unwrap()
        };
        invoke(&[
            "build-chip",
            "--chip-preset",
            "illumina-s4",
            "-1",
            input,
            "--output",
            "out",
        ]);
        let mut rows = String::new();
        MultiGzDecoder::new(File::open(dir.join("out/barcodes.txt.gz")).unwrap())
            .read_to_string(&mut rows)
            .unwrap();
        let mut records = rows.lines().skip_while(|line| line.starts_with('#'));
        for i in 0..n {
            assert_eq!(
                records.next().unwrap(),
                format!("11101\t12345\t{}\t{}", 10000 + i, "ACGT".repeat(8))
            );
        }
        assert!(records.next().is_none());
        let stats = fs::read_to_string(dir.join("out/barcode_stats.tsv")).unwrap();
        assert!(stats.starts_with(&format!(
            "metric\tvalue\ntotal_records\t{n}\ntile_count\t1\nbarcode_len\t32\ncompleted_at\t"
        )));
        let report = invoke(&[
            "tilesmatch",
            "--read",
            fastq,
            "--reference",
            "out/barcodes.txt.gz",
            "-n",
            "0",
            "--report",
            "minimal",
            "--full",
            "--min-block-tiles",
            "1",
            "--threshold",
            "0",
        ]);
        assert!(report.contains("11101"), "{report}");
        fs::remove_dir_all(dir.join("out")).unwrap();
    }
    fs::remove_dir_all(dir).unwrap();
}
