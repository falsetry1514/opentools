// ------------------
// 1. std
// ------------------
use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

// ------------------
// 2. external crates
// ------------------
use rust_htslib::tbx::{Read, Reader};

// ------------------
// 3. inner crate
// ------------------
use opentools::utils::tabix_index::build_tabix_index;

fn query(reader: &mut Reader, tid: u64, start: u64, end: u64) -> Vec<Vec<u8>> {
    reader.fetch(tid, start, end).unwrap();
    reader.records().collect::<Result<_, _>>().unwrap()
}

#[test]
fn matches_rescanned_tabix_for_stream_and_sorted_writers() {
    let dir = std::env::temp_dir().join(format!(
        "opentools-tbi-{}-{}",
        std::process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir(&dir).unwrap();
    let input = dir.join("reads.fq");
    const N: usize = 18000;
    for (case, threads) in [
        ("ordered", "1"),
        ("ordered", "4"),
        ("fallback", "4"),
        ("genemind", "4"),
    ] {
        let mut file = BufWriter::new(File::create(&input).unwrap());
        for (lane, tile) in [(2, 1), (1, 2), (1, 3)] {
            let label = if case == "genemind" {
                format!("L01:R001C{tile:03}")
            } else {
                format!("{lane}:110{tile}")
            };
            for i in 0..N {
                let j = if case == "ordered" { i } else { N - i - 1 };
                // Equal Y, zero, sparse bins and the largest encodable Y.
                let y = if j == N - 1 {
                    (1 << 22) - 1
                } else {
                    (j / 2) * 16
                };
                writeln!(file, "@run:{label}:{i}:{y}\nACGTACGT\n+\nIIIIIIII").unwrap();
            }
        }
        file.flush().unwrap();
        let out = dir.join(format!("{case}-{threads}"));
        std::fs::write(
            dir.join("layout.toml"),
            r#"[chip]
barcode="read1:+:0-8"
[sample]
barcode=["read1:+:0-8"]"#,
        )
        .unwrap();
        let run = Command::new(env!("CARGO_BIN_EXE_opentools"))
            .arg("build-chip")
            .args([
                "--chip-preset",
                if case == "genemind" {
                    "genemind"
                } else {
                    "illumina-s4"
                },
                "-1",
            ])
            .arg(&input)
            .arg("-o")
            .arg(&out)
            .args(["--cores", threads, "--preset"])
            .arg(dir.join("layout.toml"))
            .output()
            .unwrap();
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );

        let table = out.join("barcodes.txt.gz");
        let baseline = out.join("baseline.gz");
        fs::hard_link(&table, &baseline).unwrap();
        build_tabix_index(&baseline, 1, 3, 3, true, 2).unwrap();
        let mut actual = Reader::from_path(&table).unwrap();
        let mut expected = Reader::from_path(&baseline).unwrap();
        assert_eq!(actual.seqnames(), expected.seqnames());
        assert_eq!(actual.seqnames().len(), 3);
        let mut seed = 42u32;
        for tid in 0..3 {
            let full = query(&mut actual, tid, 0, 1 << 22);
            assert_eq!(full.len(), N);
            assert!(full == query(&mut expected, tid, 0, 1 << 22));
            let mut ranges = vec![
                (0, 1),
                (1, 16),
                (16383, 16385),
                (131071, 131073),
                (200000, 210000),
                ((1 << 22) - 1, 1 << 22),
            ];
            for _ in 0..64 {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                let start = u64::from(seed % 150000);
                ranges.push((start, start + 1 + u64::from(seed % 3000)));
            }
            for (a, b) in ranges {
                assert!(
                    query(&mut actual, tid, a, b) == query(&mut expected, tid, a, b),
                    "{case}-{threads} tid={tid}, [{a}, {b})"
                );
            }
        }
    }
    fs::remove_dir_all(dir).unwrap();
}
