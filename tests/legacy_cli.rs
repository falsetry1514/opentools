//! Delete with the legacy-cli plugin.

// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
use clap::Parser;

// ------------------
// 3. inner crate
// ------------------
use opentools::argparse::Cli;

#[test]
fn legacy_flags_are_optional_and_scoped() {
    let args = [
        "opentools",
        "demux",
        "--read1",
        "r1.fq",
        "--read2",
        "r2.fq",
        "--index-read1",
        "i1.fq",
        "--index-read2",
        "i2.fq",
        "--output",
        "out.fq",
        "--paired-output",
        "paired.fq",
        "--barcode-index",
        "bc.idx",
        "--cores",
        "2",
    ];
    Cli::try_parse_from(args).unwrap();
    let enabled = cfg!(feature = "legacy-cli");
    for (index, alias) in [
        "--r1",
        "--r2",
        "--index-read1",
        "--index-read2",
        "--out1",
        "--out2",
        "--index",
        "-j",
    ]
    .into_iter()
    .enumerate()
    {
        let mut changed = args;
        changed[2 + index * 2] = alias;
        assert_eq!(
            Cli::try_parse_from(changed).is_ok(),
            enabled || matches!(alias, "--index-read1" | "--index-read2"),
            "{alias}"
        );
    }

    for (flag, expected) in [("--tile-list", true), ("--tiles", enabled)] {
        let result = Cli::try_parse_from([
            "opentools",
            "build-chip",
            "-1",
            "in.fq",
            "--chip-preset",
            "illumina-s4",
            "-o",
            "dest",
            flag,
            "3_2604",
        ]);
        assert_eq!(result.is_ok(), expected, "{flag}");
    }
}
