//! Check the public CLI and reject removed options.

// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
use clap::{CommandFactory, Parser};

// ------------------
// 3. inner crate
// ------------------
use opentools::argparse::Cli;

#[test]
fn removed_options_are_rejected() {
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
    fn check(base: &[&str], pairs: &[(&str, &str)]) {
        Cli::try_parse_from(base).unwrap();
        for &(current, removed) in pairs {
            let mut args = base.to_vec();
            let slot = args.iter().position(|s| *s == current).unwrap();
            args[slot] = removed;
            let err = Cli::try_parse_from(args)
                .err()
                .expect("removed option accepted");
            assert_eq!(
                err.kind(),
                clap::error::ErrorKind::UnknownArgument,
                "{removed}: {err}"
            );
        }
    }
    check(
        &args,
        &[
            ("--read1", "--r1"),
            ("--read2", "--r2"),
            ("--output", "--out1"),
            ("--paired-output", "--out2"),
            ("--barcode-index", "--index"),
            ("--cores", "-j"),
        ],
    );
    check(
        &[
            "opentools",
            "build-chip",
            "-1",
            "in.fq",
            "--chip-preset",
            "illumina-s4",
            "-o",
            "dest",
            "--tile-list",
            "3_2604",
            "--cores",
            "2",
        ],
        &[("--tile-list", "--tiles"), ("--cores", "--threads")],
    );
    check(
        &[
            "opentools",
            "tilesmatch",
            "-1",
            "in.fq",
            "--reference",
            "chip",
            "-o",
            "match.json",
            "--cores",
            "2",
        ],
        &[("--reference", "--barcode-file"), ("--cores", "--threads")],
    );
}

#[test]
fn stable_commands_and_primary_options() {
    let mut cli = Cli::command();
    cli.build();
    for (name, options) in [
        (
            "build-chip",
            &[
                "chip-preset",
                "preset",
                "read1",
                "read2",
                "index1",
                "index2",
                "bcl",
                "output",
            ][..],
        ),
        (
            "tilesmatch",
            &[
                "reference",
                "num-barcode",
                "threshold",
                "min-block-tiles",
                "full",
                "json",
                "output",
            ],
        ),
        (
            "build-reference",
            &[
                "reference",
                "matches",
                "candidate-id",
                "tile-list",
                "no-index",
                "output",
            ],
        ),
        ("build-tile-index", &["reference", "memory", "temp-dir"]),
        ("build-index", &["whitelist", "output", "preset"]),
        ("correctbarcode", &["index", "input", "output", "stats-out"]),
        (
            "demux",
            &[
                "read1",
                "read2",
                "index1",
                "index2",
                "output",
                "paired-output",
                "barcode-index",
                "stats",
                "cycle-stats",
            ],
        ),
    ] {
        let cmd = cli.find_subcommand(name).unwrap();
        for option in options.iter().copied().chain(["force"]) {
            assert!(
                cmd.get_arguments().any(|a| a.get_long() == Some(option)),
                "{name} --{option}"
            );
        }
    }
    let preset = cli.find_subcommand("preset").unwrap();
    for name in ["list", "show", "add", "edit", "remove", "export", "import"] {
        assert!(preset.find_subcommand(name).is_some());
    }
    cli.debug_assert();
}
