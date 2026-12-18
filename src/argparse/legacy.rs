//! Temporary aliases for the root CLI. Remove this module at release.

// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
use clap::Command;

// ------------------
// 3. inner crate
// ------------------
// (none)

/// Register hidden aliases by clap field ID without rewriting argument values.
pub(super) fn attach(cli: Command) -> Command {
    cli.mut_subcommand("demux", |mut cmd| {
        for id in ["r1", "r2", "out1", "out2", "index"] {
            cmd = cmd.mut_arg(id, |arg| arg.alias(id));
        }
        cmd.mut_arg("cores", |arg| arg.short_alias('j'))
    })
    .mut_subcommand("build-chip", |cmd| {
        cmd.mut_arg("tile_list", |arg| arg.alias("tiles"))
            .mut_arg("cores", |arg| arg.alias("threads"))
    })
    .mut_subcommand("tilesmatch", |cmd| {
        cmd.mut_arg("reference", |arg| arg.alias("barcode-file"))
            .mut_arg("cores", |arg| arg.alias("threads"))
    })
}
