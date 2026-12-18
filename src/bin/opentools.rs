//! Standalone Rust CLI. No Python interpreter required.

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
use opentools::{argparse, execute};

fn main() {
    if std::env::args_os().nth(1).as_deref() == Some(std::ffi::OsStr::new("chip-json")) {
        if let Err(error) = opentools::chip::protocol::serve() {
            eprintln!("{error}");
            std::process::exit(1);
        }
        return;
    }
    if let Err(e) = execute(argparse::Cli::parse().command) {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}
