//! Spatial barcode processing for the OpenTools CLI.
//!
//! See [`argparse`] for preset formats and position examples.
//!
//! # Command lifecycle
//!
//! [`argparse`] holds raw CLI values. [`commands::execute`] dispatches each
//! command through `args.init()?.run()`. Implement validation and default
//! resolution on the raw argument type in its command module. Put execution
//! steps on the corresponding initialized type. Keep format-specific logic
//! in the modules that own those formats.
//!
//! # FASTQ processing
//!
//! - [`utils::fastq_iter`] opens plain or gzip inputs and synchronizes templates.
//! - [`barcode::iter::BarcodesIter::next_read`] lends a record without allocating
//!   an owned read. Sample IDs need no spatial fields.
//! - [`utils::position::Position`] selects the source, resolves the read interval
//!   and applies strand orientation to bases and quality scores.
//! - [`chip::header`] interprets spatial headers. Both ordered and partitioned
//!   chip writers share SpotReader for header and sequence extraction.
//! - [`chip::manifest`] describes the four-column v4 chip table.
#![doc = "\n"]
#![doc = include_str!("../docs/FORMATS.md")]

// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
pub use commands::execute;

pub mod argparse;
pub mod barcode;
pub mod commands;
mod preset;
pub mod utils;

pub mod chip;
mod index;
mod tilesmatch;

mod demux;
mod io;
mod reference;
mod sequence;
