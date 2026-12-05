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
use crate::argparse::{
    barcode_index::BarcodeIndexArgs, correctbarcode::CorrectBarcodeArgs,
    makewhitelist::MakeWhitelistArgs, tilesmatch::TilesMatchArgs, touchbarcode::TouchBarcodeArgs,
};
use crate::commands;
use crate::utils::error::AppError;

/// Build barcode mapping / whitelist / chip_info.
pub fn makewhitelist(args: MakeWhitelistArgs) -> Result<(), AppError> {
    commands::makewhitelist::run(args)
}

/// Extract barcode records from BCL/FASTQ into BGZF.
pub fn touchbarcode(args: TouchBarcodeArgs) -> Result<(), AppError> {
    commands::touchbarcode::run(args)
}

/// Find connected tile blocks matching a sample.
pub fn tilesmatch(args: TilesMatchArgs) -> Result<(), AppError> {
    commands::tilesmatch::run(args)
}

/// Build a reusable barcode index.
pub fn barcode_index(args: BarcodeIndexArgs) -> Result<(), AppError> {
    commands::barcode_index::run(args)
}

/// Correct barcodes against a whitelist or a prebuilt index.
pub fn correctbarcode(args: CorrectBarcodeArgs) -> Result<(), AppError> {
    commands::correctbarcode::run(args)
}
