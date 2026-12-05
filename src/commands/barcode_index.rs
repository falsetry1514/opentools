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
use crate::argparse::barcode_index::{BarcodeIndexArgs, BarcodeIndexCommand, BuildIndexArgs};
use crate::barcode::correct::{BarcodeIndex, read_whitelist};
use crate::utils::error::AppError;

pub fn run(args: BarcodeIndexArgs) -> Result<(), AppError> {
    match args.command {
        BarcodeIndexCommand::Build(args) => build_index_file(args),
    }
}

fn build_index_file(args: BuildIndexArgs) -> Result<(), AppError> {
    let expected_len = args.mode.resolve_position(args.barcode_pos)?.len();
    let index = build_from_whitelist(&args.whitelist, expected_len, args.prefix_len)?;
    index.save(&args.output)?;
    eprintln!(
        "[barcode-index] whitelist: {} barcodes x {} bp; saved {}",
        index.len(),
        index.l(),
        args.output.display()
    );
    Ok(())
}

pub(super) fn build_from_whitelist(
    path: &str,
    expected_len: usize,
    prefix_len: usize,
) -> Result<BarcodeIndex, AppError> {
    let whitelist = read_whitelist(path)?;
    let l = whitelist.l();
    if l != expected_len {
        return Err(AppError::CommandError(format!(
            "whitelist is {l} bp but --mode expects {expected_len} bp"
        )));
    }
    BarcodeIndex::build(whitelist, prefix_len)
}
