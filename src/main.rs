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
use opentools::argparse::{Cli, Commands};
use opentools::run;
use opentools::utils::error::AppError;

fn main() {
    if let Err(e) = run_app() {
        // Use Display (thiserror) instead of `Debug`: the former is the
        // human-readable message, the latter prints enum variants and fields.
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

fn run_app() -> Result<(), AppError> {
    let cli = Cli::parse();

    match cli.command {
        Commands::TouchBarcode(args) => run::touchbarcode(args)?,
        Commands::MakeWhitelist(args) => run::makewhitelist(args)?,
        Commands::TilesMatch(args) => run::tilesmatch(args)?,
        Commands::BarcodeIndex(args) => run::barcode_index(args)?,
        Commands::CorrectBarcode(args) => run::correctbarcode(args)?,
    }

    Ok(())
}
