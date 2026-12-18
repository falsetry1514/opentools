// ------------------
// 1. std
// ------------------
use std::time::Instant;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
// (none)

pub(crate) mod regions;
pub(crate) mod report;
pub(crate) mod scanner;
pub(crate) mod search;
pub(crate) use crate::utils::error::ResultBox;

/// Optional diagnostics on stderr. Never include timing in the candidate report.
pub(crate) fn timed<T>(label: &str, run: impl FnOnce() -> T) -> T {
    if std::env::var_os("OPENTOOLS_TILESMATCH_TIMING").is_none() {
        return run();
    }
    let start = Instant::now();
    let result = run();
    eprintln!("tilesmatch\t{label}\t{:.9}", start.elapsed().as_secs_f64());
    result
}
