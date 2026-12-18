// ------------------
// 1. std
// ------------------
use std::time::Instant;

// ------------------
// 2. external crates
// ------------------
use chrono::Local;

// ------------------
// 3. inner crate
// ------------------
// (none)

/// Local, human-readable timestamp used in BGZF headers/footers and chip_info.
pub fn local_timestamp() -> String {
    Local::now().format("%Y-%m-%d %H:%M:%S %:z").to_string()
}

pub(crate) fn timing_enabled() -> bool {
    std::env::var_os("OPENTOOLS_TILESMATCH_TIMING").is_some()
}
/// Optional diagnostics on stderr. Never include timing in the candidate report.
pub(crate) fn timed<T>(label: &str, run: impl FnOnce() -> T) -> T {
    if !timing_enabled() {
        return run();
    }
    let start = Instant::now();
    let result = run();
    eprintln!("tilesmatch\t{label}\t{:.9}", start.elapsed().as_secs_f64());
    result
}
