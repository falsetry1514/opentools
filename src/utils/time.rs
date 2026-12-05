// ------------------
// 1. std
// ------------------
// (none)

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
