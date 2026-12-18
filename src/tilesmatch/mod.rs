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
// (none)

mod display;
pub(crate) mod regions;
pub(crate) mod report;
pub(crate) mod scanner;
pub(crate) mod search;
pub(crate) use crate::utils::error::ResultBox;
