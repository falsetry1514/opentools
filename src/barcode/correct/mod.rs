//! N-aware barcode correction.
//!
//! The public facade is [`BarcodeIndex`].  The implementation is split into:
//!
//! * `packed` - three-bitplane barcode representation;
//! * `index` - prefix-bucket index, scoring and tie handling;
//! * `format` - `OTBC10v2` save/load;
//! * `reader` - whitelist/query text readers used by the CLI.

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
pub use index::{AmbiguousPolicy, BarcodeIndex, Correction, DEFAULT_PREFIX_LEN, EditKind};
pub use reader::{MAX_BARCODE_LEN, QuerySet, Whitelist, read_queries, read_whitelist};

mod format;
mod index;
mod packed;
mod reader;

