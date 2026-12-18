//! N-aware barcode correction. BarcodeIndex remains available at its public path.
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
pub use crate::index::barcode::{BarcodeIndex, DEFAULT_PREFIX_LEN};
pub(crate) use batch::CorrectionBatch;
pub use corrector::{
    Algorithm, AmbiguousPolicy, Correction, Corrector, EditKind, QueryN, Rules, WhitelistN,
};
pub(crate) use reader::read_collection;
pub use reader::{MAX_BARCODE_LEN, QuerySet, Whitelist, read_queries, read_whitelist};

mod batch;
mod candidate;
mod corrector;
mod reader;
