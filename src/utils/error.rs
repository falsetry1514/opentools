// ------------------
// 1. std
// ------------------
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use seq_io::fastq::{Error as SeqIoError, ErrorPosition};
use thiserror::Error;

// ------------------
// 3. inner crate
// ------------------
// (none)

#[derive(Debug, Error)]
pub enum FastqError {
    /// IO error
    #[error("IO error: {0}")]
    Io(#[from] std::io::Error),

    /// Sequence and quality lengths are not equal
    #[error("Unequal sequence/quality lengths: seq={seq}, qual={qual}, pos={pos:?}")]
    UnequalLengths {
        seq: usize,
        qual: usize,
        pos: ErrorPosition,
    },

    /// Invalid start byte (expected '@')
    #[error("Invalid start byte {found} at pos {pos:?}")]
    InvalidStart { found: u8, pos: ErrorPosition },

    /// Invalid separator byte (expected '+')
    #[error("Invalid separator byte {found} at pos {pos:?}")]
    InvalidSep { found: u8, pos: ErrorPosition },

    /// Truncated record found
    #[error("Unexpected end of file at pos {pos:?}")]
    UnexpectedEnd { pos: ErrorPosition },

    /// Buffer size limit reached
    #[error("Buffer size limit reached")]
    BufferLimit,
}

/// Unified error handling type for the application
///
/// Uses thiserror for deriving error handling, providing clear error context information
#[derive(Debug, Error)]
pub enum AppError {
    /// IO operation error: {0}
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    /// FASTQ parsing error
    #[error("FASTQ error: {0}")]
    Fastq(#[from] FastqError),

    /// HTSlib/tabix/BAM operation error: {0}
    #[error("HTSlib error: {0}")]
    Htslib(#[from] rust_htslib::errors::Error),

    /// Invalid input value/combination
    #[error("invalid input: {0}")]
    InvalidInput(String),

    /// Barcode extraction range exceeds the read length
    #[error(
        "barcode extraction region {start}-{end} exceeds sequence length {read_len} for read '{read_id}'"
    )]
    BarcodeRangeOutOfBounds {
        start: usize,
        end: usize,
        read_len: usize,
        read_id: String,
    },

    /// Tile is not present in the barcode file
    #[error("tile {tile_id} is not present in {path}")]
    TileNotFound { tile_id: u64, path: PathBuf },

    /// Unsupported operating system
    #[error("unsupported operating system")]
    UnsupportedOS,

    /// Required external command is missing
    #[error("required command '{command}' was not found. {hint}")]
    CommandNotFound { command: String, hint: String },

    /// Command execution failed: {0}
    #[error("Command execution failed: {0}")]
    CommandError(String),

    /// Early stop
    #[error("Early stop")]
    EarlyStop,
}

impl From<SeqIoError> for FastqError {
    fn from(err: SeqIoError) -> Self {
        match err {
            SeqIoError::Io(err) => FastqError::Io(err),
            SeqIoError::UnequalLengths { seq, qual, pos } => {
                FastqError::UnequalLengths { seq, qual, pos }
            }
            SeqIoError::InvalidStart { found, pos } => FastqError::InvalidStart { found, pos },
            SeqIoError::InvalidSep { found, pos } => FastqError::InvalidSep { found, pos },
            SeqIoError::UnexpectedEnd { pos } => FastqError::UnexpectedEnd { pos },
            SeqIoError::BufferLimit => FastqError::BufferLimit,
            // _ => AppError::FastqParseError(err),
        }
    }
}

impl From<SeqIoError> for AppError {
    fn from(err: SeqIoError) -> Self {
        AppError::Fastq(FastqError::from(err))
    }
}

pub(crate) type ResultBox<T> = Result<T, Box<dyn std::error::Error>>;
impl AppError {
    pub(crate) fn command(error: impl std::fmt::Display) -> Self {
        Self::CommandError(error.to_string())
    }
}
