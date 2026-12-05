// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
use clap::ValueEnum;

// ------------------
// 3. inner crate
// ------------------
use crate::utils::{error::AppError, position::Position};

pub enum OpenstContext {
    Chip28,
    Tile28,
    Chip32,
    Tile32,
}

#[derive(ValueEnum, Clone, Copy, Debug)]
pub enum BarcodeMode {
    Openst28bc,
    Openst32bc,
    Custom,
}

// const OPENST_CHIP_PATTERN: &[u8] = b"NNNNNBNNBNNBNNBNNBNNBNNBNNBVNBNN";
// const OPENST_TILE_PATTERN: &[u8] = b"NNVNBVNNVNNVNNVNNVNNVNNVNNVNNNNN";

pub type BarcodeConfig = (Position, String);

impl BarcodeMode {
    /// Resolve the barcode length/position for barcode-list tools.
    pub fn resolve_position(self, barcode_pos: Option<Position>) -> Result<Position, AppError> {
        match (self, barcode_pos) {
            (Self::Openst28bc, None) => Ok(Self::openst(OpenstContext::Chip28)),
            (Self::Openst32bc, None) => Ok(Self::openst(OpenstContext::Chip32)),
            (Self::Custom, Some(pos)) => Ok(pos),
            (Self::Custom, None) => Err(AppError::InvalidInput(
                "custom barcode mode requires --barcode-pos".to_string(),
            )),
            _ => Err(AppError::InvalidInput(
                "--barcode-pos is only valid with --mode custom".to_string(),
            )),
        }
    }

    pub fn openst(context: OpenstContext) -> Position {
        match context {
            OpenstContext::Chip28 => Self::openst_chip(2, 30),
            OpenstContext::Tile28 => Self::openst_tile(2, 30),
            OpenstContext::Chip32 => Self::openst_chip(0, 32),
            OpenstContext::Tile32 => Self::openst_tile(0, 32),
        }
    }

    fn openst_chip(start: usize, end: usize) -> Position {
        Position::new(true, false, true, start, end)
    }

    fn openst_tile(start: usize, end: usize) -> Position {
        Position::new(true, false, false, start, end)
    }
}
