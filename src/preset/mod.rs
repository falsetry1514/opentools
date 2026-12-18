//! Shared preset definitions and on-disk storage. No command-line dependencies.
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
use crate::utils::error::AppError;
pub(crate) mod chip;
pub(crate) mod document;
mod library;
pub(crate) mod registry;
pub(crate) use library::Preset;

pub(crate) fn invalid(reason: impl ToString) -> AppError {
    AppError::InvalidInput(reason.to_string())
}

fn check_name(name: &str) -> Result<(), AppError> {
    if name.is_empty()
        || !name
            .bytes()
            .all(|x| x.is_ascii_alphanumeric() || matches!(x, b'-' | b'_'))
    {
        return Err(invalid(
            "preset name must contain only letters, digits, - or _",
        ));
    }
    Ok(())
}
