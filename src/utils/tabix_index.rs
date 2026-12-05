//! Build a tabix `.tbi` index from Rust via htslib, avoiding the `tabix`
//! command-line dependency.

// ------------------
// 1. std
// ------------------
use std::ffi::CString;
use std::path::Path;

// ------------------
// 2. external crates
// ------------------
use rust_htslib::htslib;

// ------------------
// 3. inner crate
// ------------------
use crate::utils::error::AppError;

/// Build a generic tabix index.
///
/// * `sc`/`bc`/`ec` are 1-based sequence/begin/end columns.
/// * `zero_based` corresponds to `tabix -0` (TBX_UCSC: BED-like, 0-based).
/// * `min_shift = 0` produces a `.tbi` (not `.csi`).
pub fn build_tabix_index(
    path: &Path,
    sc: i32,
    bc: i32,
    ec: i32,
    zero_based: bool,
    threads: i32,
) -> Result<(), AppError> {
    let path_str = path.to_str().ok_or_else(|| {
        AppError::CommandError(format!(
            "non-UTF-8 path cannot be indexed: {}",
            path.display()
        ))
    })?;
    let c_path = CString::new(path_str)
        .map_err(|_| AppError::CommandError(format!("path contains NUL: {}", path.display())))?;

    let mut conf = htslib::tbx_conf_t {
        preset: 0,
        sc,
        bc,
        ec,
        meta_char: b'#' as i32,
        line_skip: 0,
    };
    if zero_based {
        conf.preset |= htslib::TBX_UCSC as i32;
    }

    let ret =
        unsafe { htslib::tbx_index_build3(c_path.as_ptr(), std::ptr::null(), 0, threads, &conf) };

    match ret {
        0 => Ok(()),
        -2 => Err(AppError::CommandError(format!(
            "{} is not BGZF-compressed; cannot build tabix index",
            path.display()
        ))),
        other => Err(AppError::CommandError(format!(
            "tbx_index_build3 failed for {} (return code {other})",
            path.display()
        ))),
    }
}
