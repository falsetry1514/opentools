// ------------------
// 1. std
// ------------------
use std::{
    ffi::{CStr, CString},
    path::Path,
    ptr::{self, NonNull},
};

// ------------------
// 2. external crates
// ------------------
use rust_htslib::htslib as hts;

// ------------------
// 3. inner crate
// ------------------
use super::ResultBox;

/// One owned file/index pair. Each fetch replaces only the region iterator.
/// A returned row borrows the kstring until the next mutable reader operation.
pub(crate) struct ChipReader {
    file: NonNull<hts::BGZF>,
    index: NonNull<hts::tbx_t>,
    iter: Option<NonNull<hts::hts_itr_t>>,
    line: hts::kstring_t,
}

// SAFETY: no HTS handle is shared. Moving transfers exclusive ownership;
// unlike Send, Sync is intentionally not implemented.
unsafe impl Send for ChipReader {}

impl ChipReader {
    pub(crate) fn open(path: &Path) -> ResultBox<Self> {
        let path = CString::new(path.as_os_str().as_encoded_bytes())?;
        // SAFETY: paths are live NUL-terminated strings; both resources are
        // checked for allocation errors before use and released exactly once.
        unsafe {
            let file = NonNull::new(hts::bgzf_open(path.as_ptr(), c"r".as_ptr()))
                .ok_or("cannot open chip BGZF")?;
            let Some(index) = NonNull::new(hts::tbx_index_load(path.as_ptr())) else {
                hts::bgzf_close(file.as_ptr());
                return Err("invalid or missing Tabix index".into());
            };
            Ok(Self {
                file,
                index,
                iter: None,
                line: hts::kstring_t {
                    l: 0,
                    m: 0,
                    s: ptr::null_mut(),
                },
            })
        }
    }
    pub(super) fn names(&mut self) -> ResultBox<Vec<String>> {
        let mut n = 0;
        // SAFETY: HTSlib owns the strings in the live index. Only the pointer
        // array is caller-owned. Copy names before freeing the array.
        unsafe {
            let names = hts::tbx_seqnames(self.index.as_ptr(), &mut n);
            if names.is_null() {
                return Err("invalid or empty chip index".into());
            }
            let result = (0..n)
                .map(|i| Ok(CStr::from_ptr(*names.add(i as usize)).to_str()?.to_owned()))
                .collect();
            hts::hts_free(names.cast());
            result
        }
    }
    pub(crate) fn fetch(&mut self, tile: &str) -> ResultBox<()> {
        let name = CString::new(tile)?;
        // SAFETY: the index outlives each iterator. Replacing the region cannot
        // invalidate any borrowed rows because fetch requires a mutable borrow.
        unsafe {
            if let Some(old) = self.iter.take() {
                hts::hts_itr_destroy(old.as_ptr());
            }
            let tid = hts::tbx_name2id(self.index.as_ptr(), name.as_ptr());
            if tid < 0 {
                return Err(format!("missing tile {tile} in Tabix index").into());
            }
            self.iter = NonNull::new(hts::hts_itr_query(
                self.index.as_ref().idx,
                tid,
                0,
                i64::MAX,
                Some(hts::tbx_readrec),
            ));
            if self.iter.is_none() {
                return Err(format!("cannot fetch tile {tile}").into());
            }
        }
        Ok(())
    }
    #[inline]
    pub(crate) fn next_row(&mut self) -> ResultBox<Option<&[u8]>> {
        let iter = self.iter.ok_or("no tile selected")?;
        // SAFETY: this is tbx_itr_next with a reusable kstring. HTSlib writes
        // line.l initialized bytes on success. No slice survives reuse or Drop.
        unsafe {
            let status = hts::hts_itr_next(
                self.file.as_ptr(),
                iter.as_ptr(),
                ptr::addr_of_mut!(self.line).cast(),
                self.index.as_ptr().cast(),
            );
            if status == -1 {
                return Ok(None);
            }
            if status < 0
                || self.line.s.is_null()
                || self.line.l > self.line.m
                || self.line.l > isize::MAX as usize
            {
                return Err("invalid or truncated chip record".into());
            }
            Ok(Some(std::slice::from_raw_parts(
                self.line.s.cast(),
                self.line.l,
            )))
        }
    }
}
impl Drop for ChipReader {
    fn drop(&mut self) {
        // SAFETY: unique owners. Release iterator before the borrowed index.
        unsafe {
            if let Some(iter) = self.iter.take() {
                hts::hts_itr_destroy(iter.as_ptr());
            }
            hts::hts_free(self.line.s.cast());
            hts::tbx_destroy(self.index.as_ptr());
            hts::bgzf_close(self.file.as_ptr());
        }
    }
}
