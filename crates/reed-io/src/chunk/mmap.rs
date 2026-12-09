//! Read-only memory mapping for BGZF input — the workspace's single audited
//! `unsafe` site (doc_v0.7 F-09).
//!
//! `memmap2::Mmap::map` is sound only while the backing file is not modified
//! or truncated by **any** process for the lifetime of the mapping. Keeping
//! the call in one small module makes the allow-list and its contract
//! auditable: [`map_read_only`] wraps the system call behind a documented
//! internal contract, and [`MmapChunkSource::open`] is the public `unsafe`
//! entry point that states the caller obligation.
//!
//! # Removal plan
//!
//! This whitelist is not permanent. It disappears when either
//!
//! * `memmap2` grows a safe "map only if immutable" API that proves the
//!   snapshot (a kernel-level seal or an advisory lease), or
//! * reed's caller-side snapshot mechanism can hand out an owned immutable
//!   buffer instead of a mapping, so the mapping path can be deleted.
//!
//! Until then `ci/check-doc-drift.sh` asserts that this is the only file in
//! `crates/*/src` carrying `allow(unsafe_code)` and that this removal plan is
//! present, so the exception cannot spread or become permanent silently.
#![allow(unsafe_code)]

use std::fs::File;
use std::sync::Arc;

use memmap2::Mmap;

use crate::error::IoError;
use crate::header::HeaderFacts;

use super::bgzf::MmapChunkSource;

/// Maps `file` read-only and returns the shared mapping.
///
/// # Internal safety contract
///
/// This wrapper is `pub(super)` and safe so the rest of `reed-io` never needs
/// an `unsafe` block. Callers must still establish the mapping's precondition:
/// the backing file is not modified or truncated by any process while the
/// returned `Arc` is alive. In this workspace the only non-test caller is
/// [`MmapChunkSource::open`], whose `unsafe fn` signature and `# Safety`
/// section carry exactly that obligation to the end user; tests map freshly
/// written temporary files they never touch again.
///
/// # Errors
///
/// The underlying mapping failure (for example a file too large for the
/// address space or a platform without mmap).
pub(super) fn map_read_only(file: &File) -> Result<Arc<Mmap>, IoError> {
    // SAFETY: the caller upholds the immutability contract above; this module
    // is the one audited place where the mapping system call is made
    // (doc_v6 06 Y0 deleted the AVX-512 count kernel).
    let map = unsafe { Mmap::map(file) }?;
    Ok(Arc::new(map))
}

impl MmapChunkSource {
    /// Maps `file` and scans its header. The mapping is read-only and lives
    /// exactly as long as the source.
    ///
    /// # Errors
    ///
    /// Mapping failures (the caller falls back to the streaming reader) and
    /// [`IoError::Header`] when the header is missing or unparsable.
    ///
    /// # Safety
    ///
    /// `memmap2::Mmap::map` is sound only while the backing file is not
    /// modified or truncated by **any** process for the lifetime of the
    /// mapping — including every chunk the returned source hands out. The
    /// caller must establish that (a private, immutable snapshot); "I opened
    /// it read-only" is not sufficient, because another process can still
    /// truncate or rewrite the file, which is undefined behaviour (SIGBUS at
    /// best). This function is `unsafe` for exactly that reason (doc_v26
    /// V26-00 review): a safe `pub fn` would let safe code reach the
    /// contract-free case. reed's own input path does not call it.
    pub unsafe fn open(file: File) -> Result<(Self, HeaderFacts), IoError> {
        // SAFETY: the caller of this `unsafe fn` guarantees the backing file
        // is not modified for the mapping's lifetime (see the function's
        // `# Safety`).
        let map = map_read_only(&file)?;
        Self::from_mapping(map)
    }
}
