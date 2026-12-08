//! The CLI's atomic text write.
//!
//! The library's atomic writer is internal plumbing (`reed-io`'s
//! `write::atomic`) and the facade no longer re-exports it (v0.7 F-04). The
//! two CLI call sites that write a whole text file in place (the convert log
//! and `popg`'s rendered windows) keep the same publication rule here: write a
//! sibling temporary created with `create_new`, then rename it over the target
//! so a reader sees either the complete old file or the complete new one.

use std::fs::OpenOptions;
use std::io::Write;
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

/// Process-local sequence for temporary names.
static TEMP_COUNTER: AtomicU64 = AtomicU64::new(0);

/// Writes `bytes` to `path` through a sibling temporary and a rename.
pub(crate) fn write_atomic(path: &Path, bytes: impl AsRef<[u8]>) -> std::io::Result<()> {
    let parent = match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    let name = path.file_name().ok_or_else(|| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "output path has no file name",
        )
    })?;
    let mut last = None;
    for _ in 0..16 {
        let tmp = parent.join(format!(
            ".{}.reed-tmp-{}-{}",
            name.to_string_lossy(),
            std::process::id(),
            TEMP_COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        match OpenOptions::new().write(true).create_new(true).open(&tmp) {
            Ok(mut file) => {
                let written = file
                    .write_all(bytes.as_ref())
                    .and_then(|()| file.flush())
                    .and_then(|()| file.sync_all());
                drop(file);
                if let Err(err) = written {
                    let _ = std::fs::remove_file(&tmp);
                    return Err(err);
                }
                return std::fs::rename(&tmp, path).inspect_err(|_| {
                    let _ = std::fs::remove_file(&tmp);
                });
            }
            Err(err) if err.kind() == std::io::ErrorKind::AlreadyExists => last = Some(err),
            Err(err) => return Err(err),
        }
    }
    Err(last.unwrap_or_else(|| std::io::Error::other("could not create a unique temporary")))
}
