//! Atomic output files (doc_v26 V26-08 / V26-17).
//!
//! Every command used to `File::create` its output directly, truncating the
//! user's previous result before a single byte of the new one was written. A
//! mid-run failure, a process interrupt, or a later output failing left a
//! truncated or half-written file behind — and for multi-file reports, a mix
//! of old and new.
//!
//! [`AtomicFile`] writes to a sibling temporary name in the same directory
//! (created with `create_new`, so a pre-planted file or symlink is never
//! followed or truncated) and only on [`AtomicFile::commit`] syncs and
//! `rename`s it over the target. A rename within one directory is atomic on
//! every supported filesystem, so a reader of the final path sees either the
//! complete old file or the complete new one, never a partial write.
//!
//! # Contract
//!
//! The caller owns the [`File`] returned by [`AtomicFile::create`] and must
//! flush it (directly or by dropping its `BufWriter`) before calling
//! [`AtomicFile::commit`]; `commit` then syncs the data and renames. Nothing
//! is published until `commit`, and a dropped value removes the temporary.
//!
//! # Promise
//!
//! This is **per-file** atomicity. A command that writes several files
//! (stats reports, `popg`'s windowed tables, PCA's three outputs, DAPC's four)
//! commits them one by one, so a failure in the middle leaves the earlier
//! files new and the later ones old. That is stated in the CLI documentation;
//! a group-wide transaction would need a staging directory and rollback and is
//! deliberately not implemented.

use std::fs::{File, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

/// Process-wide counter for temporary names (one sequence per process).
static TEMP_COUNTER: AtomicU64 = AtomicU64::new(0);

/// Temporaries this process currently owns and may still publish.
///
/// The sweep must never remove a file another `AtomicFile` in this process is
/// still writing (review item 1): a long-running writer whose temporary has
/// not been touched for a minute is *active*, not stale, and deleting it makes
/// its commit fail. Age cannot tell the two apart, but ownership can — so
/// every temporary is registered here on creation and deregistered when it is
/// committed or dropped, and the sweep skips anything registered.
///
/// The mutex also covers the sweep's directory walk, so a temporary cannot be
/// created between the walk and the check.
///
/// # Global-lock exemption (doc_v0.7 F-19)
///
/// This registry is deliberately process-global rather than per-output: the
/// sweep of one output's directory must see the temporaries another output in
/// the same process is writing, and that is the property the V30 R10 contract
/// relies on. The lock is therefore exempted from the "no implicit global
/// locks" rule, with these bounds:
///
/// * **Scope**: held only for the registry read/write itself and, in
///   [`AtomicFile::create_with_parents`], for one directory walk plus the
///   bounded `create_new` retries. No I/O on a temporary's contents and no
///   caller code runs under the lock.
/// * **Lifetime**: one `Vec<PathBuf>` per process; entries exist exactly from
///   creation to commit/drop.
/// * **Poisoning**: a panic while the lock is held must not lose the table
///   (that would let a sweep delete a live temporary). Every acquisition
///   recovers with [`std::sync::PoisonError::into_inner`]; the contents are
///   still valid because mutations are a single `Vec` push/retain.
static LIVE_TEMPORARIES: std::sync::Mutex<Vec<PathBuf>> = std::sync::Mutex::new(Vec::new());

/// Locks the live-temporary registry, recovering the guard from poisoning.
///
/// A poisoned mutex means some writer panicked while the lock was held; the
/// `Vec` itself is still consistent (push/retain are atomic with respect to
/// unwinding). Dropping the table instead would make [`live_temp_paths`]
/// return an empty set and let a sweep delete files that are still being
/// written, so recovery is the only safe policy (doc_v0.7 F-19).
fn lock_registry<T>(registry: &std::sync::Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    registry
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// Deregisters `path` (idempotent: a path that was already removed is fine).
fn unregister_live(path: &Path) {
    let mut live = lock_registry(&LIVE_TEMPORARIES);
    live.retain(|p| p != path);
}

/// Registers a temporary owned by another subsystem of the same process
/// (doc_v30 R10: the spill files share this table, so a sweep can never
/// remove a temporary that is still being written).
///
/// `#[doc(hidden)]`: internal plumbing between `reed-io` and the spill owner,
/// not part of the facade surface.
#[doc(hidden)]
pub fn register_live_temp(path: &Path) {
    let mut live = lock_registry(&LIVE_TEMPORARIES);
    if !live.iter().any(|p| p == path) {
        live.push(path.to_path_buf());
    }
}

/// Releases a path registered with [`register_live_temp`].
///
/// `#[doc(hidden)]`, like the registration.
#[doc(hidden)]
pub fn unregister_live_temp(path: &Path) {
    unregister_live(path);
}

/// A snapshot of the registered temporaries (used by the spill sweep, which
/// keeps only names it can prove stale).
///
/// A poisoned registry is recovered, not treated as empty: returning `[]`
/// would tell the sweep that every name is orphaned (doc_v0.7 F-19).
///
/// `#[doc(hidden)]`, like the registration.
#[doc(hidden)]
#[must_use]
pub fn live_temp_paths() -> Vec<PathBuf> {
    lock_registry(&LIVE_TEMPORARIES).clone()
}

/// How many candidate names one output may burn through before giving up.
const TEMP_ATTEMPTS: usize = 16;

/// Removes temporaries left for `target` by a **crashed run of this same
/// process** — the one case `Drop` cannot handle.
///
/// The previous version swept every file matching `<name>.reed-tmp-*` older
/// than 60 s, which was unsafe in two ways (review item 3):
///
/// * it did not verify the trailing `-<pid>-<counter>` shape, so a user file
///   that merely shared the prefix would be deleted;
/// * it judged by age, not by liveness, so a *concurrent* run of the same
///   command that had been quiet for a minute would have its temporary
///   removed mid-write, and its commit would then fail.
///
/// It now removes only names whose pid field names this very process
/// (`<name>.reed-tmp-<our pid>-<digits>`) and that are older than
/// [`STALE_TEMP_SECS`]. Another process's temporary is never touched — a
/// crashed *other* process's leftovers stay, which is the conservative
/// choice: stale bytes are recoverable, deleted data is not. There is no
/// portable, race-free way to prove another pid is dead from a filename, so
/// this implementation does not pretend to.
///
/// Age alone still cannot separate "crashed 60 s ago" from "active but quiet
/// for 60 s", so a name this process **currently owns** is skipped
/// ([`LIVE_TEMPORARIES`]); the whole walk runs under that registry's lock, so
/// no temporary can be created between the check and the removal (review
/// item 1).
fn sweep_stale_temps(target: &Path, live: &[PathBuf]) {
    let Some(parent) = target.parent() else {
        return;
    };
    let name = target
        .file_name()
        .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
    let own_pid = std::process::id();
    let Ok(entries) = std::fs::read_dir(if parent.as_os_str().is_empty() {
        Path::new(".")
    } else {
        parent
    }) else {
        return;
    };
    let now = std::time::SystemTime::now();
    for entry in entries.flatten() {
        let file_name = entry.file_name().to_string_lossy().into_owned();
        // `<target name>.reed-tmp-<pid>-<counter>`, fully anchored: a suffix
        // that is not exactly digits is a user file and is left alone.
        let Some(suffix) = file_name.strip_prefix(&format!("{name}.reed-tmp-")) else {
            continue;
        };
        let Some((pid_text, counter_text)) = suffix.split_once('-') else {
            continue;
        };
        let Some(pid) = pid_text.parse::<u32>().ok() else {
            continue;
        };
        if counter_text.parse::<u64>().is_err() {
            continue;
        }
        // A temporary this process still owns is active, however quiet it
        // has been: never remove it (review item 1).
        if live.iter().any(|p| *p == entry.path()) {
            continue;
        }
        let old = entry
            .metadata()
            .and_then(|m| m.modified())
            .ok()
            .and_then(|m| now.duration_since(m).ok())
            .is_some_and(|age| age.as_secs() >= STALE_TEMP_SECS);
        if old && pid == own_pid {
            let _ = std::fs::remove_file(entry.path());
        } else if old {
            // Another process's temporary is never deleted: a reused PID
            // cannot be distinguished from a live writer. Do surface the
            // leftover so SIGINT's 261 MiB temporary is not silently
            // forgotten on the next run (doc_v27 V27-29).
            tracing::warn!(
                path = %entry.path().display(),
                pid,
                "stale temporary file remains; remove it manually"
            );
        }
    }
}

/// How old a leftover temporary must be before this process removes its own.
const STALE_TEMP_SECS: u64 = 60;

/// The candidate temporary path for `final_path`, `counter` generations on.
///
/// The name is a plain (non-dot) sibling: `.<file>` names are avoided because
/// a CLI test asserts nothing dot-prefixed is left in the working directory,
/// and because a leading dot would hide a long run's temporary in `ls`. It
/// does not look like the spill naming (`reed-<tag>-...`) either.
#[must_use]
pub fn temp_path(final_path: &Path, counter: u64) -> PathBuf {
    let name = final_path
        .file_name()
        .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
    final_path.with_file_name(format!("{name}.reed-tmp-{}-{counter}", std::process::id()))
}

/// An output file that becomes visible only on commit.
///
/// # Examples
///
/// ```no_run
/// # use std::io::Write as _;
/// # use reed_io::write::atomic::AtomicFile;
/// # fn demo() -> std::io::Result<()> {
/// let (out, mut file) = AtomicFile::create(std::path::Path::new("out.txt"))?;
/// file.write_all(b"contents")?;
/// file.flush()?;
/// drop(file);
/// out.commit()?;          // out.txt now holds "contents"
/// # Ok(())
/// # }
/// ```
#[derive(Debug)]
pub struct AtomicFile {
    temp: PathBuf,
    target: PathBuf,
    committed: bool,
}

impl AtomicFile {
    /// Creates the temporary sibling of `target` and hands out its handle.
    ///
    /// The parent directory is created when missing (matching the old
    /// `create_dir_all` calls for report prefixes); the temporary file itself
    /// uses `create_new` with bounded retries.
    ///
    /// # Errors
    ///
    /// I/O failures creating the directory or the temporary file, and
    /// `AlreadyExists` when every candidate name is taken (nothing was
    /// clobbered in that case).
    pub fn create(target: &Path) -> std::io::Result<(Self, File)> {
        Self::create_with_parents(target, false)
    }

    /// [`AtomicFile::create`], optionally creating missing parent
    /// directories.
    ///
    /// The default does **not** create them: a mistyped `-o dir/out.vcf`
    /// must fail, which is the contract every command had before. The
    /// report layouts that write into their own `_sfs/` subdirectories
    /// (`stats/writers/sfs.rs`) are the only callers that pass `true`.
    ///
    /// # Errors
    ///
    /// As [`AtomicFile::create`].
    pub fn create_with_parents(
        target: &Path,
        create_parents: bool,
    ) -> std::io::Result<(Self, File)> {
        if create_parents
            && let Some(parent) = target.parent()
            && !parent.as_os_str().is_empty()
            && !parent.exists()
        {
            std::fs::create_dir_all(parent)?;
        }
        // The sweep and the registration happen under one lock, so a
        // temporary created here can never be seen as stale by another
        // `create` in this process (review item 1).
        {
            let mut registry = lock_registry(&LIVE_TEMPORARIES);
            sweep_stale_temps(target, &registry);
            for _ in 0..TEMP_ATTEMPTS {
                let temp = temp_path(target, TEMP_COUNTER.fetch_add(1, Ordering::Relaxed));
                match OpenOptions::new().write(true).create_new(true).open(&temp) {
                    Ok(file) => {
                        registry.push(temp.clone());
                        return Ok((
                            Self {
                                temp,
                                target: target.to_path_buf(),
                                committed: false,
                            },
                            file,
                        ));
                    }
                    Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {}
                    Err(e) => return Err(e),
                }
            }
        }
        Err(std::io::Error::new(
            std::io::ErrorKind::AlreadyExists,
            format!(
                "cannot create a temporary file next to {}: all {TEMP_ATTEMPTS} candidate \
                 names are taken",
                target.display()
            ),
        ))
    }

    /// The temporary path (for a caller whose writer opens the path itself).
    ///
    /// The file already exists and is exclusively owned by this value; a
    /// writer that reopens it must not create or truncate it.
    #[must_use]
    pub fn temp_path(&self) -> &Path {
        &self.temp
    }

    /// The final path this file commits to.
    #[must_use]
    pub fn target_path(&self) -> &Path {
        &self.target
    }

    /// Syncs the temporary file and renames it over the target.
    ///
    /// The caller's handle must be flushed and closed first — every writer
    /// path in reed either writes through an unbuffered `File` or drops its
    /// `BufWriter` before committing. A failure at any step leaves the target
    /// untouched; the [`Drop`] impl removes the temporary.
    ///
    /// # Errors
    ///
    /// `sync_all` or rename failures.
    pub fn commit(mut self) -> std::io::Result<()> {
        let result = (|| {
            let temp = OpenOptions::new().write(true).open(&self.temp)?;
            temp.sync_all()?;
            drop(temp);
            std::fs::rename(&self.temp, &self.target)
        })();
        // Deregister on success and on failure alike: either the name is gone
        // (renamed) or `Drop` will remove it, so neither is "live" any more.
        if result.is_ok() {
            self.committed = true;
        }
        unregister_live(&self.temp);
        result
    }
}

impl Drop for AtomicFile {
    fn drop(&mut self) {
        // No longer active: the sweep may remove this name if it survives.
        unregister_live(&self.temp);
        if !self.committed {
            // Unlink never follows a symlink, and the name is ours. After a
            // successful commit this fails with NotFound and is ignored.
            let _ = std::fs::remove_file(&self.temp);
        }
    }
}

/// Writes `text` to `path` atomically (the `fs::write` replacement).
///
/// # Errors
///
/// As [`AtomicFile::create`] and [`AtomicFile::commit`].
pub fn write_atomic(path: &Path, text: impl AsRef<[u8]>) -> std::io::Result<()> {
    let (out, mut file) = AtomicFile::create(path)?;
    file.write_all(text.as_ref())?;
    file.flush()?;
    drop(file);
    out.commit()
}

/// An atomic output file with its buffered writer (doc_v28 V28-23).
///
/// Every command used to repeat the same five steps — `AtomicFile::create`,
/// wrap the handle in a `BufWriter`, write, flush, close, `commit` — with a
/// different buffer size and a different way of closing the handle (an
/// `Option` take, a `mem::replace` with a reopened `File`, a plain scope
/// exit). This type owns that sequence once.
///
/// Two publication seams are provided on purpose: [`Self::commit`] for a
/// command that publishes immediately, and [`Self::finish`] for one that must
/// prove the *input* complete first (the filter, `reed index`, the report
/// writers). It decides nothing about *when* to publish, and it promises
/// single-file atomicity only.
///
/// Dropping an unfinished value drops the `BufWriter` (a best-effort flush)
/// and the [`AtomicFile`], which removes the temporary.
#[derive(Debug)]
pub struct AtomicWriter {
    writer: Option<std::io::BufWriter<File>>,
    atomic: AtomicFile,
}

/// The default buffer size for [`AtomicWriter::create`].
pub const DEFAULT_BUFFER: usize = 8 << 10;

impl AtomicWriter {
    /// Creates the temporary sibling of `path` with a default buffer.
    ///
    /// # Errors
    ///
    /// As [`AtomicFile::create`].
    pub fn create(path: &Path) -> std::io::Result<Self> {
        Self::with_capacity(path, DEFAULT_BUFFER)
    }

    /// [`Self::create`] with an explicit buffer size.
    ///
    /// # Errors
    ///
    /// As [`AtomicFile::create`].
    pub fn with_capacity(path: &Path, capacity: usize) -> std::io::Result<Self> {
        Self::from_atomic(path, capacity, false)
    }

    /// [`Self::create`], optionally creating missing parent directories (the
    /// report layouts that write into their own subdirectories).
    ///
    /// # Errors
    ///
    /// As [`AtomicFile::create_with_parents`].
    pub fn create_with_parents(path: &Path, capacity: usize) -> std::io::Result<Self> {
        Self::from_atomic(path, capacity, true)
    }

    fn from_atomic(path: &Path, capacity: usize, create_parents: bool) -> std::io::Result<Self> {
        let (atomic, file) = AtomicFile::create_with_parents(path, create_parents)?;
        Ok(Self {
            writer: Some(std::io::BufWriter::with_capacity(capacity, file)),
            atomic,
        })
    }

    /// The temporary path (for diagnostics; it is not the published name).
    #[must_use]
    pub fn temp_path(&self) -> &Path {
        self.atomic.temp_path()
    }

    /// The final path this writer publishes to.
    #[must_use]
    pub fn target_path(&self) -> &Path {
        self.atomic.target_path()
    }

    /// Flushes and closes the handle, returning the unpublished owner.
    ///
    /// The caller commits it once its own integrity check passes.
    ///
    /// # Errors
    ///
    /// I/O failures while flushing or closing.
    pub fn finish(mut self) -> std::io::Result<AtomicFile> {
        self.flush_and_close()?;
        Ok(self.atomic)
    }

    /// Flushes, closes, and publishes the file.
    ///
    /// # Errors
    ///
    /// I/O failures while flushing, closing, syncing, or renaming.
    pub fn commit(mut self) -> std::io::Result<()> {
        self.flush_and_close()?;
        self.atomic.commit()
    }

    /// Flushes the buffer and drops the handle so the file is closed before a
    /// commit (or a deferred commit) can rename it.
    fn flush_and_close(&mut self) -> std::io::Result<()> {
        if let Some(mut writer) = self.writer.take() {
            writer.flush()?;
            // Dropping closes the handle. Nothing was written after the
            // flush, so no buffered byte can be lost.
        }
        Ok(())
    }
}

impl Write for AtomicWriter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match self.writer.as_mut() {
            Some(writer) => writer.write(buf),
            None => Err(std::io::Error::new(
                std::io::ErrorKind::BrokenPipe,
                "the atomic writer is already finished",
            )),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match self.writer.as_mut() {
            Some(writer) => writer.flush(),
            None => Ok(()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dir(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("reed-atomic-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("invariant: scratch dir");
        dir
    }

    fn entries(dir: &Path) -> Vec<String> {
        let mut names: Vec<String> = std::fs::read_dir(dir)
            .expect("invariant: dir")
            .filter_map(std::result::Result::ok)
            .map(|e| e.file_name().to_string_lossy().into_owned())
            .collect();
        names.sort();
        names
    }

    /// doc_v0.7 F-19: a poisoned registry is recovered with its contents, not
    /// silently replaced by an empty table (which would let a sweep delete
    /// live temporaries). A local mutex stands in for the process-wide one so
    /// poisoning never leaks across tests.
    #[test]
    fn poisoned_registry_is_recovered_with_its_contents() {
        let registry = std::sync::Mutex::new(vec![PathBuf::from("kept-temp")]);
        let poison = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _guard = registry.lock().expect("invariant: first lock");
            panic!("invariant: poison the local registry");
        }));
        assert!(poison.is_err(), "the panic must poison the mutex");
        assert!(registry.is_poisoned());

        {
            let mut live = lock_registry(&registry);
            assert_eq!(live.as_slice(), &[PathBuf::from("kept-temp")]);
            live.push(PathBuf::from("added-after-poison"));
        }
        // The flag stays set, but every later acquisition recovers the same
        // table rather than starting from an empty snapshot.
        assert!(registry.is_poisoned());
        assert_eq!(
            lock_registry(&registry).as_slice(),
            &[
                PathBuf::from("kept-temp"),
                PathBuf::from("added-after-poison")
            ]
        );
    }

    #[test]
    fn commit_publishes_the_new_content() {
        let dir = dir("publish");
        let target = dir.join("out.txt");
        std::fs::write(&target, b"old").expect("invariant: old file");
        let (out, mut file) = AtomicFile::create(&target).expect("invariant: create");
        file.write_all(b"new content").expect("invariant: write");
        file.flush().expect("invariant: flush");
        drop(file);
        out.commit().expect("invariant: commit");
        assert_eq!(std::fs::read(&target).unwrap(), b"new content");
        assert_eq!(entries(&dir), vec!["out.txt".to_string()]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The central V26-08 property: an abandoned output leaves the previous
    /// file exactly as it was, and no temporary file remains.
    #[test]
    fn dropping_without_commit_preserves_the_old_file() {
        let dir = dir("drop");
        let target = dir.join("out.txt");
        std::fs::write(&target, b"previous result").expect("invariant: old file");
        {
            let (_out, mut file) = AtomicFile::create(&target).expect("invariant: create");
            file.write_all(b"partial").expect("invariant: write");
            // No commit: drop must remove the temporary and change nothing.
        }
        assert_eq!(std::fs::read(&target).unwrap(), b"previous result");
        assert_eq!(entries(&dir), vec!["out.txt".to_string()]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A pre-existing file at a candidate temporary name must not be
    /// truncated or followed (the SEC-1 rule, applied to outputs).
    #[test]
    fn a_planted_temporary_name_is_skipped_not_truncated() {
        let dir = dir("planted");
        let target = dir.join("out.txt");
        let planted = temp_path(&target, TEMP_COUNTER.load(Ordering::Relaxed));
        std::fs::write(&planted, b"victim").expect("invariant: plant victim");
        let (out, _file) = AtomicFile::create(&target).expect("invariant: create");
        assert_ne!(out.temp_path(), planted, "must not reuse a taken name");
        assert_eq!(std::fs::read(&planted).unwrap(), b"victim");
        drop(out);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn write_atomic_replaces_the_content() {
        let dir = dir("write_atomic");
        let target = dir.join("out.txt");
        write_atomic(&target, "first").expect("invariant: create");
        assert_eq!(std::fs::read(&target).unwrap(), b"first");
        write_atomic(&target, "second").expect("invariant: overwrite");
        assert_eq!(std::fs::read(&target).unwrap(), b"second");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A SIGKILL leaves the temporary behind (no Drop runs); the next run in
    /// the same directory sweeps its own leftovers — and only its own.
    ///
    /// Review item 3: the old sweep deleted anything with the prefix older
    /// than 60 s, which could remove a user file or a concurrent process's
    /// live temporary.
    #[test]
    fn the_sweep_removes_only_our_own_stale_temporaries() {
        let dir = dir("sweep");
        let target = dir.join("out.txt");
        let pid = std::process::id();

        // Ours, old: swept.
        let ours_stale = temp_path(&target, 0);
        // Ours, fresh: kept (it may be a live run in this process).
        let ours_fresh = temp_path(&target, 1);
        // Another process's, old: kept (we cannot prove it is dead).
        let other_pid = dir.join(format!("out.txt.reed-tmp-{}-0", pid + 1));
        // A user file that merely shares the prefix: kept.
        let user_prefix = dir.join("out.txt.reed-tmp-notes");
        // A user file with a non-numeric pid field: kept.
        let user_pid = dir.join("out.txt.reed-tmp-backup-2026");
        // A different target's temporary: kept.
        let other_target = dir.join("other.txt.reed-tmp-0-0");

        for path in [
            &ours_stale,
            &ours_fresh,
            &other_pid,
            &user_prefix,
            &user_pid,
            &other_target,
        ] {
            std::fs::write(path, b"x").expect("invariant: write fixture");
        }
        // Age ours_stale and other_pid past the limit.
        let old = std::time::SystemTime::now() - std::time::Duration::from_secs(3600);
        for path in [&ours_stale, &other_pid] {
            let f = std::fs::OpenOptions::new()
                .write(true)
                .open(path)
                .expect("invariant: open");
            f.set_modified(old).expect("invariant: age");
        }

        let (out, _file) = AtomicFile::create(&target).expect("invariant: create");
        assert!(!ours_stale.exists(), "our own stale temporary is swept");
        assert!(ours_fresh.exists(), "a fresh temporary may be a live run");
        assert!(
            other_pid.exists(),
            "another process's temporary is never touched"
        );
        assert!(user_prefix.exists(), "a shared-prefix user file is kept");
        assert!(user_pid.exists(), "a non-numeric pid field is not ours");
        assert!(other_target.exists(), "another target's file is not ours");
        drop(out);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Review item 1: a second `AtomicFile` for the same target must not
    /// sweep the first one's temporary away, even when the first has been
    /// quiet for longer than the staleness window and both name this process.
    /// Age cannot separate "crashed" from "active but quiet"; the live
    /// registry can.
    #[test]
    fn a_live_sibling_temporary_is_not_swept() {
        let dir = dir("live");
        let target = dir.join("out.txt");
        // The first writer: open, then aged past the staleness window.
        let (first, mut file) = AtomicFile::create(&target).expect("invariant: first");
        let first_temp = first.temp_path().to_path_buf();
        file.write_all(b"still being written")
            .expect("invariant: write");
        file.set_modified(std::time::SystemTime::now() - std::time::Duration::from_secs(3600))
            .expect("invariant: age the file");

        // A second writer for the same target sweeps its own stale names.
        let (second, _file2) = AtomicFile::create(&target).expect("invariant: second");
        assert!(
            first_temp.exists(),
            "an active temporary must survive another create, however old it looks"
        );
        assert_ne!(first.temp_path(), second.temp_path());

        // Both can still commit (in either order).
        drop(file);
        second.commit().expect("invariant: second commits");
        first.commit().expect("invariant: first commits");
        assert_eq!(std::fs::read(&target).unwrap(), b"still being written");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// After the first writer is gone, its leftover name is no longer live and
    /// a later create may sweep it (the SIGKILL-recovery path).
    #[test]
    fn a_released_temporary_becomes_sweepable() {
        let dir = dir("released");
        let target = dir.join("out.txt");
        let (orphan, _file) = AtomicFile::create(&target).expect("invariant: orphan");
        let orphan_temp = orphan.temp_path().to_path_buf();
        // Make it look like a crashed run: old, and not committed.
        std::fs::OpenOptions::new()
            .write(true)
            .open(&orphan_temp)
            .expect("invariant: open")
            .set_modified(std::time::SystemTime::now() - std::time::Duration::from_secs(3600))
            .expect("invariant: age");
        drop(orphan); // deregisters, and Drop removes it
        // Recreate the same shape as if the process had died: write the name
        // by hand and age it, without registering it.
        std::fs::write(&orphan_temp, b"x").expect("invariant: orphan bytes");
        std::fs::OpenOptions::new()
            .write(true)
            .open(&orphan_temp)
            .expect("invariant: open")
            .set_modified(std::time::SystemTime::now() - std::time::Duration::from_secs(3600))
            .expect("invariant: age");
        let (_next, _file2) = AtomicFile::create(&target).expect("invariant: next");
        assert!(
            !orphan_temp.exists(),
            "an unregistered, stale, same-pid temporary is swept"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A missing output directory is an error by default — the pre-existing
    /// contract (`-o dir/out.vcf` with no `dir` fails, exit 1) — and only the
    /// explicit opt-in creates it.
    #[test]
    fn missing_parents_fail_unless_requested() {
        let dir = dir("parents");
        let target = dir.join("nested").join("out.txt");
        assert!(
            AtomicFile::create(&target).is_err(),
            "a missing parent must fail by default"
        );
        drop(AtomicFile::create_with_parents(&target, true).expect("invariant: create parents"));
        assert!(target.parent().expect("invariant: has parent").exists());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Two outputs in one directory never share a temporary name, even when
    /// created back to back (the multi-file report case).
    #[test]
    fn sibling_outputs_get_distinct_temporaries() {
        let dir = dir("siblings");
        let a = dir.join("p.txt");
        let b = dir.join("p.vmiss");
        let (out_a, _fa) = AtomicFile::create(&a).expect("invariant: a");
        let (out_b, _fb) = AtomicFile::create(&b).expect("invariant: b");
        assert_ne!(out_a.temp_path(), out_b.temp_path());
        // Same target twice: still distinct, never a collision.
        let (out_c, _fc) = AtomicFile::create(&a).expect("invariant: a again");
        assert_ne!(out_a.temp_path(), out_c.temp_path());
        drop((out_a, out_b, out_c));
        assert!(entries(&dir).is_empty(), "{:?}", entries(&dir));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
