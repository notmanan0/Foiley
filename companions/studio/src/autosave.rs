//! Crash recovery: one autosave file per running Studio, the path of the
//! project it belongs to beside it, and a lock file that tells a crashed
//! session's autosave from that of a Studio that is still open.

use std::fs::{File, OpenOptions};
use std::path::{Path, PathBuf};
use std::time::SystemTime;

const PREFIX: &str = "foiley_autosave";

/// The autosave file of this session.
pub struct Slot {
    pub file: PathBuf,
    /// held locked while the session runs; the system lets go of it in a crash
    lock: File,
}

fn origin_file(autosave: &Path) -> PathBuf {
    autosave.with_extension("origin")
}

fn lock_file(autosave: &Path) -> PathBuf {
    autosave.with_extension("lock")
}

impl Slot {
    /// Claim an autosave name in `dir` that no session, running or crashed,
    /// has used.  `None`: the folder cannot be written.
    pub fn claim(dir: &Path) -> Option<Slot> {
        let pid = std::process::id();
        (0..1000).find_map(|k| {
            let file = dir.join(if k == 0 { format!("{PREFIX}_{pid}.foiley") } else { format!("{PREFIX}_{pid}_{k}.foiley") });
            if file.exists() {
                return None;
            }
            let lock = OpenOptions::new().write(true).create(true).truncate(false).open(lock_file(&file)).ok()?;
            lock.try_lock().ok()?;
            Some(Slot { file, lock })
        })
    }

    /// Record which file the autosaved project was opened from.
    pub fn note_origin(&self, origin: Option<&Path>) {
        let _ = match origin {
            Some(path) => std::fs::write(origin_file(&self.file), path.to_string_lossy().as_bytes()),
            None => std::fs::remove_file(origin_file(&self.file)),
        };
    }

    /// The project is saved or given up: nothing is left to recover.
    pub fn clear(&self) {
        remove(&self.file);
    }

    /// End of the session.  With `keep` the autosave stays, to be offered at
    /// the next start.
    pub fn close(self, keep: bool) {
        if !keep {
            self.clear();
        }
        let Slot { file, lock } = self;
        drop(lock);
        let _ = std::fs::remove_file(lock_file(&file));
    }
}

/// Delete an autosave and the note of its origin.
pub fn remove(autosave: &Path) {
    let _ = std::fs::remove_file(autosave);
    let _ = std::fs::remove_file(origin_file(autosave));
}

/// An autosave left behind by a session that is no longer running.
#[derive(Clone, Debug, PartialEq)]
pub struct Recovery {
    pub file: PathBuf,
    /// where the project was opened from or saved to, if it had a file
    pub origin: Option<PathBuf>,
    pub written: SystemTime,
}

impl Recovery {
    /// What the project is called, for the menu.
    pub fn label(&self) -> String {
        let name = self.origin.as_ref().and_then(|p| p.file_name()).map_or_else(|| "project without a file".into(), |n| n.to_string_lossy().into_owned());
        let minutes = self.written.elapsed().map_or(0, |d| d.as_secs() / 60);
        let age = match minutes {
            0..=119 => format!("{minutes} min ago"),
            120..=2879 => format!("{} h ago", minutes / 60),
            _ => format!("{} days ago", minutes / 1440),
        };
        format!("{name} ({age})")
    }
}

/// The autosaves in `dir` whose session has ended, newest first.
pub fn leftovers(dir: &Path) -> Vec<Recovery> {
    let Ok(entries) = std::fs::read_dir(dir) else { return vec![] };
    let mut found: Vec<Recovery> = entries
        .flatten()
        .filter_map(|entry| {
            let file = entry.path();
            let name = file.file_name()?.to_str()?;
            if !name.starts_with(PREFIX) || !name.ends_with(".foiley") {
                return None;
            }
            // a lock that is still held belongs to an open window
            if let Ok(lock) = OpenOptions::new().write(true).open(lock_file(&file)) {
                lock.try_lock().ok()?;
            }
            let origin = std::fs::read_to_string(origin_file(&file)).ok().filter(|p| !p.is_empty()).map(PathBuf::from);
            Some(Recovery { origin, written: entry.metadata().ok()?.modified().ok()?, file })
        })
        .collect();
    found.sort_by_key(|r| std::cmp::Reverse(r.written));
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_autosaves_of_ended_sessions_are_offered() {
        let dir = std::env::temp_dir().join(format!("foiley_autosave_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let a = Slot::claim(&dir).unwrap();
        std::fs::write(&a.file, "a").unwrap();
        a.note_origin(Some(Path::new("glider.foiley")));
        let b = Slot::claim(&dir).unwrap();
        assert_ne!(a.file, b.file, "two sessions share one autosave file");
        std::fs::write(&b.file, "b").unwrap();
        assert!(leftovers(&dir).is_empty(), "the autosave of an open session was offered");
        // a crash releases the lock and leaves the files
        let crashed = a.file.clone();
        drop(a);
        let left = leftovers(&dir);
        assert_eq!(left.len(), 1);
        assert_eq!((&left[0].file, left[0].origin.as_deref()), (&crashed, Some(Path::new("glider.foiley"))));
        b.close(false);
        remove(&crashed);
        assert!(leftovers(&dir).is_empty());
        std::fs::remove_dir_all(dir).unwrap();
    }
}
