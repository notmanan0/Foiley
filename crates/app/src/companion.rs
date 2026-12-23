//! The companion executables shipped next to `foiley`: `foiley-studio` (the
//! GUI) and `foiley-import` (xflr5 / flow5 archives and STEP B-rep bodies).
//! The core binary stays free of their dependencies and runs them instead.

use crate::interchange::LegacyImport;
use foiley_core::{Progress, Vec3};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

/// `name` (without `.exe`): the path in `$FOILEY_<NAME>` (dashes as `_`,
/// `foiley-import` reads `FOILEY_IMPORT`), else next to the running
/// executable, else on `PATH`.
pub fn find(name: &str) -> Option<PathBuf> {
    let var = name.trim_start_matches("foiley-").replace('-', "_").to_uppercase();
    if let Some(p) = std::env::var_os(format!("FOILEY_{var}")) {
        return Some(PathBuf::from(p));
    }
    let file = if cfg!(windows) { format!("{name}.exe") } else { name.to_string() };
    let sibling = std::env::current_exe().ok().and_then(|e| e.parent().map(|d| d.join(&file)));
    if let Some(s) = sibling.filter(|s| s.is_file()) {
        return Some(s);
    }
    std::env::split_paths(&std::env::var_os("PATH")?).map(|d| d.join(&file)).find(|p| p.is_file())
}

fn import_exe() -> Result<PathBuf, String> {
    find("foiley-import").ok_or_else(|| "xflr5 / flow5 archives and STEP files need the foiley-import companion, which was not found next to foiley or on PATH".into())
}

/// A remark when the companion does not come from the same release as this
/// program: what one writes the other may not understand in full.
fn version_note(exe: &Path) -> Option<String> {
    let out = Command::new(exe).arg("--version").stdin(Stdio::null()).output().ok()?;
    let text = String::from_utf8_lossy(&out.stdout);
    let theirs = text.split_whitespace().last()?;
    let ours = env!("CARGO_PKG_VERSION");
    (theirs != ours).then(|| format!("{} is version {theirs}, but Foiley is version {ours}: use the files of one release together", exe.display()))
}

/// A unique temporary file name.
fn temp_path(tag: &str) -> PathBuf {
    use std::sync::atomic::{AtomicU64, Ordering};
    static SEQ: AtomicU64 = AtomicU64::new(0);
    let nanos = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0);
    std::env::temp_dir().join(format!("foiley-{}-{}-{nanos}-{tag}", std::process::id(), SEQ.fetch_add(1, Ordering::Relaxed)))
}

/// Removes the file when dropped.
struct TempFile(PathBuf);
impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// Run `foiley-import <input> --out <tmp> --wire <args>` (cancellable
/// through `p`) and read the wire JSON it wrote.  Also returns a remark when
/// the companion belongs to another release.
fn run_import<T: serde::de::DeserializeOwned>(input: &Path, args: &[String], p: &Progress) -> Result<(T, Option<String>), String> {
    let exe = import_exe()?;
    let note = version_note(&exe);
    let r = run_import_exe(&exe, input, args, p);
    match (r, note) {
        (Err(e), Some(note)) if !p.is_cancelled() => Err(format!("{e} ({note})")),
        (r, note) => r.map(|v| (v, note)),
    }
}

fn run_import_exe<T: serde::de::DeserializeOwned>(exe: &Path, input: &Path, args: &[String], p: &Progress) -> Result<T, String> {
    let out = TempFile(temp_path("import.json"));
    let mut child = Command::new(exe)
        .arg(input)
        .arg("--out")
        .arg(&out.0)
        .arg("--wire")
        .args(args)
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| format!("cannot start {}: {e}", exe.display()))?;
    let stderr = child.stderr.take();
    let err_text = std::thread::spawn(move || {
        let mut s = String::new();
        if let Some(mut e) = stderr {
            let _ = std::io::Read::read_to_string(&mut e, &mut s);
        }
        s
    });
    let status = loop {
        if let Some(st) = child.try_wait().map_err(|e| e.to_string())? {
            break st;
        }
        if p.is_cancelled() {
            let _ = child.kill();
            let _ = child.wait();
            return Err("cancelled by user".into());
        }
        std::thread::sleep(std::time::Duration::from_millis(5));
    };
    let err_text = err_text.join().unwrap_or_default();
    if !status.success() {
        let msg = err_text.trim().trim_start_matches("foiley-import: ");
        return Err(if msg.is_empty() { format!("foiley-import failed ({status})") } else { msg.to_string() });
    }
    let file = std::fs::File::open(&out.0).map_err(|e| format!("foiley-import wrote no output: {e}"))?;
    serde_json::from_reader(std::io::BufReader::new(file)).map_err(|e| format!("foiley-import output: {e}"))
}

/// Read an xflr5 `.xfl`, flow5 `.fl5` or `.plr` archive with `foiley-import`.
pub fn import_legacy(path: &Path) -> Result<LegacyImport, String> {
    let (mut import, note): (LegacyImport, _) = run_import(path, &[], &Progress::none())?;
    import.warnings.extend(note);
    Ok(import)
}

/// A STEP body tessellated by `foiley-import` to about `target` triangles,
/// in metres, with the reader's notes.
#[derive(serde::Serialize, serde::Deserialize)]
pub struct StepWire {
    pub triangles: Vec<[Vec3; 3]>,
    pub notes: Vec<String>,
}

/// Tessellate a STEP file with `foiley-import` (cancellable through `p`).
/// `unit` (metres per file unit) replaces the unit the file declares.
pub fn step_triangles(path: &Path, target: usize, unit: Option<f64>, p: &Progress) -> Result<(Vec<[Vec3; 3]>, Vec<String>), String> {
    let mut args = vec!["--target-triangles".into(), target.max(1).to_string()];
    if let Some(u) = unit {
        args.extend(["--units".into(), u.to_string()]);
    }
    let (mut w, note): (StepWire, _) = run_import(path, &args, p)?;
    w.notes.extend(note);
    Ok((w.triangles, w.notes))
}

/// [`step_triangles`] for STEP text held in memory.
pub fn step_triangles_from_bytes(bytes: &[u8], target: usize, unit: Option<f64>, p: &Progress) -> Result<(Vec<[Vec3; 3]>, Vec<String>), String> {
    let tmp = TempFile(temp_path("body.step"));
    std::fs::write(&tmp.0, bytes).map_err(|e| format!("{}: {e}", tmp.0.display()))?;
    step_triangles(&tmp.0, target, unit, p)
}
