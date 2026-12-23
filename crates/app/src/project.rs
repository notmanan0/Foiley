//! Project model and file exchange.

use crate::jobs::{read_cad, CadFormat, CadImport, CadSurface};
use foiley_foil2d::{Foil, FoilPolar};
use foiley_aero3d::{FoilDb, Plane, PlanePolar};
use serde::{Deserialize, Serialize};
use std::path::Path;

/// Project file format.  2: polar provenance (settings snapshot, geometry
/// hash, run manifest) and explicit families; 1 files migrate on load.
/// 3: XFoil 6.99 polars (integrated CDp, bottom Ncrit, wake controls), so
/// older builds refuse them instead of dropping those settings; 2 files
/// load unchanged.
pub const FORMAT_VERSION: u32 = 3;
/// Newest format this version reads.  4 is format 3 with one-sided wings on
/// the left or turned about z: older versions would silently build them
/// elsewhere, so only projects with such wings are written as 4.
const MAX_FORMAT: u32 = 4;

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Project {
    #[serde(default)]
    pub format: u32,
    #[serde(default)]
    pub name: String,
    #[serde(default)]
    pub foils: Vec<Foil>,
    #[serde(default)]
    pub foil_polars: Vec<FoilPolar>,
    #[serde(default)]
    pub planes: Vec<Plane>,
    #[serde(default)]
    pub plane_polars: Vec<PlanePolar>,
}

impl Project {
    pub fn new(name: &str) -> Self {
        Project { format: FORMAT_VERSION, name: name.into(), ..Default::default() }
    }

    /// A starter project: two NACA foils and the default glider.
    pub fn starter() -> Self {
        let mut p = Project::new("Untitled");
        for c in ["2412", "0009"] {
            if let Ok(f) = Foil::naca(c) {
                p.foils.push(f);
            }
        }
        p.planes.push(Plane::default_plane("NACA 2412", "NACA 0009"));
        p
    }

    pub fn load(path: &Path) -> Result<Project, String> {
        let file = std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut reader = std::io::BufReader::with_capacity(64 * 1024, file);
        // a list would be read as the project's fields in order
        let start = std::io::BufRead::fill_buf(&mut reader).map_err(|e| format!("{}: {e}", path.display()))?;
        if start.iter().find(|b| !b.is_ascii_whitespace()).is_some_and(|&b| b == b'[') {
            return Err(format!("{}: not a Foiley project (a list, not an object)", path.display()));
        }
        let mut p: Project = serde_json::from_reader(reader).map_err(|e| format!("{}: not a Foiley project ({e})", path.display()))?;
        if p.format == 0 && p.name.is_empty() && p.foils.is_empty() && p.foil_polars.is_empty() && p.planes.is_empty() && p.plane_polars.is_empty() {
            return Err(format!("{}: not a Foiley project (none of a project's keys are in it)", path.display()));
        }
        if p.format > MAX_FORMAT {
            return Err(format!("{} was written by a newer Foiley (format {})", path.display(), p.format));
        }
        if p.format < 2 {
            p.migrate_v1();
        }
        p.fill_polar_hashes();
        p.format = FORMAT_VERSION;
        Ok(p)
    }

    /// Format 1 -> 2: every 2D polar without a settings snapshot or manifest
    /// becomes a legacy member of the family its stored Mach, Ncrit and trip
    /// fields name; its geometry hash is that of the foil it is stored with.
    fn migrate_v1(&mut self) {
        for q in &mut self.foil_polars {
            if q.settings.is_none() && q.manifest.is_none() {
                q.legacy = true;
            }
        }
    }

    /// Give every 2D polar without a geometry hash the hash of its foil
    /// (legacy and imported polars), so later geometry edits are detected.
    fn fill_polar_hashes(&mut self) {
        if self.foil_polars.iter().all(|q| q.foil_hash.is_some()) { return; }
        let hashes: std::collections::HashMap<&str, foiley_core::hash::Hash32> =
            self.foils.iter().map(|f| (f.name.as_str(), f.geom_hash())).collect();
        for q in &mut self.foil_polars {
            if q.foil_hash.is_none() {
                q.foil_hash = hashes.get(q.foil.as_str()).copied();
            }
        }
    }

    /// Drop the 2D polars that no longer describe their foil: computed on
    /// other coordinates (hash mismatch), or deflected about a hinge that
    /// has moved.  Returns how many were dropped.
    pub fn drop_stale_polars(&mut self, foil: &str, old_hinge: Option<(f64, f64)>) -> usize {
        let Some(f) = self.foil(foil) else { return 0 };
        let (h, hinge) = (f.geom_hash(), f.hinge);
        let n = self.foil_polars.len();
        self.foil_polars.retain(|q| q.foil != foil || (q.foil_hash.is_none_or(|qh| qh == h) && (q.flap_deg == 0.0 || hinge == old_hinge)));
        n - self.foil_polars.len()
    }

    /// Save atomically (write to an exclusively created sibling temp file,
    /// then rename), in the lowest format that holds everything.
    pub fn save(&self, path: &Path) -> Result<(), String> {
        if is_device_path(path) {
            return Err(format!("{}: cannot save a project to a device", path.display()));
        }
        if path.is_dir() {
            return Err(format!("{}: is a directory", path.display()));
        }
        #[derive(Serialize)]
        struct ProjectWire<'a> {
            format: u32,
            name: &'a str,
            foils: &'a [Foil],
            foil_polars: &'a [FoilPolar],
            planes: &'a [Plane],
            plane_polars: &'a [PlanePolar],
        }
        let wire = ProjectWire {
            format: if self.planes.iter().flat_map(|p| &p.wings).any(|w| w.left_half || w.rz != 0.0) { MAX_FORMAT } else { FORMAT_VERSION },
            name: &self.name,
            foils: &self.foils,
            foil_polars: &self.foil_polars,
            planes: &self.planes,
            plane_polars: &self.plane_polars,
        };
        atomic_write_with(path, |w| serde_json::to_writer(w, &wire).map_err(|e| e.to_string()))
    }

    pub fn foil(&self, name: &str) -> Option<&Foil> {
        self.foils.iter().find(|f| f.name == name)
    }

    /// Unique name derived from `base`.
    pub fn unique_foil_name(&self, base: &str) -> String {
        unique_name(base, |n| self.foil(n).is_some())
    }

    /// Unique plane name derived from `base`.
    pub fn unique_plane_name(&self, base: &str) -> String {
        unique_name(base, |n| self.planes.iter().any(|p| p.name == n))
    }

    /// Add a foil and return the name it is stored under: its own, or a new
    /// one when the project has another shape of that name.  A foil that is
    /// already there (same shape and hinge) is not added again.
    pub fn place_foil(&mut self, f: &Foil) -> String {
        let hash = f.geom_hash();
        if let Some(g) = self.foils.iter().find(|g| is_name_or_copy(&g.name, &f.name) && g.hinge == f.hinge && g.geom_hash() == hash) {
            return g.name.clone();
        }
        let mut f = f.clone();
        f.name = self.unique_foil_name(&f.name);
        self.foils.push(f.clone());
        f.name
    }

    /// Add the result of one 3D run: `plane` and its foils from the project
    /// `from`, their 2D polars, and `polar`.  What the project already has is
    /// kept; a different plane or foil of the same name gets a new name.
    /// Returns a line for each thing stored under a new name.
    pub fn add_run(&mut self, from: &Project, plane: &Plane, mut polar: PlanePolar) -> Vec<String> {
        let mut notes = Vec::new();
        let mut names = std::collections::HashMap::new();
        for f in plane.foil_names().iter().filter_map(|n| from.foil(n)) {
            let name = self.place_foil(f);
            if name != f.name {
                notes.push(format!("the project has another foil '{}'; this one is stored as '{name}'", f.name));
            }
            names.insert(f.name.clone(), name);
        }
        for p in from.foil_polars.iter().filter(|p| names.contains_key(&p.foil)) {
            let mut p = p.clone();
            p.foil = names[&p.foil].clone();
            self.add_foil_polar(p);
        }
        let mut plane = plane.clone();
        for foil in plane.wings.iter_mut().flat_map(|w| &mut w.sections).flat_map(|s| [&mut s.foil_left, &mut s.foil_right]) {
            if let Some(name) = names.get(foil.as_str()) {
                foil.clone_from(name);
            }
        }
        let base = plane.name.clone();
        let known = self.planes.iter().filter(|p| is_name_or_copy(&p.name, &base)).find(|p| {
            plane.name.clone_from(&p.name);
            **p == plane
        });
        if known.is_none() {
            plane.name = self.unique_plane_name(&base);
            if plane.name != base {
                notes.push(format!("the project has another plane '{base}'; this one is stored as '{}'", plane.name));
            }
            self.planes.push(plane.clone());
        }
        polar.rename_plane(&plane.name);
        polar.follow_foil_renames(&names);
        self.add_plane_polar(polar);
        notes
    }

    /// Load missing foils referenced by `plane` from `dirs` (`.dat` files) or generate NACA designations.
    /// Returns the list of newly added foil labels.
    pub fn ensure_plane_foils(&mut self, plane: &Plane, dirs: &[&Path]) -> Vec<String> {
        let mut loaded = Vec::new();
        for name in plane.foil_names() {
            if self.foil(&name).is_some() {
                continue;
            }
            let mut found = false;
            for dir in dirs {
                let f = dir.join(format!("{name}.dat"));
                if let Ok(mut foil) = Foil::load(&f) {
                    foil.name = name.clone();
                    self.foils.push(foil);
                    loaded.push(name.clone());
                    found = true;
                    break;
                }
            }
            if !found {
                if let Some(Ok(mut f)) = foiley_foil2d::gen::naca::foil_from_name(&name) {
                    f.name = name.clone();
                    self.foils.push(f);
                    loaded.push(format!("{name} (generated)"));
                }
            }
        }
        loaded
    }

    /// Add or replace a foil (by name).  Replacing a foil's coordinates
    /// drops the polars computed on the old ones (geometry hash mismatch),
    /// and moving its hinge drops its deflected polars; a renamed note
    /// keeps them.
    pub fn upsert_foil(&mut self, f: Foil) {
        if let Some(i) = self.foils.iter().position(|g| g.name == f.name) {
            let old_hinge = self.foils[i].hinge;
            let name = f.name.clone();
            self.fill_polar_hashes();
            self.foils[i] = f;
            self.drop_stale_polars(&name, old_hinge);
        } else {
            self.foils.push(f);
        }
    }

    pub fn remove_foil(&mut self, name: &str) {
        self.foils.retain(|f| f.name != name);
        self.foil_polars.retain(|p| p.foil != name);
    }

    /// Rename the foil `old` to `new` in the foil list, its 2D polars and
    /// every wing section that uses it.  3D polars record the rename, so
    /// that their results still match the (unchanged) plane geometry.
    pub fn rename_foil(&mut self, old: &str, new: &str) {
        if old == new {
            return;
        }
        if let Some(f) = self.foils.iter_mut().find(|f| f.name == old) {
            new.clone_into(&mut f.name);
        }
        for p in self.foil_polars.iter_mut().filter(|p| p.foil == old) {
            new.clone_into(&mut p.foil);
        }
        for section in self.planes.iter_mut().flat_map(|pl| &mut pl.wings).flat_map(|w| &mut w.sections) {
            for foil in [&mut section.foil_left, &mut section.foil_right] {
                if foil == old {
                    new.clone_into(foil);
                }
            }
        }
        let renames = std::collections::HashMap::from([(old.to_owned(), new.to_owned())]);
        for p in &mut self.plane_polars {
            p.follow_foil_renames(&renames);
        }
    }

    /// Add or merge a 2D polar (same geometry and analysis settings). A
    /// polar without a geometry hash gets its foil's.
    pub fn add_foil_polar(&mut self, p: FoilPolar) -> (String, String) {
        // a deflected copy from an automatic batch goes under its base foil
        let mut p = crate::auto::adopt(p, |base| self.foil(base).map(|f| f.geom_hash()));
        if p.foil_hash.is_none() {
            p.foil_hash = self.foil(&p.foil).map(|f| f.geom_hash());
        }
        self.fill_polar_hashes();
        let key = p.key();
        let identity = p.identity();
        if let Some(q) = self.foil_polars.iter_mut().find(|q| q.foil == p.foil && q.re == p.re && q.identity() == identity) {
            for pt in p.points {
                q.insert(pt);
            }
            q.failed = p.failed;
        } else {
            self.foil_polars.push(p);
        }
        key
    }

    pub fn add_plane_polar(&mut self, p: PlanePolar) {
        if let Some(q) = self.plane_polars.iter_mut().find(|q| q.plane == p.plane && q.name == p.name) {
            *q = p;
        } else {
            self.plane_polars.push(p);
        }
    }

    /// Add a fuselage from an STL or STEP file to plane `plane`.
    /// `unit` is as in [`crate::jobs::CadImport`].
    pub fn import_fuselage(&mut self, path: &Path, plane: usize, unit: Option<f64>, target_triangles: usize) -> Result<String, String> {
        let format = CadFormat::from_path(path).ok_or("fuselage files must be .stl, .step or .stp")?;
        let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let name = path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "Fuselage".into());
        let req = CadImport { name: name.clone(), format, bytes, unit, target_triangles, body: 0 };
        let CadSurface { triangles, notes, warnings } = read_cad(&req, &foiley_core::Progress::none())?;
        let n = triangles.len();
        let pl = self.planes.get_mut(plane).ok_or("no such plane")?;
        let f = foiley_aero3d::Fuse::from_triangles(&name, triangles, 0.0);
        let len = f.length();
        pl.fuses.clear();
        pl.fuses.push(f);
        let mut msg = format!("fuselage '{name}': {n} triangles, length {len:.3} m");
        if notes.iter().any(|n| n.contains("face skipped") || n.contains(" skipped: ")) {
            msg = format!("WARNING: faces of this body are missing, so its area and volume are wrong. {msg}");
        }
        if n > 6000 {
            msg.push_str(" (large: panel analyses will be slow; consider a coarser export)");
        }
        for nt in notes.into_iter().chain(warnings) {
            msg.push_str(&format!("; {nt}"));
        }
        Ok(msg)
    }

    /// Foil database (shapes + polars) for the 3D analyses.
    pub fn foil_db(&self) -> FoilDb {
        let mut db = FoilDb::new();
        for f in &self.foils {
            db.add_foil(f);
        }
        for p in &self.foil_polars {
            db.add_polar(p);
        }
        db
    }

    /// Import any supported file: .dat (foil), .xml (plane), .txt/.pol
    /// (XFoil polar), .foiley/.json (project, merged).  Returns a summary.
    pub fn import(&mut self, path: &Path) -> Result<String, String> {
        let ext = path.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
        if matches!(ext.as_str(), "xfl" | "fl5" | "plr" | "avl") {
            let rep = crate::interchange::import_into(self, path)?;
            return Ok(rep.text());
        }
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let stem = path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        match ext.as_str() {
            "xml" => {
                let (mut pl, notes) = foiley_aero3d::xml::read_plane_notes(&text).map_err(|e| e.to_string())?;
                let dir = path.parent().unwrap_or(Path::new("."));
                let loaded = self.ensure_plane_foils(&pl, &[dir]);
                let missing: Vec<String> = pl.foil_names().into_iter().filter(|n| self.foil(n).is_none()).collect();
                if self.planes.iter().any(|p| p.name == pl.name) {
                    pl.name = self.unique_plane_name(&format!("{} (imported)", pl.name));
                }
                let mut msg = format!("plane '{}' with {} wing(s)", pl.name, pl.wings.len());
                if !loaded.is_empty() {
                    msg.push_str(&format!(", loaded foils {}", loaded.join(", ")));
                }
                if !missing.is_empty() {
                    msg.push_str(&format!("; foils still missing: {} (load their .dat files)", missing.join(", ")));
                }
                for n in notes {
                    msg.push_str(&format!("; {n}"));
                }
                self.planes.push(pl);
                Ok(msg)
            }
            "txt" | "pol" if text.contains("alpha") && text.contains("CL") => {
                let p = FoilPolar::from_xfoil_text(&text, &stem).ok_or("no polar data found")?;
                let msg = format!("polar {} for foil '{}' ({} points)", p.name, p.foil, p.points.len());
                self.add_foil_polar(p);
                Ok(msg)
            }
            "foiley" | "json" => {
                let other = Project::load(path)?;
                let msg = format!("{} foils, {} polars, {} planes, {} plane polars", other.foils.len(), other.foil_polars.len(), other.planes.len(), other.plane_polars.len());
                let mut foil_names = std::collections::HashMap::new();
                for f in other.foils {
                    let mut f = f;
                    let renamed = self.unique_foil_name(&f.name);
                    foil_names.insert(f.name.clone(), renamed.clone());
                    f.name = renamed;
                    self.foils.push(f);
                }
                for mut p in other.foil_polars {
                    if let Some(name) = foil_names.get(&p.foil) { p.foil = name.clone(); }
                    self.add_foil_polar(p);
                }
                let mut plane_names = std::collections::HashMap::new();
                for mut plane in other.planes {
                    for section in plane.wings.iter_mut().flat_map(|w| &mut w.sections) {
                        for foil in [&mut section.foil_left, &mut section.foil_right] {
                            if let Some(name) = foil_names.get(foil) { *foil = name.clone(); }
                        }
                    }
                    let base = plane.name.clone();
                    plane.name = self.unique_plane_name(&base);
                    plane_names.insert(base, plane.name.clone());
                    self.planes.push(plane);
                }
                for mut p in other.plane_polars {
                    if let Some(name) = plane_names.get(&p.plane) { p.rename_plane(name); }
                    p.follow_foil_renames(&foil_names);
                    self.add_plane_polar(p);
                }
                Ok(msg)
            }
            _ => {
                let mut f = Foil::load(path).map_err(|e| e.to_string())?;
                f.name = self.unique_foil_name(&f.name);
                let msg = format!("foil '{}' ({} points)", f.name, f.n());
                self.foils.push(f);
                Ok(msg)
            }
        }
    }
}

/// Whether `name` is `base` or a copy named after it by `unique_name`.
fn is_name_or_copy(name: &str, base: &str) -> bool {
    name.strip_prefix(base).is_some_and(|rest| rest.is_empty() || rest.strip_prefix(" (").and_then(|r| r.strip_suffix(')')).is_some_and(|n| n.parse::<usize>().is_ok()))
}

fn unique_name(base: &str, exists: impl Fn(&str) -> bool) -> String {
    if !exists(base) {
        return base.to_string();
    }
    (2..).map(|i| format!("{base} ({i})")).find(|n| !exists(n)).unwrap()
}

/// Write `path` atomically through an exclusively created temporary sibling and rename.
pub fn atomic_write_with(path: &Path, write: impl FnOnce(&mut std::io::BufWriter<std::fs::File>) -> Result<(), String>) -> Result<(), String> {
    use std::io::Write;
    use std::sync::atomic::{AtomicU64, Ordering};
    static TMP_SEQ: AtomicU64 = AtomicU64::new(0);
    let stem = path.file_name().ok_or_else(|| format!("{}: not a file name", path.display()))?.to_string_lossy();
    let dir = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or_else(|| Path::new("."));
    let pid = std::process::id();
    let (file, tmp) = loop {
        let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let candidate = dir.join(format!(".{stem}.{pid}.{seq}.tmp"));
        match std::fs::OpenOptions::new().write(true).create_new(true).open(&candidate) {
            Ok(f) => break (f, candidate),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(format!("{}: {e}", candidate.display())),
        }
    };
    let write_res = (|| -> Result<(), String> {
        let mut writer = std::io::BufWriter::with_capacity(64 * 1024, file);
        write(&mut writer)?;
        // on the disk before the rename, or a power cut could leave an empty file
        writer.flush().and_then(|()| writer.get_ref().sync_all()).map_err(|e| format!("{}: {e}", tmp.display()))
    })();
    if let Err(e) = write_res {
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    std::fs::rename(&tmp, path).map_err(|e| {
        let _ = std::fs::remove_file(&tmp);
        format!("{}: {e}", path.display())
    })
}

/// Write raw `bytes` to `path` atomically (direct write for devices/pipes).
pub fn atomic_write(path: &Path, bytes: &[u8]) -> Result<(), String> {
    use std::io::Write;
    if is_device_path(path) {
        return std::fs::write(path, bytes).map_err(|e| format!("{}: {e}", path.display()));
    }
    atomic_write_with(path, |w| w.write_all(bytes).map_err(|e| format!("{}: {e}", path.display())))
}

pub fn is_device_path(path: &Path) -> bool {
    let reserved = cfg!(windows)
        && path
            .file_name()
            .map(|n| n.to_string_lossy().trim_end_matches(':').to_ascii_uppercase())
            .is_some_and(|n| {
                matches!(n.as_str(), "NUL" | "CON" | "PRN" | "AUX")
                    || ((n.starts_with("COM") || n.starts_with("LPT")) && n.len() == 4 && n.as_bytes()[3].is_ascii_digit())
            });
    reserved || std::fs::metadata(path).is_ok_and(|m| !m.is_file() && !m.is_dir())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn save_load_roundtrip() {
        let p = Project::starter();
        let dir = std::env::temp_dir().join(format!("foiley_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = dir.join("p.foiley");
        p.save(&f).unwrap();
        let q = Project::load(&f).unwrap();
        assert_eq!(q.foils.len(), 2);
        assert_eq!(q.planes.len(), 1);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn save_does_not_clobber_sibling_tmp_or_leave_device_tmp() {
        let p = Project::starter();
        let dir = std::env::temp_dir().join(format!("foiley_save_safe_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let sibling_tmp = dir.join("study.foiley.tmp");
        std::fs::write(&sibling_tmp, "keep me intact").unwrap();
        let dest = dir.join("study.foiley");
        p.save(&dest).unwrap();
        assert_eq!(std::fs::read_to_string(&sibling_tmp).unwrap(), "keep me intact");
        assert!(Project::load(&dest).is_ok());
        #[cfg(windows)]
        {
            let err = p.save(Path::new("NUL")).unwrap_err();
            assert!(err.contains("device"), "{err}");
            assert!(!Path::new("NUL.foiley.tmp").exists());
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}
