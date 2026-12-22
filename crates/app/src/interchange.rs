//! Interchange files: AVL geometry (read here) and the xflr5 / flow5
//! `.xfl`, `.fl5`, `.plr` archives, which the `foiley-import` companion
//! converts to a Foiley project.  [`import_into`] merges any of them into a
//! project and returns the conversion report.

use foiley_foil2d::{Foil, FoilPolar};
use foiley_aero3d::analysis::PlanePolar;
pub use foiley_aero3d::export::{ConversionReport, ReportEntry};
use foiley_aero3d::Plane;
use std::path::Path;

/// The objects read from a legacy file (also the wire format between
/// `foiley-import --wire` and [`import_into`]).
#[derive(Clone, Debug, Default, serde::Serialize, serde::Deserialize)]
pub struct LegacyImport {
    pub foils: Vec<Foil>,
    pub polars: Vec<FoilPolar>,
    pub planes: Vec<Plane>,
    /// plane polar definitions (no results), attached to `planes` by name
    pub plane_polars: Vec<PlanePolar>,
    /// Non-fatal remarks: skipped objects, approximations, ignored settings.
    pub warnings: Vec<String>,
    /// what was mapped, approximated and skipped, with reasons
    pub report: ConversionReport,
}

/// Read an AVL geometry file.  Foil files named by `AFILE` are loaded from
/// `dir` when they exist.
pub fn read_avl(text: &str, dir: Option<&Path>) -> Result<LegacyImport, String> {
    let mut known = Vec::new();
    if let Some(dir) = dir {
        let lines: Vec<&str> = text.lines().map(|l| l.trim()).filter(|l| !l.is_empty() && !l.starts_with(['#', '!'])).collect();
        for k in 0..lines.len().saturating_sub(1) {
            if lines[k].to_uppercase().starts_with("AFIL") {
                let file = lines[k + 1].trim_matches('"');
                let stem = Path::new(file).file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
                if let Ok(mut f) = Foil::load(&dir.join(file)) {
                    f.name = stem;
                    if !known.iter().any(|g: &Foil| g.name == f.name) {
                        known.push(f);
                    }
                }
            }
        }
    }
    let a = foiley_aero3d::export::import_avl(text, &known)?;
    let mut imp = LegacyImport { foils: known, planes: vec![a.plane], report: a.report, ..Default::default() };
    // hinged copies replace the loaded files' foils
    for f in a.foils {
        imp.foils.retain(|g| g.name != f.name);
        imp.foils.push(f);
    }
    let mapped = std::mem::take(&mut imp.report.mapped);
    imp.report.mapped = imp.foils.iter().map(|f| format!("foil '{}'", f.name)).collect();
    imp.report.mapped.extend(mapped);
    imp.report.source = "AVL geometry".into();
    Ok(imp)
}

/// Files [`import_into`] handles: xflr5 / flow5 projects and polars, AVL geometry.
pub fn is_interchange(path: &Path) -> bool {
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    matches!(ext.as_str(), "xfl" | "fl5" | "plr" | "avl")
}

/// Files only the `foiley-import` companion reads.
pub fn is_legacy_archive(path: &Path) -> bool {
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    matches!(ext.as_str(), "xfl" | "fl5" | "plr" | "wpa")
}

/// Read an interchange file: AVL here, legacy archives through `foiley-import`.
pub fn read_interchange(path: &Path) -> Result<LegacyImport, String> {
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    if ext == "avl" {
        let text = std::fs::read(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
        return read_avl(&String::from_utf8_lossy(&text), path.parent());
    }
    crate::companion::import_legacy(path)
}

/// Import an `.xfl`, `.fl5`, `.plr` or `.avl` file into a project: foils (an
/// existing foil of the same name is kept), 2D polars, planes (renamed on a
/// name clash, their polars follow) and plane polar definitions.  Returns the
/// conversion report.
pub fn import_into(proj: &mut crate::Project, path: &Path) -> Result<ConversionReport, String> {
    let imp = read_interchange(path)?;
    Ok(merge_into(proj, imp, path))
}

/// Merge what was read from `path` into a project (see [`import_into`]).
pub fn merge_into(proj: &mut crate::Project, imp: LegacyImport, path: &Path) -> ConversionReport {
    let mut rep = imp.report;
    rep.source = path.file_name().map(|f| f.to_string_lossy().to_string()).unwrap_or_default();
    // a polar describes the foil it came with, not a project foil that
    // happens to have the same name
    let mut polars = imp.polars;
    for q in polars.iter_mut().filter(|q| q.foil_hash.is_none()) {
        q.foil_hash = imp.foils.iter().find(|f| f.name == q.foil).map(|f| f.geom_hash());
    }
    for f in imp.foils {
        if proj.foil(&f.name).is_none() {
            proj.foils.push(f);
        } else {
            rep.approx(format!("foil '{}'", f.name), "the project already has a foil of that name; the project's one is kept");
        }
    }
    for q in polars {
        proj.add_foil_polar(q);
    }
    let mut renamed: Vec<(String, String)> = Vec::new();
    for mut pl in imp.planes {
        if proj.planes.iter().any(|p| p.name == pl.name) {
            let new = proj.unique_plane_name(&format!("{} (imported)", pl.name));
            rep.approx(format!("plane '{}'", pl.name), format!("the project already has a plane of that name; imported as '{new}'"));
            renamed.push((pl.name.clone(), new.clone()));
            pl.name = new;
        }
        proj.planes.push(pl);
    }
    for mut q in imp.plane_polars {
        if let Some((_, new)) = renamed.iter().find(|(old, _)| *old == q.plane) {
            q.plane = new.clone();
        }
        proj.add_plane_polar(q);
    }
    rep
}
