//! Per-frame viewport snapshots recorded for `foiley snap` captures and checks.

use super::*;

#[cfg(feature = "snap")]
#[derive(Clone, serde::Serialize)]
pub(crate) struct ViewportSnapshot {
    pub rect: [f32; 4],
    pub target: [f64; 3],
    pub distance: f64,
    pub yaw: f64,
    pub pitch: f64,
    pub orbit_mode: &'static str,
    pub perspective: bool,
    pub grid: bool,
    pub animating: bool,
    pub hovered_panel: Option<usize>,
    pub clicked_panel: Option<usize>,
    pub renderer: &'static str,
    pub mesh_key: Option<u64>,
    pub field: Option<String>,
    pub notice: Option<String>,
    pub overlay_labels: Vec<String>,
}

#[cfg(feature = "snap")]
pub(crate) fn snapshot_id(salt: &str) -> Id {
    Id::new(("foiley_viewport_snapshot", salt))
}

#[cfg(feature = "snap")]
#[allow(clippy::too_many_arguments)]
pub(crate) fn record_snapshot(
    ui: &Ui,
    salt: &str,
    rect: Rect,
    cam: &Camera,
    prefs: &ViewPrefs,
    input: &ViewportInput<'_>,
    event: ViewportEvent,
    renderer: &'static str,
) {
    ui.ctx().data_mut(|data| {
        if data.get_temp::<bool>(Id::new("foiley_snap")) == Some(true) {
            data.insert_temp(
                snapshot_id(salt),
                ViewportSnapshot {
                    rect: [rect.min.x, rect.min.y, rect.max.x, rect.max.y],
                    target: [cam.target.x, cam.target.y, cam.target.z],
                    distance: cam.distance,
                    yaw: cam.yaw,
                    pitch: cam.pitch,
                    orbit_mode: prefs.orbit_mode.as_str(),
                    perspective: prefs.perspective,
                    grid: prefs.show_grid,
                    animating: cam.is_animating(),
                    hovered_panel: event.hovered_panel,
                    clicked_panel: event.clicked_panel,
                    renderer,
                    mesh_key: input.mesh.map(|(key, _)| key),
                    field: input.field.map(|field| field.label.clone()),
                    notice: input.notice.map(str::to_owned),
                    overlay_labels: input
                        .overlay
                        .points
                        .iter()
                        .map(|(_, _, label)| label.clone())
                        .collect(),
                },
            );
        }
    });
}
