//! Small UI helpers: labelled numeric fields with help text, colour maps,
//! plot-variable pickers.

use eframe::egui::{self, Color32, RichText, Ui};

use std::ops::RangeInclusive;

/// A labelled drag field in a two-column grid row: hover `help`, a `unit`
/// suffix, greyed out unless `on`; `keep` never changes a value it is shown
/// (a loaded recipe keeps values outside the drag range until edited).
#[allow(clippy::too_many_arguments)]
pub fn grid_drag<T: egui::emath::Numeric>(ui: &mut Ui, on: bool, label: &str, v: &mut T, speed: f64, range: RangeInclusive<T>, unit: &str, keep: bool, help: &str) -> bool {
    let l = ui.add_enabled(on, egui::Label::new(label));
    if !help.is_empty() {
        l.on_hover_text(help);
    }
    let mut d = egui::DragValue::new(v).speed(speed).range(range).suffix(unit).clamp_existing_to_range(!keep);
    if !T::INTEGRAL {
        d = d.max_decimals(6);
    }
    let r = ui.add_enabled(on, d).on_disabled_hover_text("not supported by this method / polar type");
    let r = if help.is_empty() { r } else { r.on_hover_text(help) };
    ui.end_row();
    r.changed()
}

/// A labelled numeric field in a two-column grid, with hover help.
pub fn num(ui: &mut Ui, label: &str, v: &mut f64, speed: f64, range: RangeInclusive<f64>, help: &str) -> bool {
    grid_drag(ui, true, label, v, speed, range, "", false, help)
}

/// Same with a unit suffix.
pub fn num_u(ui: &mut Ui, label: &str, v: &mut f64, speed: f64, range: RangeInclusive<f64>, unit: &str, help: &str) -> bool {
    grid_drag(ui, true, label, v, speed, range, unit, false, help)
}

/// `num` that never changes a value it is shown.
pub fn num_keep(ui: &mut Ui, label: &str, v: &mut f64, speed: f64, range: RangeInclusive<f64>, help: &str) -> bool {
    grid_drag(ui, true, label, v, speed, range, "", true, help)
}

/// `int` that never changes a value it is shown.
pub fn int_keep(ui: &mut Ui, label: &str, v: &mut usize, range: RangeInclusive<usize>, help: &str) -> bool {
    grid_drag(ui, true, label, v, 1.0, range, "", true, help)
}

pub fn int(ui: &mut Ui, label: &str, v: &mut usize, range: RangeInclusive<usize>, help: &str) -> bool {
    grid_drag(ui, true, label, v, 1.0, range, "", false, help)
}

/// A one-line box for the name of something: the typed text is kept while the
/// box has the focus, and the new name is returned once, when the edit ends
/// (Enter, Tab or a click elsewhere; Escape drops it).  Half-typed names
/// never take effect.  `salt` must tell the named things apart.
pub fn name_edit(ui: &mut Ui, salt: impl std::hash::Hash, name: &str, width: Option<f32>) -> (egui::Response, Option<String>) {
    let id = ui.make_persistent_id(salt);
    let buffer = id.with("typed");
    let frame = ui.ctx().cumulative_pass_nr();
    // text left by a box that was not drawn in the last frame is an edit given up
    let typed = ui.data_mut(|d| d.remove_temp::<(String, u64)>(buffer)).filter(|(_, last)| last + 1 >= frame).map(|(text, _)| text);
    let editing = typed.is_some();
    let mut text = typed.unwrap_or_else(|| name.to_owned());
    let mut field = egui::TextEdit::singleline(&mut text).id(id);
    if let Some(width) = width {
        field = field.desired_width(width);
    }
    let response = ui.add(field);
    if response.has_focus() {
        ui.data_mut(|d| d.insert_temp(buffer, (text, frame)));
        return (response, None);
    }
    let dropped = !editing || ui.input(|i| i.key_pressed(egui::Key::Escape));
    let new = text.trim();
    let renamed = (!dropped && !new.is_empty() && new != name).then(|| new.to_owned());
    (response, renamed)
}

/// Three drag fields for x, y, z on one line.
pub fn vec3_drag(ui: &mut Ui, v: &mut foiley_core::Vec3, speed: f64) -> bool {
    ui.horizontal(|ui| [&mut v.x, &mut v.y, &mut v.z].into_iter().fold(false, |c, x| ui.add(egui::DragValue::new(x).speed(speed)).changed() | c)).inner
}

/// `check`, greyed out when `on` is false.
pub fn check_on(ui: &mut Ui, on: bool, label: &str, v: &mut bool, help: &str) -> bool {
    ui.label("");
    let r = ui.add_enabled(on, egui::Checkbox::new(v, label)).on_hover_text(help).on_disabled_hover_text("not supported by this method / polar type");
    ui.end_row();
    r.changed()
}

/// `num_u`, greyed out when `on` is false.
#[allow(clippy::too_many_arguments)]
pub fn num_u_on(ui: &mut Ui, on: bool, label: &str, v: &mut f64, speed: f64, range: RangeInclusive<f64>, unit: &str, help: &str) -> bool {
    grid_drag(ui, on, label, v, speed, range, unit, false, help)
}

/// `pick` with some entries greyed out (`enabled[i] == false`).
pub fn pick_enabled(ui: &mut Ui, id: &str, current: &mut usize, labels: &[&str], enabled: &[bool]) -> bool {
    let mut changed = false;
    egui::ComboBox::from_id_salt(id).selected_text(labels.get(*current).copied().unwrap_or("?")).show_ui(ui, |ui| {
        for (i, l) in labels.iter().enumerate() {
            let on = enabled.get(i).copied().unwrap_or(true);
            if ui.add_enabled(on, egui::Button::selectable(*current == i, *l)).clicked() && *current != i {
                *current = i;
                changed = true;
            }
        }
    });
    changed
}

pub fn check(ui: &mut Ui, label: &str, v: &mut bool, help: &str) -> bool {
    ui.label("");
    let r = ui.checkbox(v, label).on_hover_text(help);
    ui.end_row();
    r.changed()
}

/// A short explanation in a muted colour.
pub fn hint(ui: &mut Ui, text: &str) {
    ui.label(RichText::new(text).small().color(ui.visuals().weak_text_color()));
}

pub fn heading(ui: &mut Ui, text: &str) {
    ui.add_space(4.0);
    ui.label(RichText::new(text).strong().size(15.0));
}

/// Collapsible section with a title.
pub fn section(ui: &mut Ui, title: &str, open: bool, add: impl FnOnce(&mut Ui)) {
    egui::CollapsingHeader::new(RichText::new(title).strong()).default_open(open).show(ui, add);
}

/// Perceptually ordered colour map (blue - cyan - green - yellow - red), t in 0..1.
pub fn colormap(t: f32) -> Color32 {
    let t = t.clamp(0.0, 1.0);
    const STOPS: [(f32, [f32; 3]); 5] = [
        (0.0, [0.10, 0.20, 0.80]),
        (0.25, [0.10, 0.70, 0.90]),
        (0.5, [0.20, 0.80, 0.30]),
        (0.75, [0.95, 0.85, 0.15]),
        (1.0, [0.90, 0.15, 0.10]),
    ];
    for w in STOPS.windows(2) {
        let (a, ca) = w[0];
        let (b, cb) = w[1];
        if t <= b {
            let u = (t - a) / (b - a);
            let r = ca[0] + u * (cb[0] - ca[0]);
            let g = ca[1] + u * (cb[1] - ca[1]);
            let bl = ca[2] + u * (cb[2] - ca[2]);
            return Color32::from_rgb((r * 255.0) as u8, (g * 255.0) as u8, (bl * 255.0) as u8);
        }
    }
    Color32::RED
}

/// Distinct colours for overlaid curves.
pub fn series_color(i: usize) -> Color32 {
    const C: [Color32; 10] = [
        Color32::from_rgb(31, 119, 180),
        Color32::from_rgb(255, 127, 14),
        Color32::from_rgb(44, 160, 44),
        Color32::from_rgb(214, 39, 40),
        Color32::from_rgb(148, 103, 189),
        Color32::from_rgb(140, 86, 75),
        Color32::from_rgb(227, 119, 194),
        Color32::from_rgb(127, 127, 127),
        Color32::from_rgb(188, 189, 34),
        Color32::from_rgb(23, 190, 207),
    ];
    C[i % C.len()]
}

/// Combo box over a list of labels; returns true when changed.
pub fn pick(ui: &mut Ui, id: &str, current: &mut usize, labels: &[&str]) -> bool {
    let mut changed = false;
    egui::ComboBox::from_id_salt(id).selected_text(labels.get(*current).copied().unwrap_or("?")).show_ui(ui, |ui| {
        for (i, l) in labels.iter().enumerate() {
            if ui.selectable_value(current, i, *l).changed() {
                changed = true;
            }
        }
    });
    changed
}

pub fn fmt_secs(d: std::time::Duration) -> String {
    let s = d.as_secs_f64();
    if s < 60.0 {
        format!("{s:.1} s")
    } else {
        format!("{}:{:02} min", (s / 60.0) as u64, s as u64 % 60)
    }
}
