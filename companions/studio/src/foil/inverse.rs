//! Inverse design (QDES / MDES) of the foil design module.

use super::*;

impl App {
    /// Inverse design (QDES / MDES) section of the foil design panel.
    pub(crate) fn inverse_section(&mut self, ui: &mut egui::Ui, foil: &Foil) {
        section(ui, "Inverse design (QDES / MDES)", false, |ui| {
            hint(ui, "Change the target surface speed and solve for the foil that produces it (XFoil's mixed and full inverse methods).");
            ui.horizontal(|ui| {
                ui.selectable_value(&mut self.fui.inv_mode, InverseMode::Mixed, "mixed (one segment)");
                ui.selectable_value(&mut self.fui.inv_mode, InverseMode::Full, "full (whole surface)");
            });
            egui::Grid::new("inv").num_columns(2).show(ui, |ui| {
                num(ui, "alpha (deg)", &mut self.fui.inv_alpha, 0.1, -20.0..=20.0, "design angle of attack (inviscid speed distribution)");
            });
            let key = InvKey { foil: foil.name.clone(), hash: node_hash(&foil.x, &foil.y), mode: self.fui.inv_mode, alpha: self.fui.inv_alpha, paneling: self.fui.repanel };
            if ui.button("Get speed distribution").clicked() {
                self.fui.inv_target = None;
                let k = JobKind::Inverse { foil: foil.clone(), alpha: self.fui.inv_alpha, mode: self.fui.inv_mode, paneling: self.fui.repanel, target: None, iterations: 0 };
                self.submit(format!("{} speed distribution", foil.name), k, Pending::Inverse(key.clone()));
            }
            if let Some(d) = self.fui.qdist.clone() {
                ui.horizontal(|ui| {
                    ui.selectable_value(&mut self.fui.inv_upper, true, "upper surface");
                    ui.selectable_value(&mut self.fui.inv_upper, false, "lower surface");
                });
                egui::Grid::new("invmod").num_columns(2).show(ui, |ui| {
                    num(ui, "segment from x/c", &mut self.fui.inv_x[0], 0.01, 0.0..=1.0, "start of the modified segment");
                    num(ui, "segment to x/c", &mut self.fui.inv_x[1], 0.01, 0.0..=1.0, "end of the modified segment");
                    ui.label("change");
                    widgets::pick(ui, "invkind", &mut self.fui.inv_kind, &["scale speed", "add bump", "smooth"]);
                    ui.end_row();
                    if self.fui.inv_kind < 2 {
                        let (lbl, sp) = if self.fui.inv_kind == 0 { ("factor", 0.002) } else { ("bump (Q/Vinf)", 0.002) };
                        num(ui, lbl, &mut self.fui.inv_val[self.fui.inv_kind], sp, -2.0..=3.0, "scale: 0.97 slows the flow by 3%; bump: adds a smooth speed bump");
                    }
                    int(ui, "iterations", &mut self.fui.inv_iter, 1..=100, "mixed-inverse Newton iterations");
                });
                let kind = match self.fui.inv_kind {
                    0 => ModKind::Scale(self.fui.inv_val[0]),
                    1 => ModKind::Bump(self.fui.inv_val[1]),
                    _ => ModKind::Smooth,
                };
                let m = Modification { x_from: self.fui.inv_x[0], x_to: self.fui.inv_x[1], upper: self.fui.inv_upper, kind };
                let (t, seg) = modify(&d, &m);
                self.fui.inv_target = Some((t.clone(), seg));
                if seg.is_none() {
                    ui.label(RichText::new("the segment contains fewer than 2 points").color(Color32::from_rgb(230, 80, 70)));
                } else if ui.button("Solve for this target").clicked() {
                    let k = JobKind::Inverse { foil: foil.clone(), alpha: self.fui.inv_alpha, mode: self.fui.inv_mode, paneling: self.fui.repanel, target: Some((t, seg)), iterations: self.fui.inv_iter };
                    self.submit(format!("{} inverse design", foil.name), k, Pending::Inverse(key.clone()));
                }
            }
        });
    }
}
