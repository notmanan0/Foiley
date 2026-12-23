//! Stability module: modes, derivatives and time responses.

use super::*;

impl App {
    pub fn stability(&mut self, ui: &mut egui::Ui) {
        self.refresh_outdated();
        let stab_polars: Vec<_> = self.project.plane_polars.iter().filter(|p| p.points.iter().any(|o| o.stability.is_some() || o.stability_error.is_some())).collect();
        if stab_polars.is_empty() {
            ui.vertical_centered(|ui| {
                ui.add_space(40.0);
                ui.label(RichText::new("No stability results yet").size(18.0));
                hint(ui, "Run a 'T7 - stability' polar in 3D analysis (or enable 'stability derivatives at every point'). The plane needs a mass: set wing/fuselage masses or point masses in Plane design > Masses.");
                if ui.button("Set up a T7 stability analysis").clicked() {
                    self.pui.def.kind = PolarKind::Stability;
                    self.pui.def.range = foiley_aero3d::analysis::Range { from: 0.0, to: 0.0, step: 1.0 };
                    self.module = crate::Module::PlaneAnalysis;
                }
            });
            return;
        }
        let key = self.pui.sel_polar.clone().filter(|k| stab_polars.iter().any(|p| (p.plane.clone(), p.name.clone()) == *k)).unwrap_or_else(|| (stab_polars[0].plane.clone(), stab_polars[0].name.clone()));
        let pol = stab_polars.iter().find(|p| p.plane == key.0 && p.name == key.1).unwrap();
        if self.pui.is_outdated(&key.0, &key.1) {
            ui.label(RichText::new(super::analysis::EDITED_SINCE).color(Color32::from_rgb(230, 160, 60)));
        }
        let pts: Vec<&PlaneOpp> = pol.points.iter().filter(|o| o.stability.is_some()).collect();
        let missing: Vec<&PlaneOpp> = pol.points.iter().filter(|o| o.stability.is_none() && o.stability_error.is_some()).collect();
        let missing_text = missing.iter().map(|o| format!("alpha {:.2}  V {:.2}  ctrl {:.3}: {}", o.alpha, o.velocity, o.ctrl, o.stability_error.as_deref().unwrap_or(""))).collect::<Vec<_>>().join("\n");
        if pts.is_empty() {
            ui.vertical_centered(|ui| {
                ui.add_space(40.0);
                ui.label(RichText::new(format!("Stability failed at every point of {} / {}", key.0, key.1)).size(18.0).color(Color32::from_rgb(230, 160, 60)));
                ui.label(missing_text);
            });
            return;
        }
        self.pui.sel_point = self.pui.sel_point.min(pts.len() - 1);
        egui::SidePanel::left("stab_left").resizable(true).default_width(430.0).show_inside(ui, |ui| {
            egui::ScrollArea::vertical().show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.label("polar");
                    egui::ComboBox::from_id_salt("stabpol").selected_text(format!("{} / {}", key.0, key.1)).show_ui(ui, |ui| {
                        for p in &stab_polars {
                            let k = (p.plane.clone(), p.name.clone());
                            if ui.selectable_label(k == key, format!("{} / {}", p.plane, p.name)).clicked() {
                                self.pui.sel_polar = Some(k);
                                self.pui.sel_point = 0;
                            }
                        }
                    });
                });
                if pts.len() > 1 {
                    ui.add(egui::Slider::new(&mut self.pui.sel_point, 0..=pts.len() - 1).text("point"));
                }
                if !missing.is_empty() {
                    ui.label(RichText::new(format!("{} point(s) without stability", missing.len())).color(Color32::from_rgb(230, 160, 60))).on_hover_text(&missing_text);
                }
                let o = pts[self.pui.sel_point];
                let s = o.stability.as_ref().unwrap();
                heading(ui, "Trim");
                egui::Grid::new("trim").num_columns(2).striped(true).show(ui, |ui| {
                    let mut row = |a: &str, b: String, h: &str| {
                        ui.label(a).on_hover_text(h);
                        ui.label(b);
                        ui.end_row();
                    };
                    row("control", format!("{:.3}", o.ctrl), "");
                    row("trim alpha", format!("{:.3} deg", s.alpha), "angle of attack with zero pitching moment");
                    row("trim speed", format!("{:.3} m/s", s.u0), "speed where lift equals weight");
                    row("CL / CD", format!("{:.4} / {:.5}", o.cl, o.cd), "");
                    row("neutral point", format!("{:.4} m", s.x_np), "CoG position giving neutral static stability");
                    row("static margin", format!("{:.1} % MAC", s.static_margin * 100.0), "(x_NP - x_CoG) / MAC; positive is stable, 5-15% typical");
                    row("CoG", format!("({:.4}, {:.4}, {:.4}) m", o.cog.x, o.cog.y, o.cog.z), "");
                    row("mass", format!("{:.3} kg", o.mass), "");
                });
                heading(ui, "Modes");
                egui::Grid::new("modes").num_columns(5).striped(true).show(ui, |ui| {
                    for h in ["mode", "eigenvalue", "freq (Hz)", "damping", "t1/2 / t2 (s)"] {
                        ui.label(RichText::new(h).strong());
                    }
                    ui.end_row();
                    for m in &s.modes {
                        ui.label(&m.name);
                        ui.label(format!("{:+.4} {:+.4}i", m.eigenvalue.re, m.eigenvalue.im));
                        ui.label(format!("{:.4}", m.freq_hz));
                        ui.label(RichText::new(format!("{:+.3}", m.damping)).color(if m.stable { Color32::from_rgb(80, 190, 90) } else { Color32::from_rgb(230, 80, 70) }));
                        ui.label(format!("{} {:.2}", if m.stable { "half" } else { "double" }, m.t_half_or_double));
                        ui.end_row();
                    }
                });
                heading(ui, "Non-dimensional derivatives (per rad)");
                let n = &s.nondim;
                egui::Grid::new("nd").num_columns(6).striped(true).show(ui, |ui| {
                    let items = [("CXu", n.cxu), ("CZu", n.czu), ("Cmu", n.cmu), ("CXa", n.cxa), ("CZa", n.cza), ("Cma", n.cma), ("CXq", n.cxq), ("CZq", n.czq), ("Cmq", n.cmq), ("CYb", n.cyb), ("CYp", n.cyp), ("CYr", n.cyr), ("Clb", n.clb), ("Clp", n.clp), ("Clr", n.clr), ("Cnb", n.cnb), ("Cnp", n.cnp), ("Cnr", n.cnr)];
                    for (i, (k, v)) in items.iter().enumerate() {
                        ui.label(RichText::new(*k).strong());
                        ui.label(format!("{v:+.4}"));
                        if i % 3 == 2 {
                            ui.end_row();
                        }
                    }
                });
                section(ui, "State matrices", false, |ui| {
                    for (name, a, vars) in [("longitudinal  [u, w, q, theta]", &s.a_long, ["u", "w", "q", "th"]), ("lateral  [v, p, r, phi]", &s.a_lat, ["v", "p", "r", "ph"])] {
                        ui.label(name);
                        egui::Grid::new(name).num_columns(5).show(ui, |ui| {
                            for (r, row) in a.iter().enumerate() {
                                ui.label(vars[r]);
                                for v in row {
                                    ui.monospace(format!("{v:+10.4}"));
                                }
                                ui.end_row();
                            }
                        });
                    }
                });
            });
        });
        egui::CentralPanel::default().show_inside(ui, |ui| {
            let h = ui.available_height();
            let o = pts[self.pui.sel_point];
            let s = o.stability.as_ref().unwrap();
            ui.label(RichText::new("Root locus (all points of the polar)").strong());
            Plot::new("rootlocus").height(h * 0.45).legend(Legend::default()).x_axis_label("real (1/s)").y_axis_label("imaginary (rad/s)").show(ui, |pu| {
                let mut by_mode: std::collections::BTreeMap<String, Vec<[f64; 2]>> = Default::default();
                for p in &pts {
                    for m in &p.stability.as_ref().unwrap().modes {
                        let e = by_mode.entry(m.name.clone()).or_default();
                        e.push([m.eigenvalue.re, m.eigenvalue.im]);
                        e.push([m.eigenvalue.re, -m.eigenvalue.im]);
                    }
                }
                for (i, (name, v)) in by_mode.into_iter().enumerate() {
                    pu.points(Points::new(name, PlotPoints::from(v)).radius(4.0_f32).shape(MarkerShape::Cross).color(series_color(i)));
                }
                let cur: Vec<[f64; 2]> = s.modes.iter().flat_map(|m| [[m.eigenvalue.re, m.eigenvalue.im], [m.eigenvalue.re, -m.eigenvalue.im]]).collect();
                pu.points(Points::new("selected point", PlotPoints::from(cur)).radius(7.0_f32).filled(false).color(Color32::YELLOW));
                pu.vline(egui_plot::VLine::new("stability limit", 0.0).color(Color32::GRAY));
            });
            ui.horizontal(|ui| {
                ui.label(RichText::new("Time response").strong());
                ui.selectable_value(&mut self.pui.stab_long, true, "longitudinal");
                ui.selectable_value(&mut self.pui.stab_long, false, "lateral");
                let modes: Vec<&str> = s.modes.iter().filter(|m| m.longitudinal == self.pui.stab_long).map(|m| m.name.as_str()).collect();
                ui.label("excite mode:");
                let mut idx = self.pui.stab_mode.min(modes.len().saturating_sub(1));
                widgets::pick(ui, "stabmode", &mut idx, &modes);
                self.pui.stab_mode = idx;
                ui.add(egui::DragValue::new(&mut self.pui.resp_time).range(0.5..=300.0).suffix(" s").prefix("duration "));
            });
            if s.control.is_some() {
                ui.horizontal(|ui| {
                    ui.label("control input:");
                    widgets::pick(ui, "respkind", &mut self.pui.resp_kind, &["none (free modal response)", "step", "pulse", "doublet", "sine"]);
                    if self.pui.resp_kind > 0 {
                        ui.add(egui::DragValue::new(&mut self.pui.resp_amp).speed(0.01).prefix("amplitude "));
                        if self.pui.resp_kind > 1 {
                            let lbl = if self.pui.resp_kind == 4 { "frequency (Hz) " } else { "duration (s) " };
                            ui.add(egui::DragValue::new(&mut self.pui.resp_arg).speed(0.01).range(0.01..=50.0).prefix(lbl));
                        }
                        hint(ui, "amplitude in units of the T7 control parameter (deflection = gain x amplitude)");
                    }
                });
            } else {
                hint(ui, "Forced responses need control gains in the T7 analysis (control derivatives).");
            }
            let names = if self.pui.stab_long { ["u (m/s)", "w (m/s)", "q (deg/s)", "theta (deg)"] } else { ["v (m/s)", "p (deg/s)", "r (deg/s)", "phi (deg)"] };
            let (a, b) = if self.pui.stab_long { (&s.a_long, &s.b_long) } else { (&s.a_lat, &s.b_lat) };
            let forced = self.pui.resp_kind > 0 && s.control.is_some();
            let key = RespCacheKey {
                polar_key: self.pui.sel_polar.clone(),
                point: self.pui.sel_point,
                stab_long: self.pui.stab_long,
                stab_mode: self.pui.stab_mode,
                resp_kind: self.pui.resp_kind,
                resp_time_bits: self.pui.resp_time.to_bits(),
                resp_amp_bits: self.pui.resp_amp.to_bits(),
                resp_arg_bits: self.pui.resp_arg.to_bits(),
                forced,
                a_bits: a.map(|row| row.map(f64::to_bits)),
                b_bits: b.map(f64::to_bits),
            };
            if forced {
                if self.pui.resp_cache.as_ref().is_none_or(|c| c.key != key) {
                    use foiley_aero3d::stability::{forced_response, ControlInput};
                    let input = match self.pui.resp_kind {
                        1 => ControlInput::Step,
                        2 => ControlInput::Pulse { duration: self.pui.resp_arg },
                        3 => ControlInput::Doublet { duration: self.pui.resp_arg },
                        _ => ControlInput::Sine { hz: self.pui.resp_arg },
                    };
                    let dt = (self.pui.resp_time / 2000.0).max(1e-4);
                    let r = forced_response(a, b, input, self.pui.resp_amp, self.pui.resp_time, dt);
                    let series = std::array::from_fn(|k| {
                        let sc = if k >= 2 || (!self.pui.stab_long && k == 1) { 180.0 / std::f64::consts::PI } else { 1.0 };
                        r.iter().map(|(t, x)| PlotPoint::new(*t, x[k] * sc)).collect()
                    });
                    let inp: Vec<PlotPoint> = r.iter().map(|(t, _)| PlotPoint::new(*t, self.pui.resp_amp * input.value(*t))).collect();
                    self.pui.resp_cache = Some(CachedResponse { key, series, input: Some(inp) });
                }
                let cached = self.pui.resp_cache.as_ref().unwrap();
                Plot::new("resp_forced").height(ui.available_height() - 4.0).legend(Legend::default()).x_axis_label("time (s)").show(ui, |pu| {
                    for (k, &name) in names.iter().enumerate() {
                        pu.line(Line::new(name, PlotPoints::Borrowed(&cached.series[k])).color(series_color(k)));
                    }
                    if let Some(ref inp) = cached.input {
                        pu.line(Line::new("control input", PlotPoints::Borrowed(inp)).color(Color32::GRAY).style(egui_plot::LineStyle::dashed_dense()));
                    }
                });
                return;
            }
            let modes: Vec<_> = s.modes.iter().filter(|m| m.longitudinal == self.pui.stab_long).collect();
            if let Some(m) = modes.get(self.pui.stab_mode) {
                if self.pui.resp_cache.as_ref().is_none_or(|c| c.key != key) {
                    let x0 = modal_initial_state(m, 1.0);
                    let dt = (self.pui.resp_time / 2000.0).max(1e-4);
                    let r = time_response(a, x0, self.pui.resp_time, dt);
                    let series = std::array::from_fn(|k| {
                        let sc = if k >= 2 || (!self.pui.stab_long && k == 1) { 180.0 / std::f64::consts::PI } else { 1.0 };
                        r.iter().map(|(t, x)| PlotPoint::new(*t, x[k] * sc)).collect()
                    });
                    self.pui.resp_cache = Some(CachedResponse { key, series, input: None });
                }
                let cached = self.pui.resp_cache.as_ref().unwrap();
                Plot::new("resp").height(ui.available_height() - 4.0).legend(Legend::default()).x_axis_label("time (s)").show(ui, |pu| {
                    for (k, &name) in names.iter().enumerate() {
                        pu.line(Line::new(name, PlotPoints::Borrowed(&cached.series[k])).color(series_color(k)));
                    }
                });
            }
        });
    }
}

pub(crate) fn gains_editor(ui: &mut egui::Ui, gains: &mut Vec<(ControlTarget, f64)>, plane: &Plane) {
    let mut del = None;
    for (i, (t, g)) in gains.iter_mut().enumerate() {
        ui.horizontal(|ui| {
            ui.label(t.label(plane));
            ui.add(egui::DragValue::new(g).speed(0.1).suffix(" deg/unit"));
            if ui.small_button("x").clicked() {
                del = Some(i);
            }
        });
    }
    if let Some(i) = del {
        gains.remove(i);
    }
    ui.menu_button("+ gain", |ui| {
        for (w, f, name) in flap_targets(plane) {
            if ui.button(name).clicked() {
                gains.push((ControlTarget::Flap { wing: w, index: f }, 5.0));
                ui.close();
            }
        }
        for (wi, w) in plane.wings.iter().enumerate() {
            if ui.button(format!("{} tilt", w.name)).clicked() {
                gains.push((ControlTarget::Tilt { wing: wi }, 2.0));
                ui.close();
            }
        }
    });
}
