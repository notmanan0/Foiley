//! 2D analysis module: polars, operating-point details and 3D station pickers.

use super::*;

/// The numbers of a batch list, separated by `;`, `,` or spaces; an entry
/// that is not a number in `range` is reported, never dropped.
fn parse_list(what: &str, text: &str, range: std::ops::RangeInclusive<f64>) -> Result<Vec<f64>, String> {
    text.split([',', ';', ' '])
        .map(str::trim)
        .filter(|entry| !entry.is_empty())
        .map(|entry| entry.parse().ok().filter(|v| range.contains(v)).ok_or_else(|| format!("{what} list: '{entry}' is not a number from {} to {}", range.start(), range.end())))
        .collect()
}

#[test]
fn batch_lists_take_semicolons_and_report_bad_entries() {
    assert_eq!(parse_list("Ncrit", "9; 11,7", 0.1..=20.0), Ok(vec![9.0, 11.0, 7.0]));
    assert_eq!(parse_list("Ncrit", " ", 0.1..=20.0), Ok(vec![]));
    for bad in ["9; x", "nan", "9; 200"] {
        assert!(parse_list("Ncrit", bad, 0.1..=20.0).is_err(), "{bad}");
    }
}

impl App {
    pub fn foil_analysis(&mut self, ui: &mut egui::Ui) {
        let mut labels = polar_labels(&self.project.foil_polars);
        egui::SidePanel::left("foil_an_left").resizable(true).default_width(330.0).show_inside(ui, |ui| {
            egui::ScrollArea::vertical().show(ui, |ui| {
                heading(ui, "Foil");
                self.foil_picker(ui);
                ui.separator();
                heading(ui, "Analysis settings");
                let s = &mut self.fui.settings;
                let mut pt = PolarType::ALL.iter().position(|t| *t == s.polar_type).unwrap_or(0);
                let labels: Vec<&str> = PolarType::ALL.iter().map(|t| t.label()).collect();
                if widgets::pick(ui, "ptype", &mut pt, &labels) {
                    s.polar_type = PolarType::ALL[pt];
                    self.fui.sweep_mode = match s.polar_type {
                        PolarType::FixedAlpha => 2,
                        PolarType::FlapSweep => 3,
                        _ if self.fui.sweep_mode >= 2 => 0,
                        _ => self.fui.sweep_mode,
                    };
                }
                egui::Grid::new("xset").num_columns(2).show(ui, |ui| {
                    let re_label = match s.polar_type {
                        PolarType::FixedLift => "Re*sqrt(CL)",
                        PolarType::RubberChord => "Re*CL",
                        _ => "Reynolds",
                    };
                    if s.polar_type != PolarType::FixedAlpha {
                        let sp = s.re * 0.01;
                        num(ui, re_label, &mut s.re, sp, 1e3..=1e9, "chord Reynolds number V c / nu (for type 2/3 the product held constant)");
                    }
                    num(ui, "Mach", &mut s.mach, 0.01, 0.0..=0.9, "freestream Mach number (Karman-Tsien compressibility correction)");
                    num(ui, "Ncrit", &mut s.ncrit, 0.1, 0.1..=20.0, "e^N transition criterion: 9 = average wind tunnel, 11-12 = quiet free flight, gliders, 4-7 = turbulent or rough conditions");
                    let mut separate = s.ncrit_bot.is_some();
                    if ui.checkbox(&mut separate, "separate bottom Ncrit").changed() {
                        s.ncrit_bot = separate.then_some(s.ncrit);
                    }
                    if let Some(n) = &mut s.ncrit_bot {
                        num(ui, "Ncrit bottom", n, 0.1, 0.1..=20.0, "e^N transition criterion on the lower surface (XFoil 6.99 VPAR NB)");
                    }
                    num(ui, "trip top x/c", &mut s.xtr_top, 0.01, 0.0..=1.0, "forced transition on the upper surface (1 = free transition)");
                    num(ui, "trip bottom x/c", &mut s.xtr_bot, 0.01, 0.0..=1.0, "forced transition on the lower surface (1 = free transition)");
                    if matches!(s.polar_type, PolarType::FixedAlpha | PolarType::FlapSweep) {
                        num(ui, "alpha (deg)", &mut s.alpha_fixed, 0.1, -30.0..=30.0, "fixed angle of attack");
                    }
                    if s.polar_type == PolarType::FlapSweep {
                        num(ui, "hinge x/c", &mut s.flap_hinge.0, 0.01, 0.05..=0.98, "flap hinge position");
                        num(ui, "hinge y/t", &mut s.flap_hinge.1, 0.01, 0.0..=1.0, "flap hinge height (0 lower .. 1 upper surface)");
                    }
                    check(ui, "viscous (boundary layer)", &mut s.viscous, "unchecked = inviscid panel solution only");
                });
                ui.separator();
                heading(ui, "Sweep");
                let modes = ["alpha", "CL", "Re (type 4)", "flap (type 6)"];
                ui.horizontal(|ui| {
                    for (i, m) in modes.iter().enumerate() {
                        let allowed = match self.fui.settings.polar_type {
                            PolarType::FixedAlpha => i == 2,
                            PolarType::FlapSweep => i == 3,
                            _ => i < 2,
                        };
                        ui.add_enabled_ui(allowed, |ui| {
                            ui.selectable_value(&mut self.fui.sweep_mode, i, *m);
                        });
                    }
                });
                let m = self.fui.sweep_mode;
                egui::Grid::new("sweep").num_columns(2).show(ui, |ui| {
                    let r = &mut self.fui.range[m];
                    let sp = if m == 2 { 1e4 } else { 0.1 };
                    num(ui, "from", &mut r[0], sp, -1e9..=1e9, "first value");
                    num(ui, "to", &mut r[1], sp, -1e9..=1e9, "last value");
                    num(ui, "step", &mut r[2], sp * 0.1, 1e-6..=1e9, "increment");
                });
                let r = self.fui.range[m];
                let npts = ((r[1] - r[0]).abs() / r[2].max(1e-12)).floor() as usize + 1;
                hint(ui, &format!("{npts} operating points"));
                section(ui, "Solver options", false, |ui| {
                    let s = &mut self.fui.settings;
                    egui::Grid::new("solver").num_columns(2).show(ui, |ui| {
                        int(ui, "iterations", &mut s.max_iter, 10..=1000, "Newton iteration limit per point (XFoil ITER)");
                        let mut keep = s.paneling == NodeInput::Preserve;
                        if check(ui, "keep input nodes", &mut keep, "solve on the foil's own coordinates (XFoil LOAD + PCOP) instead of repaneling them (PANE)") {
                            s.paneling = if keep { NodeInput::Preserve } else { NodeInput::default() };
                        }
                        if let NodeInput::Pangen(p) = &mut s.paneling {
                            int(ui, "panel nodes", &mut p.panels, 40..=350, "airfoil panel nodes (XFoil PANE)");
                        }
                        num(ui, "wake length / chord", &mut s.wake_length, 0.1, 1.0..=20.0, "wake extent behind the trailing edge (XFoil 6.99 VPAR WAKE, default 1); beyond about 4 chords the wake array limit spreads the same number of points further apart");
                        num(ui, "wake dissipation", &mut s.wake_dissipation, 0.01, 0.01..=10.0, "wake inverse dissipation-length factor (XFoil 6.99 VPAR LAG, default 0.9)");
                        num(ui, "VACC", &mut s.vaccel, 0.001, 0.0..=0.1, "viscous acceleration parameter (XFoil VACC, default 0.01)");
                        check(ui, "recover unconverged points", &mut s.recover, "re-initialise the boundary layer and march in sub-steps from a converged neighbour when a point fails");
                        check(ui, "sweep outwards from zero lift", &mut s.from_zero, "every point warm-starts from an attached-flow neighbour (more robust near stall)");
                        check(ui, "parallel chunks", &mut s.parallel, "split long sweeps over several cores");
                        check(ui, "keep Cp / BL for every point", &mut s.keep_details, "store distributions so clicking a polar point shows them instantly");
                        num(ui, "discard CD below", &mut s.min_cd, 0.0001, 0.0..=0.01, "drop converged points with an implausibly low drag (0 = keep all)");
                    });
                });
                ui.separator();
                let foil = self.selected_foil();
                ui.add_enabled_ui(foil.is_some(), |ui| {
                    if ui.add(egui::Button::new(RichText::new("Run polar").strong()).min_size(egui::vec2(140.0, 28.0))).clicked() {
                        let f = foil.clone().unwrap();
                        let r = self.fui.range[m];
                        let sweep = match m {
                            0 => Sweep::Alpha { from: r[0], to: r[1], step: r[2] },
                            1 => Sweep::Cl { from: r[0], to: r[1], step: r[2] },
                            2 => Sweep::Re { from: r[0], to: r[1], step: r[2] },
                            _ => Sweep::Flap { from: r[0], to: r[1], step: r[2] },
                        };
                        let st = self.fui.settings.clone();
                        if let Err(e) = st.validate() {
                            self.notify(e, true);
                        } else {
                            let t = format!("{} {}", f.name, st.polar_name());
                            self.submit(t, JobKind::FoilPolar { foil: f, settings: st, sweep }, Pending::FoilPolar);
                        }
                    }
                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut self.fui.point_is_alpha, true, "alpha");
                        ui.selectable_value(&mut self.fui.point_is_alpha, false, "CL");
                        ui.add(egui::DragValue::new(&mut self.fui.point_value).speed(0.1));
                        if ui.button("Run point").on_hover_text("single operating point with Cp and boundary-layer plots").clicked() {
                            let f = foil.clone().unwrap();
                            let t = format!("{} {} = {}", f.name, if self.fui.point_is_alpha { "alpha" } else { "CL" }, self.fui.point_value);
                            self.submit(t, JobKind::FoilPoint { foil: f, settings: self.fui.settings.clone(), value: self.fui.point_value, is_alpha: self.fui.point_is_alpha }, Pending::FoilPoint);
                        }
                    });
                });
                ui.separator();
                section(ui, "Batch polar mesh", false, |ui| {
                    hint(ui, "Polars for several foils and Reynolds numbers at once (used by 3D viscous analyses). Uses the alpha sweep and solver options above.");
                    egui::Grid::new("batch").num_columns(2).show(ui, |ui| {
                        num(ui, "Re from", &mut self.fui.batch_re[0], 1e3, 1e3..=1e9, "lowest Reynolds number");
                        num(ui, "Re to", &mut self.fui.batch_re[1], 1e4, 1e3..=1e9, "highest Reynolds number");
                        int(ui, "count (geometric)", &mut self.fui.batch_count, 1..=usize::MAX, "number of Reynolds numbers, geometrically spaced (rounded to 1000; duplicates are dropped)");
                        ui.label("Mach list");
                        ui.text_edit_singleline(&mut self.fui.batch_mach).on_hover_text("one or more numbers, separated by ; or , (decimal point, not comma)");
                        ui.end_row();
                        ui.label("Ncrit list");
                        ui.text_edit_singleline(&mut self.fui.batch_ncrit).on_hover_text("one or more numbers, separated by ; or , (decimal point, not comma)");
                        ui.end_row();
                    });
                    ui.label("foils:");
                    let names: Vec<String> = self.project.foils.iter().map(|f| f.name.clone()).collect();
                    ui.horizontal_wrapped(|ui| {
                        for n in names {
                            let mut on = self.fui.batch_foils.contains(&n);
                            if ui.checkbox(&mut on, &n).changed() {
                                if on {
                                    self.fui.batch_foils.insert(n);
                                } else {
                                    self.fui.batch_foils.remove(&n);
                                }
                            }
                        }
                    });
                    let res = re_list_geometric(self.fui.batch_re[0], self.fui.batch_re[1], self.fui.batch_count);
                    let lists = parse_list("Mach", &self.fui.batch_mach, 0.0..=0.9).and_then(|m| Ok((m, parse_list("Ncrit", &self.fui.batch_ncrit, 0.1..=20.0)?)));
                    let (machs, ncs) = match lists {
                        Ok(lists) => lists,
                        Err(e) => {
                            ui.label(RichText::new(e).color(Color32::from_rgb(230, 80, 70)));
                            return;
                        }
                    };
                    let foils: Vec<Foil> = self.project.foils.iter().filter(|f| self.fui.batch_foils.contains(&f.name)).cloned().collect();
                    let n = foils.len() * res.len() * machs.len().max(1) * ncs.len().max(1);
                    if ui.add_enabled(n > 0, egui::Button::new(format!("Run batch ({n} polars)"))).clicked() {
                        let mut cases = vec![];
                        for &re in &res {
                            for &m in if machs.is_empty() { &[0.0][..] } else { &machs[..] } {
                                for &nc in if ncs.is_empty() { &[9.0][..] } else { &ncs[..] } {
                                    cases.push(BatchCase { re, mach: m, ncrit: nc });
                                }
                            }
                        }
                        let r = self.fui.range[0];
                        let st = AnalysisSettings { polar_type: PolarType::FixedSpeed, ..self.fui.settings.clone() };
                        self.submit(format!("batch: {n} polars"), JobKind::Batch { foils, cases, settings: st, sweep: Sweep::Alpha { from: r[0], to: r[1], step: r[2] } }, Pending::Batch);
                    }
                });
            });
        });
        // polar list
        egui::SidePanel::right("polar_list").resizable(true).default_width(250.0).show_inside(ui, |ui| {
            heading(ui, "Polars");
            ui.horizontal(|ui| {
                if ui.small_button("show all").clicked() {
                    for label in &labels {
                        self.fui.visible.insert(label.key.clone());
                    }
                }
                if ui.small_button("hide all").clicked() {
                    self.fui.visible.clear();
                }
                if ui.small_button("only this foil").clicked() {
                    self.fui.visible.clear();
                    for (p, label) in self.project.foil_polars.iter().zip(&labels) {
                        if Some(&p.foil) == self.sel_foil.as_ref() {
                            self.fui.visible.insert(label.key.clone());
                        }
                    }
                }
            });
            ui.checkbox(&mut self.fui.show_failed, "mark unconverged points");
            egui::ScrollArea::vertical().show(ui, |ui| {
                let mut del = None;
                let mut export = None;
                let mut vis_idx = 0;
                for (i, p) in self.project.foil_polars.iter().enumerate() {
                    let key = labels[i].key.clone();
                    let mut on = self.fui.visible.contains(&key);
                    let swatch = if on {
                        vis_idx += 1;
                        Some(series_color(vis_idx - 1))
                    } else {
                        None
                    };
                    ui.horizontal(|ui| {
                        let (r, painter) = ui.allocate_painter(egui::vec2(10.0, 10.0), egui::Sense::hover());
                        if let Some(c) = swatch {
                            painter.rect_filled(r.rect, 2.0, c);
                        }
                        if ui.checkbox(&mut on, "").changed() {
                            if on {
                                self.fui.visible.insert(key.clone());
                            } else {
                                self.fui.visible.remove(&key);
                            }
                        }
                        let r = ui.label(RichText::new(format!("{}\n{}", p.foil, labels[i].name)).small());
                        r.on_hover_text(format!("{} points, {} not converged\n{}", p.points.len(), p.failed.len(), if p.failed.is_empty() { String::new() } else { format!("not converged at {:?}", p.failed) }));
                        ui.menu_button("...", |ui| {
                            if ui.button("Export CSV").clicked() {
                                if let Some(path) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.set_file_name(format!("{}.csv", p.export_stem())).save_file()) {
                                    export = Some((path, p.to_csv()));
                                }
                                ui.close();
                            }
                            let text = p.to_xfoil_text();
                            let r = ui.add_enabled(text.is_ok(), egui::Button::new("Export XFoil text"));
                            let r = if let Err(e) = &text { r.on_disabled_hover_text(e.to_string()) } else { r };
                            if let (true, Ok(text)) = (r.clicked(), text) {
                                if let Some(path) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.set_file_name(format!("{}.txt", p.export_stem())).save_file()) {
                                    export = Some((path, text));
                                }
                                ui.close();
                            }
                            if ui.button("Delete").clicked() {
                                del = Some(i);
                                ui.close();
                            }
                        });
                    });
                }
                if let Some((path, text)) = export {
                    self.export(&path, text);
                }
                if let Some(i) = del {
                    self.snapshot_foil_polars();
                    self.project.foil_polars.remove(i);
                    labels.remove(i);
                }
            });
        });
        egui::CentralPanel::default().show_inside(ui, |ui| {
            let has_detail = self.point_detail.is_some();
            let h = ui.available_height();
            let ph = if has_detail { h * 0.58 } else { h };
            let w = ui.available_width();
            let polars: Vec<_> = self.project.foil_polars.iter().zip(&labels).filter(|(_, label)| self.fui.visible.contains(&label.key)).map(|(p, label)| (p.clone(), label)).collect();
            let mut clicked: Option<(String, String, FoilPoint)> = None;
            egui::Grid::new("polarplots").num_columns(2).spacing([6.0, 6.0]).show(ui, |ui| {
                for k in 0..4 {
                    ui.vertical(|ui| {
                        ui.set_width(w / 2.0 - 8.0);
                        ui.horizontal(|ui| {
                            let (mut x, mut y) = self.fui.plots[k];
                            widgets::pick(ui, &format!("py{k}"), &mut y, &VARS);
                            ui.label("vs");
                            widgets::pick(ui, &format!("px{k}"), &mut x, &VARS);
                            self.fui.plots[k] = (x, y);
                        });
                        let (xv, yv) = self.fui.plots[k];
                        let mut plot = Plot::new(format!("polar{k}")).height(ph / 2.0 - 40.0);
                        if polars.len() <= 5 {
                            plot = plot.legend(Legend::default().position(egui_plot::Corner::RightBottom));
                        }
                        let r = plot.x_axis_label(VARS[xv]).y_axis_label(VARS[yv]).show(ui, |pu| {
                            for (i, (p, label)) in polars.iter().enumerate() {
                                let pts: Vec<[f64; 2]> = p.points.iter().map(|q| [var(q, xv), var(q, yv)]).collect();
                                let name = format!("{} {}", p.foil, label.name);
                                pu.line(Line::new(name.clone(), PlotPoints::from(pts.clone())).color(series_color(i)));
                                pu.points(Points::new(name.clone(), PlotPoints::from(pts)).radius(2.0_f32).color(series_color(i)));
                                if self.fui.show_failed && xv == 0 && !p.failed.is_empty() && p.polar_type <= 3 {
                                    // unconverged alphas as crosses on the x axis value line
                                    let lo = p.points.iter().map(|q| var(q, yv)).fold(f64::MAX, f64::min);
                                    let fpts: Vec<[f64; 2]> = p.failed.iter().map(|a| [*a, lo]).collect();
                                    pu.points(Points::new(format!("{name} not converged"), PlotPoints::from(fpts)).shape(egui_plot::MarkerShape::Cross).radius(5.0_f32).color(Color32::from_rgb(230, 80, 70)));
                                }
                            }
                            if pu.response().clicked() {
                                if let Some(c) = pu.pointer_coordinate() {
                                    let b = pu.plot_bounds();
                                    let (sx, sy) = (b.width().max(1e-12), b.height().max(1e-12));
                                    let mut best = (f64::MAX, None);
                                    for (p, label) in &polars {
                                        for q in &p.points {
                                            let d = ((var(q, xv) - c.x) / sx).powi(2) + ((var(q, yv) - c.y) / sy).powi(2);
                                            if d < best.0 {
                                                best = (d, Some((label.key.0.clone(), label.key.1.clone(), *q)));
                                            }
                                        }
                                    }
                                    if best.0 < 0.002 {
                                        clicked = best.1;
                                    }
                                }
                            }
                        });
                        r.response.on_hover_text("click a point to show its Cp and boundary layer");
                    });
                    if k % 2 == 1 {
                        ui.end_row();
                    }
                }
            });
            if let Some((foil, pol, point)) = clicked {
                self.show_point(&foil, &pol, point);
            }
            if let Some(d) = self.point_detail.clone() {
                ui.separator();
                self.detail_plots(ui, &d, w);
            }
        });
    }

    pub(crate) fn detail_plots(&mut self, ui: &mut egui::Ui, d: &PointDetail, w: f32) {
        let q = &d.point;
        ui.horizontal(|ui| {
            ui.label(RichText::new(format!("alpha {:.2}  CL {:.4}  CD {:.5}  Cm {:.4}  L/D {:.1}  Xtr {:.3}/{:.3}  Re {:.0}", q.alpha, q.cl, q.cd, q.cm, q.ld(), q.xtr_top, q.xtr_bot, q.re)).strong());
            ui.checkbox(&mut self.fui.cp_inviscid, "inviscid Cp");
            ui.checkbox(&mut self.fui.bl_arc_length, "BL versus arc length");
            ui.label("BL variable:");
            widgets::pick(ui, "blvar", &mut self.fui.bl_var, &["Ue/Vinf", "shape factor H", "Cf", "displacement thickness", "momentum thickness", "N / sqrt(Ctau)"]);
            if ui.small_button("close").clicked() {
                self.point_detail = None;
            }
        });
        let h = ui.available_height() - 4.0;
        ui.horizontal(|ui| {
            ui.vertical(|ui| {
                ui.set_width(w / 2.0 - 6.0);
                Plot::new("cp").height(h).legend(Legend::default()).y_axis_label("-Cp").x_axis_label("x/c").show(ui, |pu| {
                    let pts: Vec<[f64; 2]> = d.x.iter().zip(&d.cp_visc).map(|(x, c)| [*x, -c]).collect();
                    pu.line(Line::new("-Cp viscous", PlotPoints::from(pts)).color(series_color(0)).width(2.0_f32));
                    if self.fui.cp_inviscid {
                        let pts: Vec<[f64; 2]> = d.x.iter().zip(&d.cp_inv).map(|(x, c)| [*x, -c]).collect();
                        pu.line(Line::new("-Cp inviscid", PlotPoints::from(pts)).color(Color32::GRAY).style(egui_plot::LineStyle::dashed_loose()));
                    }
                });
            });
            ui.vertical(|ui| {
                ui.set_width(w / 2.0 - 6.0);
                let v = self.fui.bl_var;
                Plot::new("bl").height(h).legend(Legend::default()).x_axis_label(if self.fui.bl_arc_length { "s/c" } else { "x/c" }).show(ui, |pu| {
                    for (i, (name, b)) in [("top", &d.top), ("bottom", &d.bot), ("wake", &d.wake)].iter().enumerate() {
                        let ys = match v {
                            0 => &b.ue,
                            1 => &b.h,
                            2 => &b.cf,
                            3 => &b.dstar,
                            4 => &b.theta,
                            _ => &b.n_or_ctau,
                        };
                        let coordinate = if self.fui.bl_arc_length { &b.s } else { &b.x };
                        let pts: Vec<[f64; 2]> = coordinate.iter().zip(ys).map(|(x, y)| [*x, *y]).collect();
                        pu.line(Line::new(*name, PlotPoints::from(pts)).color(series_color(i)));
                    }
                });
            });
        });
    }

    /// Resolve the 2D analysis settings (Mach, Ncrit, bottom Ncrit, trips, wake
    /// controls) of the polar family actually used for `foil_name` in `polar`.
    pub(crate) fn resolve_source_foil_analysis(&mut self, polar: &foiley_aero3d::PlanePolar, foil_name: &str) -> Option<AnalysisSettings> {
        if foil_name.is_empty() {
            return None;
        }
        let sel = polar.def.as_ref().map(|d| d.family).unwrap_or_default();
        let db = self.foil_db();
        let base = AnalysisSettings::default();
        if let Ok(Some(id)) = db.resolve(foil_name, &sel) {
            let fam = db.family(id);
            let k = fam.key;
            let mut st = fam.polars.first().and_then(|p| p.settings.clone()).unwrap_or(base);
            st.mach = k.mach;
            st.ncrit = k.ncrit;
            st.ncrit_bot = k.ncrit_bot;
            st.xtr_top = k.xtr_top;
            st.xtr_bot = k.xtr_bot;
            return Some(st);
        }
        // Fallback: if the polar definition specifies explicit family settings, carry them.
        if sel != foiley_aero3d::FamilySelector::default() {
            return Some(AnalysisSettings {
                mach: sel.mach.unwrap_or(base.mach),
                ncrit: sel.ncrit.unwrap_or(base.ncrit),
                ncrit_bot: sel.ncrit_bot,
                xtr_top: sel.xtr_top.unwrap_or(base.xtr_top),
                xtr_bot: sel.xtr_bot.unwrap_or(base.xtr_bot),
                ..base
            });
        }
        None
    }

    /// Populate `self.fui.opt.operating_points` from the selected points of a 3D polar
    /// at `(wing, span_pos)`, aligning the selected foil and 2D flow settings.
    pub(crate) fn apply_3d_station_points(&mut self, polar_key: &(String, String), wing: usize, span_pos: f64, selected_points: &BTreeSet<usize>) {
        let Some(polar) = self.project.plane_polars.iter().find(|p| p.plane == polar_key.0 && p.name == polar_key.1).cloned() else {
            return;
        };
        let plane = self.project.planes.iter().find(|pl| pl.name == polar.plane);
        let stations = polar.wing_stations(plane, wing);
        let station = stations
            .iter()
            .min_by(|a, b| (a.span_pos - span_pos).abs().total_cmp(&(b.span_pos - span_pos).abs()))
            .cloned();
        let actual_y = station.as_ref().map(|s| s.span_pos).unwrap_or(span_pos);
        let wing_name = station.as_ref().map(|s| s.wing_name.clone()).unwrap_or_else(|| format!("wing {wing}"));
        let foil_name = station.as_ref().and_then(|s| s.foil.clone()).unwrap_or_default();

        // Keep exact regime ordering, labels and default goals when the selected
        // points match `pick_flight_regimes` (guaranteed agreement with CLI).
        let regimes = polar.pick_flight_regimes(wing, actual_y);
        let regime_set: BTreeSet<usize> = regimes.iter().map(|r| r.point_index).collect();
        let rows: Vec<OperatingPoint> = if !regimes.is_empty() && *selected_points == regime_set {
            regimes.iter().map(|sp| sp.to_default_operating_point()).collect()
        } else {
            let regime_map: HashMap<usize, (String, DragGoal)> = regimes.into_iter().map(|r| (r.point_index, (r.label, r.default_goal))).collect();
            let mut pts: Vec<foiley_aero3d::StationPoint> = selected_points
                .iter()
                .filter_map(|&idx| {
                    let fallback = polar.points.get(idx).map(|o| format!("a={:.1} V={:.1}", o.alpha, o.velocity)).unwrap_or_default();
                    let (label, goal) = regime_map.get(&idx).cloned().unwrap_or((fallback, DragGoal::Minimise));
                    let mut sp = polar.station_point(idx, wing, actual_y, label)?;
                    sp.default_goal = goal;
                    Some(sp)
                })
                .collect();
            if pts.is_empty() {
                self.notify("pick at least one 3D operating point first", true);
                return;
            }
            // Order consistently with the polar's flight envelope (ascending speed
            // when speed varies, otherwise descending whole-aircraft CL).
            let (v_min, v_max) = pts.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), p| (lo.min(p.velocity), hi.max(p.velocity)));
            let v_varies = (v_max - v_min) / v_max.max(1e-9) > 0.05;
            if v_varies {
                pts.sort_by(|a, b| a.velocity.total_cmp(&b.velocity).then_with(|| b.plane_cl.total_cmp(&a.plane_cl)));
            } else {
                pts.sort_by(|a, b| b.plane_cl.total_cmp(&a.plane_cl));
            }
            let any_cap = pts.iter().any(|p| p.default_goal.is_cap());
            let n = pts.len();
            pts.iter()
                .enumerate()
                .map(|(i, sp)| {
                    let goal = if any_cap {
                        sp.default_goal
                    } else if n >= 2 && i == 0 {
                        DragGoal::AtMostOriginal
                    } else {
                        DragGoal::Minimise
                    };
                    sp.to_operating_point(goal, 1.0)
                })
                .collect()
        };
        let n = rows.len();

        // Detach any previous optimiser job/result so an earlier candidate can
        // never be installed onto this newly loaded wing station.
        if let Some((old_id, _)) = self.fui.opt_job.take() {
            if let Some(j) = self.jobs.get(old_id) {
                if !j.status().is_finished() {
                    j.cancel();
                }
            }
        }
        self.fui.opt.operating_points = rows;
        self.fui.opt_multipoint = true;
        self.fui.opt_sel_pareto = None;
        self.fui.opt_result = None;

        let source_analysis = self.resolve_source_foil_analysis(&polar, &foil_name);
        if !foil_name.is_empty() && self.project.foil(&foil_name).is_some() {
            self.sel_foil = Some(foil_name.clone());
            self.fui.preview = None;
            self.fui.opt_save_name = self.project.unique_foil_name(&format!("{foil_name} opt"));
            // Inherit resolved Mach/Ncrit/trips/wake controls so 2D and 3D agree.
            // With no resolvable source, reset the controls the optimiser panel does not
            // show so an earlier station's trips/wake cannot silently carry over.
            let d = AnalysisSettings::default();
            let src = source_analysis.as_ref().unwrap_or(&d);
            if source_analysis.is_some() {
                self.fui.opt.analysis.mach = src.mach;
                self.fui.opt.analysis.ncrit = src.ncrit;
            }
            self.fui.opt.analysis.ncrit_bot = src.ncrit_bot;
            self.fui.opt.analysis.xtr_top = src.xtr_top;
            self.fui.opt.analysis.xtr_bot = src.xtr_bot;
            self.fui.opt.analysis.wake_length = src.wake_length;
            self.fui.opt.analysis.wake_dissipation = src.wake_dissipation;
            // Set a practical default spar thickness constraint without panicking on thin foils.
            if let Some(f) = self.project.foil(&foil_name) {
                let spar_x = self.fui.opt.spar.map(|sp| sp.x).unwrap_or(0.30);
                let cur_t = f.thickness_at(spar_x);
                if cur_t > 0.005 {
                    let default_min = default_spar_min(cur_t);
                    match &mut self.fui.opt.spar {
                        None => self.fui.opt.spar = Some(SparConstraint { x: spar_x, min_thickness: default_min }),
                        Some(sp) if sp.min_thickness > cur_t + 1e-4 => sp.min_thickness = default_min,
                        _ => {}
                    }
                }
            }
        }
        self.fui.opt_3d_origin = Some(SectionOptimOrigin {
            plane: polar.plane.clone(),
            polar_name: polar.name.clone(),
            polar_def: polar.def.clone(),
            wing,
            wing_name: wing_name.clone(),
            span_pos: actual_y,
            foil: foil_name,
            source_analysis,
        });
        self.notify(format!("loaded {} operating points from {} ({wing_name} y = {:.3} m)", n, polar.name, actual_y), false);
    }

    /// "Use points from 3D analysis" sub-panel inside the optimiser.
    pub(crate) fn picker_3d_ui(&mut self, ui: &mut egui::Ui) {
        let force_open = self.fui.opt_from_3d.force_open.take();
        let polars: Vec<(String, String)> = self
            .project
            .plane_polars
            .iter()
            .filter(|p| p.points.iter().any(|o| !o.strips.is_empty()))
            .map(|p| (p.plane.clone(), p.name.clone()))
            .collect();
        let mut go_3d = false;
        let mut apply_req: Option<Apply3dRequest> = None;

        egui::CollapsingHeader::new(RichText::new("Use points from 3D analysis").strong())
            .default_open(false)
            .open(force_open)
            .show(ui, |ui| {
                if polars.is_empty() {
                    hint(ui, "Run a 3D analysis first (e.g. a T2 fixed-lift or T3 glide polar on the glider) to extract local Re and CL from a wing station.");
                    if ui.button("Go to 3D analysis").clicked() {
                        go_3d = true;
                    }
                    return;
                }
                // Keep selected polar valid
                if self.fui.opt_from_3d.polar.as_ref().is_none_or(|k| !polars.contains(k)) {
                    let prefer = self.pui.sel_polar.clone().filter(|k| polars.contains(k)).unwrap_or_else(|| polars[0].clone());
                    self.fui.opt_from_3d.polar = Some(prefer);
                    self.fui.opt_from_3d.span_pos = None;
                    self.fui.opt_from_3d.selected_points.clear();
                }
                let polar_key = self.fui.opt_from_3d.polar.clone().unwrap();
                let mut polar_changed = false;
                ui.horizontal(|ui| {
                    ui.label("3D polar");
                    egui::ComboBox::from_id_salt("opt3d_pol")
                        .width(210.0)
                        .selected_text(format!("{} / {}", polar_key.0, polar_key.1))
                        .show_ui(ui, |ui| {
                            for k in &polars {
                                if ui.selectable_label(k == &polar_key, format!("{} / {}", k.0, k.1)).clicked() && k != &polar_key {
                                    self.fui.opt_from_3d.polar = Some(k.clone());
                                    polar_changed = true;
                                }
                            }
                        });
                });
                if polar_changed {
                    self.fui.opt_from_3d.span_pos = None;
                    self.fui.opt_from_3d.selected_points.clear();
                }
                let polar_key = self.fui.opt_from_3d.polar.clone().unwrap();
                let Some(polar) = self.project.plane_polars.iter().find(|p| p.plane == polar_key.0 && p.name == polar_key.1) else {
                    return;
                };
                let plane = self.project.planes.iter().find(|pl| pl.name == polar.plane);
                let wings = polar.strip_wings();
                if wings.is_empty() {
                    hint(ui, "This polar has no saved strip distributions.");
                    return;
                }
                if !wings.contains(&self.fui.opt_from_3d.wing) {
                    self.fui.opt_from_3d.wing = wings[0];
                    self.fui.opt_from_3d.span_pos = None;
                }
                if wings.len() > 1 {
                    let cur_w = self.fui.opt_from_3d.wing;
                    let cur_name = polar.wing_name_for_strip(plane, cur_w);
                    ui.horizontal(|ui| {
                        ui.label("wing");
                        egui::ComboBox::from_id_salt("opt3d_wing").selected_text(cur_name).show_ui(ui, |ui| {
                            for &wi in &wings {
                                let wname = polar.wing_name_for_strip(plane, wi);
                                if ui.selectable_value(&mut self.fui.opt_from_3d.wing, wi, wname).changed() {
                                    self.fui.opt_from_3d.span_pos = None;
                                }
                            }
                        });
                    });
                }
                let wing = self.fui.opt_from_3d.wing;
                let stations = polar.wing_stations(plane, wing);
                if stations.is_empty() {
                    return;
                }
                let sel_st_idx = match self.fui.opt_from_3d.span_pos {
                    Some(y) => stations.iter().enumerate().min_by(|a, b| (a.1.span_pos - y).abs().total_cmp(&(b.1.span_pos - y).abs())).map(|(i, _)| i).unwrap_or(0),
                    None => {
                        let idx = stations
                            .iter()
                            .enumerate()
                            .filter(|(_, s)| s.span_pos >= 0.0)
                            .min_by(|a, b| (a.1.span_frac - 0.45).abs().total_cmp(&(b.1.span_frac - 0.45).abs()))
                            .map(|(i, _)| i)
                            .unwrap_or(stations.len() / 2);
                        self.fui.opt_from_3d.span_pos = Some(stations[idx].span_pos);
                        idx
                    }
                };
                let st = &stations[sel_st_idx];
                let actual_y = st.span_pos;
                ui.horizontal(|ui| {
                    ui.label("station");
                    let cur_txt = format!("y {:+.3} m ({:.0}%, c {:.3} m)", st.span_pos, st.span_frac * 100.0, st.chord);
                    egui::ComboBox::from_id_salt("opt3d_st").width(210.0).selected_text(cur_txt).show_ui(ui, |ui| {
                        for s in &stations {
                            let foil_s = s.foil.as_deref().unwrap_or("");
                            let txt = format!("y {:+.3} m ({:.0}%, c {:.3} m) {foil_s}", s.span_pos, s.span_frac * 100.0, s.chord);
                            if ui.selectable_label((s.span_pos - actual_y).abs() < 1e-6, txt).clicked() {
                                self.fui.opt_from_3d.span_pos = Some(s.span_pos);
                            }
                        }
                    });
                });
                if let Some(f) = &st.foil {
                    if let Some((a, b, t)) = &st.foil_blend {
                        hint(ui, &format!("station foil: {:.0}% {a} / {:.0}% {b} (dominant: {f}; rerun replaces sections using {f})", (1.0 - t) * 100.0, t * 100.0));
                    } else {
                        hint(ui, &format!("station foil: {f}"));
                    }
                }
                // Default point selection if empty: slow / cruise / fast
                if self.fui.opt_from_3d.selected_points.is_empty() {
                    for r in polar.pick_flight_regimes(wing, actual_y) {
                        self.fui.opt_from_3d.selected_points.insert(r.point_index);
                    }
                }
                let regime_tags: HashMap<usize, String> = polar
                    .pick_flight_regimes(wing, actual_y)
                    .into_iter()
                    .map(|r| (r.point_index, r.label))
                    .collect();

                ui.horizontal(|ui| {
                    if ui.small_button("Pick slow / cruise / fast").clicked() {
                        self.fui.opt_from_3d.selected_points = regime_tags.keys().copied().collect();
                    }
                    if ui.small_button("Clear").clicked() {
                        self.fui.opt_from_3d.selected_points.clear();
                    }
                });

                egui::ScrollArea::vertical().id_salt("opt3d_pts").max_height(135.0).show(ui, |ui| {
                    egui::Grid::new("opt3d_grid").striped(true).spacing([6.0, 2.0]).show(ui, |ui| {
                        for h in ["", "alpha", "V", "L/D", "local Cl", "local Re", ""] {
                            ui.label(RichText::new(h).small().strong());
                        }
                        ui.end_row();
                        for (idx, opp) in polar.points.iter().enumerate() {
                            let Some(sr) = polar.strip_at(idx, wing, actual_y) else { continue };
                            let mut on = self.fui.opt_from_3d.selected_points.contains(&idx);
                            if ui.checkbox(&mut on, "").changed() {
                                if on {
                                    self.fui.opt_from_3d.selected_points.insert(idx);
                                } else {
                                    self.fui.opt_from_3d.selected_points.remove(&idx);
                                }
                            }
                            ui.label(RichText::new(format!("{:.1}°", opp.alpha)).small());
                            ui.label(RichText::new(format!("{:.1}", opp.velocity)).small());
                            ui.label(RichText::new(format!("{:.1}", opp.ld())).small());
                            ui.label(RichText::new(format!("{:.3}", sr.cl)).small());
                            ui.label(RichText::new(format!("{:.0}k", sr.re / 1e3)).small());
                            let tag_txt = regime_tags.get(&idx).map(|s| s.as_str()).unwrap_or("");
                            if sr.out_of_polar {
                                let env = foiley_aero3d::foildb::Envelope::from_u8(sr.envelope).label();
                                let combined = if tag_txt.is_empty() { "clamped".into() } else { format!("{tag_txt} (!)") };
                                ui.label(RichText::new(combined).small().color(Color32::from_rgb(235, 165, 70)))
                                    .on_hover_text(format!("2D polar lookup at this station was {env}"));
                            } else if !tag_txt.is_empty() {
                                ui.label(RichText::new(tag_txt).small().color(Color32::from_rgb(120, 200, 255)));
                            } else {
                                ui.label("");
                            }
                            ui.end_row();
                        }
                    });
                });

                let n_sel = self.fui.opt_from_3d.selected_points.len();
                if ui.add_enabled(n_sel > 0, egui::Button::new(format!("Use {n_sel} selected point(s)"))).clicked() {
                    apply_req = Some((polar_key, wing, actual_y, self.fui.opt_from_3d.selected_points.clone()));
                }
            });

        if go_3d {
            self.module = crate::Module::PlaneAnalysis;
        }
        if let Some((pk, wing, y, pts)) = apply_req {
            self.apply_3d_station_points(&pk, wing, y, &pts);
        }
    }
}
