//! Viewport decorations: backdrop, ground grid, overlay points, legend,
//! orientation gizmo and the HUD toolbar.

use super::*;

pub(crate) fn draw_backdrop(painter: &Painter, rect: Rect, dark: bool) {
    let (top, bot) = if dark {
        (Color32::from_rgb(18, 22, 30), Color32::from_rgb(10, 13, 19))
    } else {
        (
            Color32::from_rgb(232, 237, 244),
            Color32::from_rgb(214, 221, 232),
        )
    };
    let mut m = egui::Mesh::default();
    m.colored_vertex(rect.left_top(), top);
    m.colored_vertex(rect.right_top(), top);
    m.colored_vertex(rect.right_bottom(), bot);
    m.colored_vertex(rect.left_bottom(), bot);
    m.add_triangle(0, 1, 2);
    m.add_triangle(0, 2, 3);
    painter.add(egui::Shape::mesh(m));
    painter.rect_stroke(
        rect,
        CornerRadius::same(4),
        Stroke::new(
            1.0_f32,
            if dark {
                Color32::from_rgb(42, 49, 62)
            } else {
                Color32::from_rgb(180, 190, 204)
            },
        ),
        egui::StrokeKind::Inside,
    );
}

#[derive(Clone, Copy)]
pub(crate) struct GridSpec {
    pub(crate) step: f64,
    pub(crate) half_steps: i32,
    pub(crate) origin_x: f64,
    pub(crate) z: f64,
}

pub(crate) fn compute_grid_spec(bounds: BoundingSphere) -> GridSpec {
    let target_step = (bounds.radius * 0.35).max(0.05);
    let exp = target_step.log10().floor();
    let base = 10.0_f64.powf(exp);
    let norm = target_step / base;
    let step = if norm < 1.5 {
        base
    } else if norm < 3.5 {
        2.0 * base
    } else if norm < 7.5 {
        5.0 * base
    } else {
        10.0 * base
    };
    let half_steps = ((bounds.radius * 2.2 / step).ceil() as i32).clamp(4, 14);
    let origin_x = (bounds.center.x / step).round() * step;
    GridSpec {
        step,
        half_steps,
        origin_x,
        z: 0.0,
    }
}

pub(crate) fn compute_extra_extent(
    bounds: BoundingSphere,
    grid: Option<GridSpec>,
    overlay_lines: &[(Vec3, Vec3, Color32)],
) -> f64 {
    let mut extra = 0.0_f64;
    if let Some(g) = grid {
        let grid_r = g.step * g.half_steps as f64 * 1.45;
        extra = extra.max((grid_r - bounds.radius).max(0.0));
    }
    // Include overlay extents (e.g. wakes) in clip planes so they aren't cut off,
    // without polluting Fit's bounding sphere.
    for &(a, b, _) in overlay_lines {
        for p in [a, b] {
            let d = (p - bounds.center).norm();
            if d.is_finite() {
                extra = extra.max((d - bounds.radius).max(0.0));
            }
        }
    }
    extra
}

pub(crate) fn build_grid_lines(g: GridSpec, dark: bool) -> Vec<(Vec3, Vec3, Color32)> {
    let n = g.half_steps;
    let min_x = g.origin_x - n as f64 * g.step;
    let max_x = g.origin_x + n as f64 * g.step;
    let min_y = -(n as f64) * g.step;
    let max_y = (n as f64) * g.step;

    let minor = if dark {
        Color32::from_rgba_unmultiplied(120, 138, 165, 36)
    } else {
        Color32::from_rgba_unmultiplied(70, 85, 110, 40)
    };
    let major = if dark {
        Color32::from_rgba_unmultiplied(145, 165, 195, 68)
    } else {
        Color32::from_rgba_unmultiplied(60, 75, 100, 72)
    };
    let x_axis = Color32::from_rgba_unmultiplied(215, 85, 85, 110);
    let y_axis = Color32::from_rgba_unmultiplied(85, 195, 115, 110);

    let mut out = Vec::with_capacity((2 * n as usize + 1) * 2);
    for i in -n..=n {
        let x = g.origin_x + i as f64 * g.step;
        let is_zero = x.abs() < g.step * 1e-4;
        let col = if is_zero {
            y_axis
        } else if i % 5 == 0 {
            major
        } else {
            minor
        };
        out.push((Vec3::new(x, min_y, g.z), Vec3::new(x, max_y, g.z), col));

        let y = i as f64 * g.step;
        let col_y = if i == 0 {
            x_axis
        } else if i % 5 == 0 {
            major
        } else {
            minor
        };
        out.push((Vec3::new(min_x, y, g.z), Vec3::new(max_x, y, g.z), col_y));
    }
    out
}

pub(crate) fn draw_overlay_points(
    painter: &Painter,
    rect: Rect,
    cam: &Camera,
    near: f64,
    perspective: bool,
    points: &[(Vec3, Color32, String)],
) {
    for (p, col, label) in points {
        let Some((s, _)) = cam.project_point(*p, rect, near, perspective) else {
            continue;
        };
        if !rect.expand(40.0).contains(s) {
            continue;
        }
        painter.circle_filled(s, 5.2, Color32::from_rgba_unmultiplied(10, 14, 20, 210));
        painter.circle_filled(s, 3.6, *col);
        if !label.is_empty() {
            draw_pill_badge(
                painter,
                s + Vec2::new(8.0, -6.0),
                egui::Align2::LEFT_BOTTOM,
                label,
                *col,
                Color32::from_rgba_unmultiplied(14, 18, 26, 205),
            );
        }
    }
}

pub(crate) fn draw_pill_badge(
    painter: &Painter,
    pos: Pos2,
    align: egui::Align2,
    text: &str,
    text_col: Color32,
    bg: Color32,
) {
    let font = FontId::proportional(11.5);
    let pad = Vec2::new(6.0, 2.5);
    let width = (painter.clip_rect().width() - pad.x * 2.0 - 24.0).max(32.0);
    let galley = painter.layout(text.to_string(), font, text_col, width);
    let pill_size = galley.size() + pad * 2.0;
    let text_rect = align.anchor_size(pos, pill_size);
    painter.rect_filled(text_rect, CornerRadius::same(4), bg);
    painter.rect_stroke(
        text_rect,
        CornerRadius::same(4),
        Stroke::new(
            0.8_f32,
            Color32::from_rgba_unmultiplied(text_col.r(), text_col.g(), text_col.b(), 110),
        ),
        egui::StrokeKind::Inside,
    );
    painter.galley(text_rect.min + pad, galley, text_col);
}

pub(crate) fn draw_legend(painter: &Painter, rect: Rect, f: &ColorField<'_>, text_col: Color32, dark: bool) {
    let r = Rect::from_min_size(
        Pos2::new(rect.right() - 28.0, rect.top() + 52.0),
        Vec2::new(14.0, 150.0),
    );
    let bg = r
        .expand2(Vec2::new(56.0, 20.0))
        .translate(Vec2::new(-24.0, 0.0));
    painter.rect_filled(
        bg,
        CornerRadius::same(5),
        if dark {
            Color32::from_rgba_unmultiplied(14, 18, 26, 185)
        } else {
            Color32::from_rgba_unmultiplied(244, 247, 252, 205)
        },
    );
    let n = 40;
    for k in 0..n {
        let t0 = k as f32 / n as f32;
        let y0 = r.bottom() - t0 * r.height();
        let y1 = r.bottom() - (k + 1) as f32 / n as f32 * r.height();
        painter.rect_filled(
            Rect::from_min_max(Pos2::new(r.left(), y1), Pos2::new(r.right(), y0)),
            0.0,
            colormap(t0),
        );
    }
    painter.rect_stroke(
        r,
        0.0,
        Stroke::new(0.8_f32, Color32::from_white_alpha(60)),
        egui::StrokeKind::Inside,
    );
    painter.text(
        Pos2::new(r.left() - 5.0, r.top()),
        egui::Align2::RIGHT_CENTER,
        format!("{:.3}", f.max),
        FontId::proportional(11.0),
        text_col,
    );
    painter.text(
        Pos2::new(r.left() - 5.0, r.center().y),
        egui::Align2::RIGHT_CENTER,
        format!("{:.3}", 0.5 * (f.min + f.max)),
        FontId::proportional(10.5),
        Color32::from_rgba_unmultiplied(text_col.r(), text_col.g(), text_col.b(), 170),
    );
    painter.text(
        Pos2::new(r.left() - 5.0, r.bottom()),
        egui::Align2::RIGHT_CENTER,
        format!("{:.3}", f.min),
        FontId::proportional(11.0),
        text_col,
    );
    painter.text(
        Pos2::new(r.right(), r.top() - 6.0),
        egui::Align2::RIGHT_BOTTOM,
        &f.label,
        FontId::proportional(11.5),
        text_col,
    );
}

pub(crate) fn draw_orientation_gizmo(
    ui: &mut Ui,
    painter: &Painter,
    center: Pos2,
    radius: f32,
    cam: &Camera,
    id_salt: &str,
) -> Option<ViewPreset> {
    let gizmo_rect = Rect::from_center_size(center, Vec2::splat(radius * 2.0 + 22.0));
    let id = ui.make_persistent_id(Id::new("view3d_gizmo").with(id_salt));
    let resp = ui.interact(gizmo_rect, id, Sense::click());
    let hovered_disc = resp.hovered();

    // Subtle circular backing disc.
    painter.circle_filled(
        center,
        radius + 9.0,
        Color32::from_rgba_unmultiplied(20, 26, 36, if hovered_disc { 175 } else { 110 }),
    );
    if hovered_disc {
        painter.circle_stroke(
            center,
            radius + 9.0,
            Stroke::new(1.0_f32, Color32::from_white_alpha(45)),
        );
    }

    let b = cam.basis();
    struct AxisNode {
        dir: Vec3,
        label: &'static str,
        pos_axis: bool,
        col: Color32,
        preset: ViewPreset,
        screen: Pos2,
        depth: f64,
    }

    let defs = [
        (
            Vec3::X,
            "+X",
            true,
            Color32::from_rgb(232, 86, 86),
            ViewPreset::Rear,
        ),
        (
            -Vec3::X,
            "-X",
            false,
            Color32::from_rgb(175, 78, 78),
            ViewPreset::Front,
        ),
        (
            Vec3::Y,
            "+Y",
            true,
            Color32::from_rgb(86, 206, 114),
            ViewPreset::Right,
        ),
        (
            -Vec3::Y,
            "-Y",
            false,
            Color32::from_rgb(76, 155, 96),
            ViewPreset::Left,
        ),
        (
            Vec3::Z,
            "+Z",
            true,
            Color32::from_rgb(92, 148, 245),
            ViewPreset::Top,
        ),
        (
            -Vec3::Z,
            "-Z",
            false,
            Color32::from_rgb(76, 112, 185),
            ViewPreset::Bottom,
        ),
    ];

    let mut nodes: Vec<AxisNode> = defs
        .into_iter()
        .map(|(dir, label, pos_axis, col, preset)| {
            let sx = dir.dot(b.right) as f32;
            let sy = dir.dot(b.up) as f32;
            let depth = -dir.dot(b.forward); // larger = closer to viewer
            AxisNode {
                dir,
                label,
                pos_axis,
                col,
                preset,
                screen: center + Vec2::new(sx, -sy) * radius,
                depth,
            }
        })
        .collect();

    // Sort back-to-front so front axes paint over rear axes.
    nodes.sort_by(|a, b| a.depth.total_cmp(&b.depth));

    // Find front-most hovered axis cap.
    let hovered_node: Option<usize> = resp.hover_pos().and_then(|hp| {
        nodes
            .iter()
            .enumerate()
            .rev()
            .find(|(_, n)| {
                let r = if n.pos_axis { 9.5 } else { 7.5 };
                hp.distance(n.screen) <= r + 2.5
            })
            .map(|(i, _)| i)
    });

    for (i, n) in nodes.iter().enumerate() {
        let is_hov = hovered_node == Some(i);
        let alpha = if n.depth >= -0.05 { 245 } else { 145 };
        let cap_col = Color32::from_rgba_unmultiplied(n.col.r(), n.col.g(), n.col.b(), alpha);
        if n.pos_axis {
            painter.line_segment([center, n.screen], Stroke::new(2.0_f32, cap_col));
            let cap_r = if is_hov { 9.5 } else { 8.0 };
            painter.circle_filled(n.screen, cap_r, cap_col);
            if is_hov {
                painter.circle_stroke(n.screen, cap_r + 1.0, Stroke::new(1.5_f32, Color32::WHITE));
            }
            painter.text(
                n.screen,
                egui::Align2::CENTER_CENTER,
                &n.label[1..],
                FontId::proportional(10.5),
                Color32::from_rgb(16, 20, 26),
            );
        } else {
            if hovered_disc || is_hov {
                painter.line_segment(
                    [center, n.screen],
                    Stroke::new(
                        1.0_f32,
                        Color32::from_rgba_unmultiplied(n.col.r(), n.col.g(), n.col.b(), 80),
                    ),
                );
            }
            let cap_r = if is_hov { 8.0 } else { 5.5 };
            painter.circle_filled(
                n.screen,
                cap_r,
                Color32::from_rgba_unmultiplied(24, 30, 42, if is_hov { 235 } else { 170 }),
            );
            painter.circle_stroke(
                n.screen,
                cap_r,
                Stroke::new(1.4_f32, if is_hov { Color32::WHITE } else { cap_col }),
            );
            if is_hov {
                painter.text(
                    n.screen,
                    egui::Align2::CENTER_CENTER,
                    n.label,
                    FontId::proportional(9.0),
                    Color32::WHITE,
                );
            }
        }
        let _ = n.dir;
    }

    if let Some(i) = hovered_node {
        let preset = nodes[i].preset;
        resp.clone()
            .on_hover_text(format!("Click: {}", preset.label()));
        if resp.clicked() {
            return Some(preset);
        }
    } else if hovered_disc {
        resp.on_hover_text("Click an axis to snap view (1: Front, 3: Side, 7: Top, 0: Iso)");
    }

    None
}

pub(crate) fn draw_hud_toolbar(
    ui: &mut Ui,
    rect: Rect,
    cam: &mut Camera,
    prefs: &mut ViewPrefs,
    bounds: BoundingSphere,
    now_sec: f64,
    id_salt: &str,
) -> Rect {
    let bar_rect = Rect::from_min_max(
        Pos2::new(rect.left() + 8.0, rect.top() + 8.0),
        Pos2::new(rect.right() - 8.0, rect.top() + 36.0),
    );
    let mut child = ui.new_child(
        UiBuilder::new()
            .id_salt(Id::new("view3d_hud").with(id_salt))
            .max_rect(bar_rect)
            .layout(egui::Layout::right_to_left(egui::Align::Center)),
    );
    child.spacing_mut().item_spacing.x = 4.0;

    let inner = egui::Frame::new()
        .fill(Color32::from_rgba_unmultiplied(16, 20, 28, 200))
        .stroke(Stroke::new(0.8_f32, Color32::from_white_alpha(35)))
        .corner_radius(CornerRadius::same(5))
        .inner_margin(egui::Margin::symmetric(6, 3))
        .show(&mut child, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0;
                // Projection toggle
                let proj_label = if prefs.perspective { "Persp" } else { "Ortho" };
                if ui
                    .small_button(proj_label)
                    .on_hover_text("Toggle Perspective / Orthographic (5)")
                    .clicked()
                {
                    prefs.perspective = !prefs.perspective;
                }
                ui.separator();
                if ui
                    .small_button("Iso")
                    .on_hover_text("Isometric view (0 / R)")
                    .clicked()
                {
                    cam.set_preset(ViewPreset::Iso, None, Some(now_sec));
                    ui.ctx().request_repaint();
                }
                if ui
                    .small_button("Top")
                    .on_hover_text("Top view (7, Shift+7 Bottom)")
                    .clicked()
                {
                    cam.set_preset(ViewPreset::Top, None, Some(now_sec));
                    ui.ctx().request_repaint();
                }
                if ui
                    .small_button("Side")
                    .on_hover_text("Starboard side view (3, Shift+3 Port)")
                    .clicked()
                {
                    cam.set_preset(ViewPreset::Right, None, Some(now_sec));
                    ui.ctx().request_repaint();
                }
                if ui
                    .small_button("Front")
                    .on_hover_text("Nose-on front view (1, Shift+1 Rear)")
                    .clicked()
                {
                    cam.set_preset(ViewPreset::Front, None, Some(now_sec));
                    ui.ctx().request_repaint();
                }
                ui.separator();
                if ui
                    .small_button("Fit")
                    .on_hover_text("Frame aircraft in view (F or double-click MMB)")
                    .clicked()
                {
                    cam.fit_sphere(bounds, rect.size(), prefs.perspective, Some(now_sec));
                    ui.ctx().request_repaint();
                }
                let grid_btn = RichText::new("Grid").color(if prefs.show_grid {
                    Color32::from_rgb(130, 210, 255)
                } else {
                    ui.visuals().weak_text_color()
                });
                if ui
                    .small_button(grid_btn)
                    .on_hover_text("Toggle reference grid (G)")
                    .clicked()
                {
                    prefs.show_grid = !prefs.show_grid;
                }
                ui.menu_button("Nav", |ui| {
                    ui.label(RichText::new("Mouse controls").strong().small());
                    ui.label(prefs.nav_preset.hint());
                    for preset in [NavPreset::Standard, NavPreset::CadBlender] {
                        if ui
                            .selectable_value(&mut prefs.nav_preset, preset, preset.label())
                            .clicked()
                        {
                            ui.close();
                        }
                    }
                    ui.separator();
                    ui.label(RichText::new("Orbit mode").strong().small());
                    for mode in [OrbitMode::Turntable, OrbitMode::Trackball] {
                        if ui
                            .selectable_value(&mut prefs.orbit_mode, mode, mode.label())
                            .clicked()
                        {
                            cam.sync_mode(mode);
                            ui.close();
                        }
                    }
                    ui.separator();
                    if ui.button("Reset view (R)").clicked() {
                        cam.set_preset(
                            ViewPreset::Iso,
                            Some((bounds, rect.size(), prefs.perspective)),
                            Some(now_sec),
                        );
                        ui.ctx().request_repaint();
                        ui.close();
                    }
                });
            });
        });
    inner.response.rect
}
