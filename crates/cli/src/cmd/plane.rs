use crate::args::{Format, PlaneCmd};
use crate::io::{emit_text, ensure_polars, guard_paths, guard_save, load_plane, load_save, parse_flap, parse_n, parse_range, plane_polar_table, preflight_output, publish, run_job, same_file, strips_csv, write_out};
use crate::progress_ui::Ui;
use foiley_aero3d::analysis::{ControlTarget, ElevatorTrim, Method, PolarKind, Range, RefDims};
use foiley_aero3d::geom::Inertia;
use foiley_aero3d::stability::ControlInput;
use foiley_aero3d::PlanePolarDef;
use foiley_app::{JobKind, JobManager, JobOutput};
use foiley_core::atmosphere::{isa, Fluid};
use foiley_core::Vec3;
use std::fmt::Write as _;
use std::path::Path;

pub fn run(mgr: &mut JobManager, ui: &mut Ui, pc: PlaneCmd) -> Result<(), String> {
    match pc {
        PlaneCmd::Info { src } => {
            let (proj, plane) = load_plane(&src)?;
            let db = proj.foil_db();
            println!("plane '{}'", plane.name);
            for w in &plane.wings {
                println!(
                    "  {:14} {:10} span {:.4} m  area {:.4} m2  MAC {:.4} m  AR {:.2}  taper {:.3}  sweep {:.2} deg  sections {}",
                    w.name, w.kind.label(), w.planform_span(), w.planform_area(), w.mac(), w.aspect_ratio(), w.taper(), w.sweep(), w.sections.len()
                );
            }
            for f in &plane.fuses {
                println!("  fuselage {:10} length {:.3} m  wetted area {:.4} m2", f.name, f.length(), f.wetted_area());
            }
            let i = plane.inertia(&db);
            println!("  mass {:.4} kg  CoG ({:.4}, {:.4}, {:.4}) m", i.mass, i.cog.x, i.cog.y, i.cog.z);
            println!("  inertia about CoG: Ixx {:.5}  Iyy {:.5}  Izz {:.5}  Ixz {:.5} kg.m2", i.ixx, i.iyy, i.izz, i.ixz);
            let (h, v) = plane.tail_volumes();
            println!("  tail volumes: horizontal {h:.3}, vertical {v:.4}");
            println!("  foils: {}", plane.foil_names().join(", "));
        }
        PlaneCmd::Export { src, avl, force, mass, stl, thin, xml } => {
            let plane_in = Some(src.plane.clone());
            guard_paths(&[&avl, &mass, &stl, &xml], &[&plane_in])?;
            let (proj, plane) = load_plane(&src)?;
            let db = proj.foil_db();
            if let Some(p) = &avl {
                let dir = p.parent().unwrap_or(Path::new("."));
                let foils: Vec<_> = foiley_aero3d::export::avl_foil_files(&plane, &proj.foils).into_iter().map(|(name, text)| (dir.join(name), text)).collect();
                let differs = |(path, text): &&(std::path::PathBuf, String)| std::fs::read(path).is_ok_and(|old| old != text.as_bytes());
                if let Some((path, _)) = foils.iter().filter(|_| !force).find(differs) {
                    return Err(format!("{} already exists with other coordinates, and the .avl file would use it: choose another folder, or --force to replace it", path.display()));
                }
                publish(p, foiley_aero3d::export::avl(&plane, &db, 0.0).as_bytes(), &[&plane_in])?;
                note!("  wrote {}", p.display());
                for n in foiley_aero3d::export::avl_omissions(&plane) {
                    note!("  note: {n}");
                }
                for (path, text) in &foils {
                    publish(path, text.as_bytes(), &[&plane_in, &avl, &mass, &stl, &xml])?;
                    note!("  wrote {}", path.display());
                }
            }
            if let Some(p) = &mass {
                publish(p, foiley_aero3d::export::avl_mass(&plane, &db).as_bytes(), &[&plane_in])?;
                note!("  wrote {}", p.display());
            }
            if let Some(p) = &stl {
                publish(p, &foiley_aero3d::export::stl_mesh(&plane, &db, !thin).map_err(|e| e.to_string())?, &[&plane_in])?;
                note!("  wrote {}", p.display());
            }
            if let Some(p) = &xml {
                let (text, notes) = foiley_aero3d::xml::write_plane_notes(&plane);
                publish(p, text.as_bytes(), &[&plane_in])?;
                note!("  wrote {}", p.display());
                for n in notes {
                    note!("  note: {n}");
                }
            }
        }
        PlaneCmd::ImportFuselage { src, file, units, triangles, mass, save } => {
            guard_save(&Some(save.clone()), &[&Some(src.plane.clone()), &Some(file.clone())])?;
            preflight_output(&save, false)?;
            let (mut proj, plane) = load_plane(&src)?;
            let idx = proj.planes.iter().position(|p| p.name == plane.name).unwrap_or_else(|| {
                proj.planes.push(plane.clone());
                proj.planes.len() - 1
            });
            let msg = proj.import_fuselage(&file, idx, foiley_app::jobs::parse_unit(&units)?, triangles)?;
            if let Some(f) = proj.planes[idx].fuses.first_mut() {
                f.mass = mass;
            }
            note!("  {msg}");
            proj.save(&save)?;
            note!("  saved {}", save.display());
        }
        PlaneCmd::Analyze {
            src, ptype, method, free_wake, wake_nseg, wake_relax, wake_tol, response, response_amp, response_time,
            response_out, range, speed, alpha, beta, list, inviscid, altitude, water, mass, cog, ground,
            derivatives, strict_envelope, flaps, gains, elevator, reference, auto_polars, family_mach, family_ncrit,
            family_ncrit_bot, family_xtr, strips, save, out,
        } => {
            let plane_in = Some(src.plane.clone());
            guard_paths(&[&out.out, &response_out, &strips], &[&plane_in, &save])?;
            guard_save(&save, &[&plane_in])?;
            // everything that can fail is checked before the computation
            for p in [&out.out, &response_out, &strips].into_iter().flatten() {
                preflight_output(p, true)?;
            }
            if let Some(p) = &save {
                preflight_output(p, false)?;
            }
            let input = response.as_deref().map(parse_response).transpose()?;
            if input.is_some() && !(response_time > 0.0 && response_time.is_finite() && response_amp.is_finite()) {
                return Err("--response-time must be positive and --response-amp a number".into());
            }
            let (mut proj, plane) = load_plane(&src)?;
            // the project to add to; the plane's own project is loaded already
            let own_project = save.as_ref().is_some_and(|p| same_file(p, &src.plane));
            let target = if own_project { None } else { load_save(&save)? };
            let kind = match ptype.to_lowercase().trim_start_matches('t') {
                "1" => PolarKind::FixedSpeed,
                "2" => PolarKind::FixedLift,
                "3" => PolarKind::Glide,
                "4" => PolarKind::FixedAlpha,
                "5" => PolarKind::Sideslip,
                "6" => return Err("T6 control polars are defined in JSON job scripts (`foiley run`), since they need several ranges".into()),
                "7" => PolarKind::Stability,
                "8" => PolarKind::List,
                "9" => PolarKind::TrimmedGlide,
                _ => return Err("--type must be t1..t9".into()),
            };
            let mut viscous = !inviscid;
            let method = match method.to_lowercase().replace(['-', '_'], "").as_str() {
                "vlm1" => Method::Vlm1,
                "vlm2" | "vlm" => Method::Vlm2,
                "panelp1" | "p1" | "trilinear" => Method::PanelP1,
                "llt" => {
                    note!("note: the lifting line (LLT) is retired; running viscous VLM2");
                    viscous = true;
                    Method::Vlm2
                }
                "panel" | "panels" | "3dpanel" | "tripanel" | "triangles" | "tri" => {
                    note!("note: the constant-doublet panel methods are retired; running PanelP1 (linear doublets)");
                    Method::PanelP1
                }
                m => return Err(format!("unknown method '{m}' (vlm1, vlm2, panelp1)")),
            };
            let (a, b, s) = parse_range(range.as_deref().unwrap_or("-4:10:1"))?;
            let fluid = if water { Fluid::water() } else { let air = isa(altitude, 0.0); Fluid { rho: air.rho, mu: air.mu, a: air.a } };
            let mut def = PlanePolarDef {
                kind, method, velocity: speed, alpha, beta, range: Range { from: a, to: b, step: s }, viscous, fluid,
                ground_height: ground, derivatives, free_wake, wake_nseg, wake_relax, wake_tol, strict_envelope, ..Default::default()
            };
            if kind == PolarKind::Stability && range.is_none() {
                def.range = Range { from: 0.0, to: 0.0, step: 1.0 };
            }
            if kind == PolarKind::TrimmedGlide && range.is_none() {
                def.range = Range::TRIMMED_GLIDE_DEFAULT;
            }
            if let Some(spec) = elevator {
                if kind != PolarKind::TrimmedGlide {
                    return Err("--elevator requires --type t9".into());
                }
                let fields: Vec<_> = spec.split(',').map(str::trim).collect();
                let [wing, min, max] = fields.as_slice() else { return Err("--elevator needs wing,min_deg,max_deg".into()) };
                def.elevator_trim = Some(ElevatorTrim {
                    wing: wing.parse().map_err(|_| "--elevator wing must be a zero-based integer index")?,
                    min_deg: min.parse().map_err(|_| "invalid minimum elevator deflection")?,
                    max_deg: max.parse().map_err(|_| "invalid maximum elevator deflection")?,
                });
            }
            if let Some(l) = list {
                def.list = l
                    .split(';')
                    .filter(|t| !t.trim().is_empty())
                    .map(|t| {
                        let [a, b, v] = parse_n::<3>(t, &format!("t8 point '{t}' needs alpha,beta,V"))?;
                        Ok((a, b, v))
                    })
                    .collect::<Result<_, String>>()?;
            }
            def.reference = match reference.to_lowercase().as_str() {
                "projected" => RefDims::Projected,
                "planform" => RefDims::Planform,
                r => {
                    let [area, span, chord] = parse_n::<3>(r, "--reference must be projected, planform or area,span,chord")?;
                    RefDims::Custom { area, span, chord }
                }
            };
            if mass.is_some() || cog.is_some() {
                let mut i: Inertia = plane.inertia(&proj.foil_db());
                if let Some(m) = mass {
                    let k = if i.mass > 0.0 { m / i.mass } else { 1.0 };
                    for v in [&mut i.ixx, &mut i.iyy, &mut i.izz, &mut i.ixz, &mut i.ixy, &mut i.iyz] {
                        *v *= k;
                    }
                    i.mass = m;
                }
                if let Some(c) = cog {
                    let [x, y, z] = parse_n::<3>(&c, "--cog needs x,y,z")?;
                    i.cog = Vec3::new(x, y, z);
                }
                def.inertia = Some(i);
            }
            for f in &flaps {
                let (wing, flap, deg) = parse_flap(f, "--flap needs wing,flap,deg")?;
                def.flaps.push(((wing, flap), deg));
            }
            for g in &gains {
                let (wing, index, deg) = parse_flap(g, "--gain needs wing,flap,deg_per_unit")?;
                def.gains.push((ControlTarget::Flap { wing, index }, deg));
            }
            if input.is_some() && (kind != PolarKind::Stability || def.gains.iter().all(|g| g.1 == 0.0)) {
                return Err("--response needs --type t7 and a control that moves: --gain wing,flap,deg_per_unit".into());
            }
            (def.family.mach, def.family.ncrit, def.family.ncrit_bot) = (family_mach, family_ncrit, family_ncrit_bot);
            if let Some(trips) = family_xtr {
                let [top, bot] = parse_n::<2>(&trips, "--family-xtr needs top,bottom")?;
                (def.family.xtr_top, def.family.xtr_bot) = (Some(top), Some(bot));
            }
            def.name = def.auto_name();
            def.validate()?;
            ensure_polars(mgr, ui, &mut proj, &plane, &def, auto_polars)?;
            let db = proj.foil_db();
            let title = format!("{} {}", plane.name, def.name);
            if let JobOutput::PlanePolar(pol) = run_job(mgr, ui, &title, JobKind::PlanePolar { plane: plane.clone(), db, def }).map_err(|e| {
                let choose = if e.contains("2D polar families of foil") { "\nchoose one with --family-ncrit, --family-ncrit-bot, --family-mach or --family-xtr" } else { "" };
                format!("{e}{choose}")
            })? {
                let text = match out.format {
                    Format::Table | Format::Xfoil => plane_polar_table(&pol),
                    Format::Csv => pol.to_csv(),
                    Format::Json => serde_json::to_string_pretty(&pol).unwrap(),
                };
                // the finished polar is stored before anything else can go wrong
                if let Some(path) = &save {
                    let mut project = match target {
                        Some(mut project) => {
                            for line in project.add_run(&proj, &plane, (*pol).clone()) {
                                note!("  {line}");
                            }
                            project
                        }
                        None => {
                            if proj.planes.iter().all(|p| p.name != plane.name) {
                                proj.planes.push(plane);
                            }
                            proj.add_plane_polar((*pol).clone());
                            proj
                        }
                    };
                    if project.name.is_empty() {
                        project.name = "cli".into();
                    }
                    project.save(path)?;
                    note!("  saved {}", path.display());
                }
                write_out(&out, &text, &[&plane_in, &save])?;
                if let Some(input) = input {
                    use foiley_aero3d::stability::forced_response;
                    let s = pol.points.iter().find_map(|o| o.stability.as_ref()).ok_or("no point of the polar has a stability result, so there is no response to compute")?;
                    if s.control.is_none_or(|c| c.iter().all(|v| v.abs() < 1e-12)) {
                        return Err("the --gain controls have no effect on this plane, so there is no response to compute".into());
                    }
                    let dt = (response_time / 2000.0).max(1e-4);
                    let rl = forced_response(&s.a_long, &s.b_long, input, response_amp, response_time, dt);
                    let rt = forced_response(&s.a_lat, &s.b_lat, input, response_amp, response_time, dt);
                    let mut csv = String::from("t,u_mps,w_mps,q_degps,theta_deg,v_mps,p_degps,r_degps,phi_deg,input\n");
                    let r2d = 180.0 / std::f64::consts::PI;
                    for ((t, a), (_, b)) in rl.iter().zip(&rt) {
                        let _ = writeln!(csv, "{t:.4},{:.5},{:.5},{:.5},{:.5},{:.5},{:.5},{:.5},{:.5},{:.4}", a[0], a[1], a[2] * r2d, a[3] * r2d, b[0], b[1] * r2d, b[2] * r2d, b[3] * r2d, response_amp * input.value(*t));
                    }
                    emit_text(&response_out, &csv, &[&plane_in, &save, &out.out])?;
                }
                if let Some(sp) = &strips {
                    publish(sp, strips_csv(&pol).as_bytes(), &[&plane_in, &save, &out.out, &response_out])?;
                }
            }
        }
    }
    Ok(())
}

/// "step", "pulse:SECONDS", "doublet:SECONDS" or "sine:HZ".
fn parse_response(spec: &str) -> Result<ControlInput, String> {
    let (kind, arg) = spec.split_once(':').unwrap_or((spec, "0.5"));
    let value: f64 = arg.parse().ok().filter(|v: &f64| v.is_finite() && *v > 0.0).ok_or_else(|| format!("--response: '{arg}' is not a positive number"))?;
    match kind {
        "step" => Ok(ControlInput::Step),
        "pulse" => Ok(ControlInput::Pulse { duration: value }),
        "doublet" => Ok(ControlInput::Doublet { duration: value }),
        "sine" => Ok(ControlInput::Sine { hz: value }),
        _ => Err("--response must be step, pulse:SECONDS, doublet:SECONDS or sine:HZ".into()),
    }
}
