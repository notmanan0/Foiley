use crate::args::{Format, PlaneCmd};
use crate::io::{emit_text, ensure_polars, guard_paths, load_plane, parse_n, parse_range, plane_polar_table, publish, run_job, strips_csv, write_out};
use crate::progress_ui::Ui;
use foiley_aero3d::analysis::{ControlTarget, ElevatorTrim, Method, PolarKind, Range, RefDims};
use foiley_aero3d::geom::Inertia;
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
        PlaneCmd::Export { src, avl, mass, stl, thin, xml } => {
            let plane_in = Some(src.plane.clone());
            guard_paths(&[&avl, &mass, &stl, &xml], &[&plane_in])?;
            let (proj, plane) = load_plane(&src)?;
            let db = proj.foil_db();
            if let Some(p) = &avl {
                publish(p, foiley_aero3d::export::avl(&plane, &db, 0.0).as_bytes(), &[&plane_in])?;
                let dir = p.parent().unwrap_or(Path::new("."));
                for (name, text) in foiley_aero3d::export::avl_foil_files(&plane, &proj.foils) {
                    publish(&dir.join(name), text.as_bytes(), &[&plane_in, &avl, &mass, &stl, &xml])?;
                }
                eprintln!("  wrote {}", p.display());
            }
            if let Some(p) = &mass {
                publish(p, foiley_aero3d::export::avl_mass(&plane, &db).as_bytes(), &[&plane_in])?;
                eprintln!("  wrote {}", p.display());
            }
            if let Some(p) = &stl {
                publish(p, &foiley_aero3d::export::stl_mesh(&plane, &db, !thin).map_err(|e| e.to_string())?, &[&plane_in])?;
                eprintln!("  wrote {}", p.display());
            }
            if let Some(p) = &xml {
                publish(p, foiley_aero3d::xml::write_plane(&plane).as_bytes(), &[&plane_in])?;
                eprintln!("  wrote {}", p.display());
            }
        }
        PlaneCmd::ImportFuselage { src, file, units, triangles, mass, save } => {
            let (mut proj, plane) = load_plane(&src)?;
            let idx = proj.planes.iter().position(|p| p.name == plane.name).unwrap_or_else(|| {
                proj.planes.push(plane.clone());
                proj.planes.len() - 1
            });
            let scale = match units.to_lowercase().as_str() {
                "auto" => None,
                "m" => Some(1.0),
                "mm" => Some(1e-3),
                "cm" => Some(1e-2),
                "in" | "inch" => Some(0.0254),
                "ft" | "foot" => Some(0.3048),
                u => return Err(format!("unknown unit '{u}'")),
            };
            let msg = proj.import_fuselage(&file, idx, scale, triangles)?;
            if let Some(f) = proj.planes[idx].fuses.first_mut() {
                f.mass = mass;
            }
            eprintln!("  {msg}");
            proj.save(&save)?;
            eprintln!("  saved {}", save.display());
        }
        PlaneCmd::Analyze {
            src, ptype, method, free_wake, wake_nseg, wake_relax, wake_tol, response, response_amp, response_time,
            response_out, range, speed, alpha, beta, list, inviscid, altitude, water, mass, cog, ground,
            derivatives, strict_envelope, flaps, gains, elevator, reference, auto_polars, strips, save, out,
        } => {
            let plane_in = Some(src.plane.clone());
            guard_paths(&[&out.out, &response_out, &strips], &[&plane_in, &save])?;
            let (mut proj, plane) = load_plane(&src)?;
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
                    eprintln!("note: the lifting line (LLT) is retired; running viscous VLM2");
                    viscous = true;
                    Method::Vlm2
                }
                "panel" | "panels" | "3dpanel" | "tripanel" | "triangles" | "tri" => {
                    eprintln!("note: the constant-doublet panel methods are retired; running PanelP1 (linear doublets)");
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
                let [w, idx, deg] = parse_n::<3>(f, "--flap needs wing,flap,deg")?;
                def.flaps.push(((w as usize, idx as usize), deg));
            }
            for g in &gains {
                let [w, idx, deg] = parse_n::<3>(g, "--gain needs wing,flap,deg_per_unit")?;
                def.gains.push((ControlTarget::Flap { wing: w as usize, index: idx as usize }, deg));
            }
            def.name = def.auto_name();
            def.validate()?;
            ensure_polars(mgr, ui, &mut proj, &plane, &def, auto_polars)?;
            let db = proj.foil_db();
            let title = format!("{} {}", plane.name, def.name);
            if let JobOutput::PlanePolar(pol) = run_job(mgr, ui, &title, JobKind::PlanePolar { plane: plane.clone(), db, def })? {
                let text = match out.format {
                    Format::Table | Format::Xfoil => plane_polar_table(&pol),
                    Format::Csv => pol.to_csv(),
                    Format::Json => serde_json::to_string_pretty(&pol).unwrap(),
                };
                write_out(&out, &text, &[&plane_in, &save])?;
                if let Some(spec) = &response {
                    use foiley_aero3d::stability::{forced_response, ControlInput};
                    let (kind, arg) = spec.split_once(':').unwrap_or((spec.as_str(), "0.5"));
                    let a: f64 = arg.parse().map_err(|_| "bad --response argument")?;
                    let input = match kind {
                        "step" => ControlInput::Step,
                        "pulse" => ControlInput::Pulse { duration: a },
                        "doublet" => ControlInput::Doublet { duration: a },
                        "sine" => ControlInput::Sine { hz: a },
                        _ => return Err("--response must be step, pulse:T, doublet:T or sine:HZ".into()),
                    };
                    let s = pol.points.iter().find_map(|o| o.stability.as_ref()).ok_or("no stability results (use --type t7 with --gain)")?;
                    if s.control.is_none() {
                        return Err("no control derivatives: give --gain wing,flap,deg_per_unit".into());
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
                if let Some(path) = save {
                    if proj.planes.iter().all(|p| p.name != plane.name) {
                        proj.planes.push(plane);
                    }
                    proj.add_plane_polar(*pol);
                    proj.save(&path)?;
                    eprintln!("  saved {}", path.display());
                }
            }
        }
    }
    Ok(())
}
