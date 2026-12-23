//! Import (and export) of plane definitions in the xflr5 (`<explane>`) and
//! flow5 (`<xflplane>`) XML formats.

use crate::geom::{Fuse, FuseFrame, NurbsBody, NurbsFrame, Plane, PointMass, Wing, WingKind, WingSection};
use crate::PlaneError;
use foiley_core::{Spacing, Vec3};
use quick_xml::events::Event;
use quick_xml::Reader;

#[derive(Debug, Default, Clone)]
struct Node {
    name: String,
    text: String,
    children: Vec<Node>,
}

impl Node {
    fn child(&self, n: &str) -> Option<&Node> {
        self.children.iter().find(|c| c.name == n)
    }
    fn all<'a>(&'a self, n: &'a str) -> impl Iterator<Item = &'a Node> + 'a {
        self.children.iter().filter(move |c| c.name == n)
    }
    fn txt(&self, n: &str) -> Option<&str> {
        self.child(n).map(|c| c.text.trim())
    }
    fn f(&self, n: &str) -> Option<f64> {
        self.txt(n).and_then(|t| t.parse().ok())
    }
    fn b(&self, n: &str) -> Option<bool> {
        self.txt(n).map(|t| t.eq_ignore_ascii_case("true") || t == "1")
    }
    fn v3(&self, n: &str) -> Option<Vec3> {
        let t = self.txt(n)?;
        let v: Vec<f64> = t.split(|c: char| c == ',' || c.is_whitespace()).filter(|s| !s.is_empty()).filter_map(|s| s.parse().ok()).collect();
        if v.len() >= 3 {
            Some(Vec3::new(v[0], v[1], v[2]))
        } else {
            None
        }
    }
}

fn unescape(s: &str) -> String {
    s.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", "\"").replace("&apos;", "'").replace("&amp;", "&")
}

/// The text of `&name;`: the five XML entities and character numbers
/// ("#233", "#xE9"); anything else is kept as it is written.
fn entity(name: &str) -> String {
    let c = match name {
        "amp" => Some('&'),
        "lt" => Some('<'),
        "gt" => Some('>'),
        "quot" => Some('"'),
        "apos" => Some('\''),
        _ => name
            .strip_prefix('#')
            .and_then(|n| match n.strip_prefix(['x', 'X']) {
                Some(hex) => u32::from_str_radix(hex, 16).ok(),
                None => n.parse().ok(),
            })
            .and_then(char::from_u32),
    };
    c.map_or_else(|| format!("&{name};"), String::from)
}

/// Refuse a number that cannot be read ("0,3") instead of using a default.
fn check_numbers(n: &Node) -> Result<(), PlaneError> {
    const NUMBERS: [&str; 16] = [
        "length_unit_to_meter", "meter_to_length_unit", "mass_unit_to_kg", "kg_to_mass_unit", "y_position", "chord", "xoffset", "dihedral", "twist",
        "x_number_of_panels", "y_number_of_panels", "tilt_angle", "rx_angle", "ry_angle", "volume_mass", "mass",
    ];
    let text = n.text.trim();
    if NUMBERS.contains(&n.name.as_str()) && !text.is_empty() && !text.parse::<f64>().is_ok_and(f64::is_finite) {
        return Err(PlaneError::Input(format!("<{}> holds '{text}', which is not a number", n.name)));
    }
    n.children.iter().try_for_each(check_numbers)
}

fn parse(text: &str) -> Result<Node, PlaneError> {
    let mut r = Reader::from_str(text);
    // text is trimmed when it is read: trimming here would eat the spaces
    // around an entity ("Wing &amp; tail")
    r.config_mut().trim_text(false);
    let mut stack: Vec<Node> = vec![Node { name: "#root".into(), ..Default::default() }];
    loop {
        match r.read_event() {
            Ok(Event::Start(e)) => stack.push(Node { name: e.name().as_ref().to_lowercase(), ..Default::default() }),
            Ok(Event::Empty(e)) => {
                let n = Node { name: e.name().as_ref().to_lowercase(), ..Default::default() };
                stack.last_mut().unwrap().children.push(n);
            }
            Ok(Event::Text(t)) => {
                let s = unescape(&t.into_inner());
                if let Some(top) = stack.last_mut() {
                    top.text.push_str(&s);
                }
            }
            Ok(Event::CData(t)) => {
                if let Some(top) = stack.last_mut() {
                    top.text.push_str(&t.into_inner());
                }
            }
            Ok(Event::GeneralRef(g)) => {
                let s = entity(&g.into_inner());
                if let Some(top) = stack.last_mut() {
                    top.text.push_str(&s);
                }
            }
            Ok(Event::End(_)) => {
                let n = stack.pop().unwrap();
                match stack.last_mut() {
                    Some(p) => p.children.push(n),
                    None => return Err(PlaneError::Input("unbalanced XML".into())),
                }
            }
            Ok(Event::Eof) => break,
            Err(e) => return Err(PlaneError::Input(format!("XML error at byte {}: {e}", r.error_position()))),
            _ => {}
        }
    }
    stack.pop().ok_or_else(|| PlaneError::Input("empty XML".into()))
}

fn dist(s: &str) -> Spacing {
    match s.trim().to_uppercase().as_str() {
        "COSINE" => Spacing::Cosine,
        "SINE" | "EXP" => Spacing::MinusSine,
        "INVERSESINE" | "INV_SINE" | "INV_EXP" => Spacing::Sine,
        "TANH" | "INV_SINH" => Spacing::Tanh,
        _ => Spacing::Uniform,
    }
}

fn dist_name(s: Spacing) -> &'static str {
    match s {
        Spacing::Uniform => "UNIFORM",
        Spacing::Cosine => "COSINE",
        Spacing::Sine => "INVERSESINE",
        Spacing::MinusSine => "SINE",
        Spacing::Tanh => "TANH",
    }
}

/// Extract the starboard arc of a full symmetric flat-panel station. Insert
/// the centreline intersections when a facet spans the symmetry plane.
fn flat_half_section(points: &[Vec3]) -> Result<Vec<Vec3>, PlaneError> {
    // The internal framed-body representation mirrors one side. Refuse to
    // silently discard asymmetric geometry.
    let tolerance = 1e-9 * points.iter().map(|p| p.y.abs()).fold(0.0, f64::max);
    for p in points {
        if !points.iter().any(|q| (p.y + q.y).abs() <= tolerance && (p.z - q.z).abs() <= tolerance) {
            return Err(PlaneError::Geometry("asymmetric full fuselage section needs a triangulated body".into()));
        }
    }
    let start = points.iter().position(|p| p.y < 0.0).unwrap();
    let mut arc = Vec::new();
    for i in 0..points.len() {
        let a = points[(start + i) % points.len()];
        let b = points[(start + i + 1) % points.len()];
        if a.y >= 0.0 {
            arc.push(a);
        }
        if (a.y < 0.0 && b.y > 0.0) || (a.y > 0.0 && b.y < 0.0) {
            arc.push(Vec3::new(a.x, 0.0, a.lerp(b, -a.y / (b.y - a.y)).z));
        }
    }
    arc.dedup();
    if arc.len() < 2 || arc[0].y != 0.0 || arc.last().unwrap().y != 0.0 {
        return Err(PlaneError::Geometry("invalid full fuselage section at symmetry plane".into()));
    }
    if arc[0].z < arc.last().unwrap().z {
        arc.reverse();
    }
    Ok(arc)
}

fn point_masses(n: &Node, lf: f64, mf: f64) -> Vec<PointMass> {
    n.all("point_mass")
        .map(|p| PointMass { tag: p.txt("tag").unwrap_or("").to_string(), mass: p.f("mass").unwrap_or(0.0) * mf, position: p.v3("coordinates").unwrap_or_default() * lf })
        .collect()
}

/// Read a plane from xflr5 / flow5 XML text.
pub fn read_plane(text: &str) -> Result<Plane, PlaneError> {
    read_plane_notes(text).map(|r| r.0)
}

/// [`read_plane`], and a line for each thing that was approximated or that
/// the program the file comes from treats differently.
pub fn read_plane_notes(text: &str) -> Result<(Plane, Vec<String>), PlaneError> {
    let mut notes = Vec::new();
    let root = parse(text)?;
    check_numbers(&root)?;
    let top = root.children.iter().find(|c| c.name == "explane" || c.name == "xflplane").ok_or_else(|| PlaneError::Input("not an xflr5 <explane> or flow5 <xflplane> file".into()))?;
    let flow5 = top.name == "xflplane";
    let (mut lf, mut mf) = (1.0, 1.0);
    if let Some(u) = top.child("units") {
        if let Some(v) = u.f("length_unit_to_meter") {
            lf = v;
        }
        // flow5 7.50 and later: metres per unit, in spite of the name
        if let Some(v) = u.f("meter_to_length_unit") {
            lf = v;
        }
        if let Some(v) = u.f("mass_unit_to_kg") {
            mf = v;
        }
        if let Some(v) = u.f("kg_to_mass_unit") {
            mf = v;
        }
    }
    if !(lf > 0.0 && mf > 0.0) {
        return Err(PlaneError::Input("the unit factors must be positive".into()));
    }
    // a wing file holds the wings without a <Plane> around them
    let wing_file = top.child("plane").is_none() && top.child("wing").is_some();
    let p = if wing_file { top } else { top.child("plane").ok_or_else(|| PlaneError::Input("missing <Plane>".into()))? };
    let mut plane = Plane { name: p.txt("name").unwrap_or("Imported plane").to_string(), description: p.txt("description").unwrap_or("").to_string(), wings: vec![], fuses: vec![], point_masses: vec![] };
    if wing_file {
        plane.name = top.child("wing").and_then(|w| w.txt("name")).unwrap_or("Imported wing").to_string();
        notes.push("a wing file: imported as a plane with this wing only".into());
    }
    if let Some(i) = p.child("inertia") {
        plane.point_masses = point_masses(i, lf, mf);
    }
    for w in p.all("wing") {
        let kind = match w.txt("type").unwrap_or("").to_uppercase().as_str() {
            "MAINWING" => WingKind::Main,
            "ELEVATOR" => WingKind::Elevator,
            "FIN" => WingKind::Fin,
            _ => WingKind::Other,
        };
        let mut secs = Vec::new();
        if let Some(ss) = w.child("sections") {
            for s in ss.all("section") {
                let fl = s.txt("left_side_foilname").or(s.txt("left_side_foil_file")).unwrap_or("").trim_end_matches(".dat").to_string();
                let fr = s.txt("right_side_foilname").or(s.txt("right_side_foil_file")).unwrap_or("").trim_end_matches(".dat").to_string();
                secs.push(WingSection {
                    y: s.f("y_position").unwrap_or(0.0) * lf,
                    chord: s.f("chord").unwrap_or(0.1) * lf,
                    offset: s.f("xoffset").unwrap_or(0.0) * lf,
                    dihedral: s.f("dihedral").unwrap_or(0.0),
                    twist: s.f("twist").unwrap_or(0.0),
                    foil_left: fl.clone(),
                    foil_right: if fr.is_empty() { fl } else { fr },
                    nx: s.f("x_number_of_panels").unwrap_or(7.0) as usize,
                    ny: s.f("y_number_of_panels").unwrap_or(7.0) as usize,
                    xdist: dist(s.txt("x_panel_distribution").unwrap_or("COSINE")),
                    ydist: dist(s.txt("y_panel_distribution").unwrap_or("UNIFORM")),
                });
            }
        }
        let mut wing = Wing::new(w.txt("name").unwrap_or("wing"), kind, secs);
        wing.position = w.v3("position").unwrap_or_default() * lf;
        wing.symmetric = w.b("symetric").or(w.b("symmetric")).unwrap_or(true);
        if flow5 {
            wing.two_sided = w.b("two_sided").unwrap_or(true);
            wing.close_inner = w.b("closed_inner_side").unwrap_or(false);
            wing.rx = w.f("rx_angle").unwrap_or(0.0);
            wing.ry = w.f("ry_angle").unwrap_or(0.0);
            if !wing.two_sided {
                wing.make_left_half();
            }
        }
        if let Some(i) = w.child("inertia") {
            // <Volume_Mass> is in kg whatever the unit, <Mass> (flow5) is not
            wing.mass = i.f("volume_mass").or(i.f("mass").map(|m| m * mf)).unwrap_or(0.0);
            wing.point_masses = point_masses(i, lf, mf);
        }
        let fin = !flow5 && w.b("isfin").unwrap_or(kind == WingKind::Fin);
        if !flow5 {
            wing.ry = w.f("tilt_angle").unwrap_or(0.0);
        }
        if fin {
            let layout = match (w.b("isdoublefin").unwrap_or(false), w.b("issymfin").unwrap_or(false)) {
                (_, true) => XflrFin::Symmetric,
                (true, false) => XflrFin::Double,
                _ => XflrFin::Single,
            };
            if layout != XflrFin::Double && wing.position.y != 0.0 {
                notes.push(format!("'{}' is kept at y = {} m; xflr5 itself puts it at y = 0", wing.name, wing.position.y));
            }
            plane.wings.extend(xflr5_fin(wing, layout));
        } else {
            if !flow5 && wing.position.y != 0.0 {
                notes.push(format!("'{}' is kept at y = {} m; xflr5 itself puts it at y = 0", wing.name, wing.position.y));
            }
            plane.wings.push(wing);
        }
    }
    for b in p.all("body") {
        let frames_parent = b.child("nurbs").unwrap_or(b);
        let body_pos = b.v3("position").unwrap_or_default() * lf;
        if let Some(i) = b.child("inertia") {
            plane.point_masses.extend(point_masses(i, lf, mf).into_iter().map(|m| PointMass { position: m.position + body_pos, ..m }));
        }
        let flat = b.txt("type").map(|t| t.to_uppercase().contains("FLAT")).unwrap_or(false);
        let mut full_section_points = None;
        let mut nframes: Vec<NurbsFrame> = Vec::new();
        for f in frames_parent.all("frame") {
            let pos = f.v3("position").unwrap_or_default() * lf;
            let pts: Vec<Vec3> = f
                .all("point")
                .filter_map(|n| {
                    let v: Vec<f64> = n.text.split(|c: char| c == ',' || c.is_whitespace()).filter(|s| !s.is_empty()).filter_map(|s| s.parse().ok()).collect();
                    (v.len() >= 3).then(|| Vec3::new(v[0], v[1], v[2]) * lf)
                })
                .collect();
            if pts.len() < 2 {
                continue;
            }
            // points carry their own x in flow5; xflr5 points may omit it: use the frame x
            let fx = if pts.iter().all(|p| p.x == 0.0) { pos.x } else { pts[0].x };
            let pts = if flat && pts.iter().any(|p| p.y > 0.0) && pts.iter().any(|p| p.y < 0.0) {
                let arc = flat_half_section(&pts)?;
                if full_section_points.is_some_and(|count| count != arc.len()) {
                    return Err(PlaneError::Geometry("full fuselage sections have different facet counts".into()));
                }
                full_section_points = Some(arc.len());
                arc
            } else {
                pts
            };
            let pts = pts.into_iter().map(|p| Vec3::new(fx, p.y.abs(), p.z)).collect();
            nframes.push(NurbsFrame { x: fx, points: pts });
        }
        nframes.sort_by(|a, b| a.x.total_cmp(&b.x));
        if nframes.len() >= 2 {
            if let Some(count) = full_section_points {
                for frame in &mut nframes {
                    if frame.points.iter().all(|p| *p == frame.points[0]) {
                        frame.points.resize(count, frame.points[0]);
                    } else if frame.points.len() != count {
                        return Err(PlaneError::Geometry("incompatible full and half fuselage sections".into()));
                    }
                }
            }
            // equal point counts are required for the tensor-product surface
            let np = nframes.iter().map(|f| f.points.len()).min().unwrap_or(0);
            if nframes.iter().any(|f| f.points.len() != np) {
                notes.push(format!("fuselage '{}': its frames have different point counts; all are cut to {np} points", b.txt("name").unwrap_or("Fuselage")));
            }
            for f in &mut nframes {
                f.points.truncate(np);
            }
            let frames: Vec<FuseFrame> = nframes
                .iter()
                .map(|f| {
                    let hw = f.points.iter().map(|p| p.y.abs()).fold(0.0, f64::max);
                    let zmax = f.points.iter().map(|p| p.z).fold(f64::MIN, f64::max);
                    let zmin = f.points.iter().map(|p| p.z).fold(f64::MAX, f64::min);
                    FuseFrame { x: f.x, z: 0.5 * (zmax + zmin), half_width: hw, half_height: 0.5 * (zmax - zmin) }
                })
                .collect();
            let du = b.f("x_degree").or(frames_parent.f("u_degree")).unwrap_or(3.0) as usize;
            let dv = b.f("hoop_degree").or(frames_parent.f("v_degree")).unwrap_or(3.0) as usize;
            let nurbs = NurbsBody { frames: nframes, degree_u: if flat { 1 } else { du }, degree_v: if flat { 1 } else { dv } };
            plane.fuses.push(Fuse {
                name: b.txt("name").unwrap_or("Fuselage").to_string(),
                position: body_pos,
                frames,
                exponent: 2.0,
                nx: b.f("x_panels").unwrap_or(19.0) as usize,
                nh: (b.f("hoop_panels").unwrap_or(11.0) as usize).max(4),
                // in kg whatever the unit
                mass: b.child("inertia").and_then(|i| i.f("volume_mass")).unwrap_or(0.0),
                nurbs: Some(nurbs),
                triangles: vec![],
            });
        }
    }
    plane.validate().map_err(PlaneError::Geometry)?;
    Ok((plane, notes))
}

/// How xflr5 lays out a fin.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum XflrFin {
    Single,
    /// two fins at -y and +y
    Double,
    /// above and below the plane's centreline
    Symmetric,
}

/// The wings of an xflr5 fin.  xflr5 turns the left half of the wing up (-90
/// degrees about x) and then turns it about z by the tilt angle; the right
/// fin of a pair is the right half, turned the other way, and the pair shares
/// the mass.  `fin.ry` holds the tilt angle.
pub fn xflr5_fin(mut fin: Wing, layout: XflrFin) -> Vec<Wing> {
    fin.close_inner = true;
    fin.rx = -90.0;
    if layout == XflrFin::Symmetric {
        // both halves, tilted about y like any wing
        fin.two_sided = true;
        return vec![fin];
    }
    fin.two_sided = false;
    let right = Wing { rx: 90.0, rz: -fin.ry, ry: 0.0, ..fin.clone() };
    fin.make_left_half();
    if layout == XflrFin::Single {
        return vec![fin];
    }
    let y = fin.position.y;
    [(fin, "left", -y), (right, "right", y)]
        .into_iter()
        .map(|(mut w, side, y)| {
            w.name = format!("{} ({side})", w.name);
            w.position.y = y;
            w.mass *= 0.5;
            w.point_masses.iter_mut().for_each(|m| m.mass *= 0.5);
            w
        })
        .collect()
}

/// The xflr5 double fin that `left` and `right` are, as [`xflr5_fin`] builds
/// them; its tilt angle is in `rz`.
fn as_double_fin(left: &Wing, right: &Wing) -> Option<Wing> {
    let mut fin = right.clone();
    fin.name = right.name.strip_suffix(" (right)")?.to_string();
    fin.mass *= 2.0;
    fin.point_masses.iter_mut().for_each(|m| m.mass *= 2.0);
    fin.ry = -right.rz;
    fin.rz = 0.0;
    let pair = xflr5_fin(fin.clone(), XflrFin::Double);
    (pair[0] == *left && pair[1] == *right).then_some(Wing { rz: fin.ry, ry: 0.0, ..fin })
}

/// Whether a foil's name says it has no camber ("NACA 0009").
fn uncambered(name: &str) -> bool {
    use foiley_foil2d::gen::naca;
    naca::strip_naca_prefix(name).and_then(|c| naca::parse(c).ok()).is_some_and(|s| s.mean_line(&[0.2, 0.4, 0.7]).iter().all(|m| m.0 == 0.0))
}

/// Write a plane in the xflr5 `<explane>` format (SI units).
pub fn write_plane(p: &Plane) -> String {
    write_plane_notes(p).0
}

/// [`write_plane`], and a line for each thing the format cannot hold.
pub fn write_plane_notes(p: &Plane) -> (String, Vec<String>) {
    let mut notes = Vec::new();
    let mut s = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<!DOCTYPE explane>\n<explane version=\"1.0\">\n    <Units>\n        <length_unit_to_meter>1</length_unit_to_meter>\n        <mass_unit_to_kg>1</mass_unit_to_kg>\n    </Units>\n    <Plane>\n");
    let esc = |t: &str| t.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;");
    s.push_str(&format!("        <Name>{}</Name>\n        <Description>{}</Description>\n        <Inertia>\n", esc(&p.name), esc(&p.description)));
    for m in &p.point_masses {
        s.push_str(&format!("            <Point_Mass><Tag>{}</Tag><Mass>{}</Mass><coordinates>{},{},{}</coordinates></Point_Mass>\n", esc(&m.tag), m.mass, m.position.x, m.position.y, m.position.z));
    }
    let bodies: Vec<_> = p.fuses.iter().map(|f| (f, f.nurbs.clone().or_else(|| f.to_nurbs()))).collect();
    for (f, _) in bodies.iter().filter(|(_, n)| n.is_none()) {
        let mut note = format!("fuselage '{}' is not in the file: it is a triangle surface (STL, STEP), which the format cannot hold", f.name);
        if f.mass > 0.0 {
            let c = f.skin_centroid();
            s.push_str(&format!("            <Point_Mass><Tag>{}</Tag><Mass>{}</Mass><coordinates>{},{},{}</coordinates></Point_Mass>\n", esc(&f.name), f.mass, c.x, c.y, c.z));
            note.push_str(&format!("; its {} kg are written as a point mass", f.mass));
        }
        notes.push(note);
    }
    s.push_str("        </Inertia>\n");
    s.push_str(&format!("        <has_body>{}</has_body>\n", bodies.iter().any(|(_, n)| n.is_some())));
    let mut wings = p.wings.iter().peekable();
    while let Some(w) = wings.next() {
        let pair = wings.peek().and_then(|right| as_double_fin(w, right));
        if pair.is_some() {
            wings.next();
        }
        let double = pair.is_some();
        let w = pair.as_ref().unwrap_or(w);
        let ty = match w.kind {
            WingKind::Main => "MAINWING",
            WingKind::Elevator => "ELEVATOR",
            WingKind::Fin => "FIN",
            WingKind::Other => "SECONDWING",
        };
        let is_fin = w.rx.abs() > 45.0;
        let lost = |angle: f64| angle.abs() > 1e-9;
        // xflr5 knows wings with both halves and vertical fins
        let roll = if is_fin { w.rx.abs() - 90.0 } else { w.rx };
        if lost(roll) {
            notes.push(format!("'{}': its roll of {} deg about x is written as {}", w.name, w.rx, if is_fin { "a vertical fin" } else { "no roll" }));
        }
        if !w.two_sided && !is_fin {
            notes.push(format!("'{}' has one side only; the format always builds both", w.name));
        }
        if w.position.y != 0.0 && !double {
            notes.push(format!("'{}': xflr5 ignores its y position of {} m", w.name, w.position.y));
        }
        // A fin pointing up is the left half turned by -90 deg.  A right half
        // turned by +90 is its mirror image: twist and tilt change sign.
        let single_fin = is_fin && !w.two_sided && !double;
        let up = if w.left_half { w.rx < 0.0 } else { w.rx > 0.0 };
        if single_fin && !up {
            notes.push(format!("'{}' points down; the format turns it up", w.name));
        }
        let mirrored = single_fin && !w.left_half;
        if mirrored && w.sections.iter().any(|x| !uncambered(&x.foil_right)) {
            notes.push(format!("'{}': the format mirrors its foils; a cambered foil would face the other side", w.name));
        }
        let (tilt, dropped) = if single_fin || double { (w.rz, w.ry) } else { (w.ry, w.rz) };
        if lost(dropped) {
            notes.push(format!("'{}': its {} of {dropped} deg is not in the file", w.name, if single_fin { "tilt about y" } else { "turn about z" }));
        }
        let twist_sign = if mirrored { -1.0 } else { 1.0 };
        s.push_str(&format!(
            "        <wing>\n            <Name>{}</Name>\n            <Type>{ty}</Type>\n            <Position>{},{},{}</Position>\n            <Tilt_angle>{}</Tilt_angle>\n            <Symetric>{}</Symetric>\n            <isFin>{is_fin}</isFin>\n            <isDoubleFin>{double}</isDoubleFin>\n            <isSymFin>{}</isSymFin>\n            <Inertia>\n                <Volume_Mass>{}</Volume_Mass>\n",
            esc(&w.name), w.position.x, w.position.y, w.position.z, tilt, w.symmetric, is_fin && w.two_sided, w.mass
        ));
        for m in &w.point_masses {
            s.push_str(&format!("                <Point_Mass><Tag>{}</Tag><Mass>{}</Mass><coordinates>{},{},{}</coordinates></Point_Mass>\n", esc(&m.tag), m.mass, m.position.x, m.position.y, m.position.z));
        }
        s.push_str("            </Inertia>\n            <Sections>\n");
        for sec in &w.sections {
            s.push_str(&format!(
                "                <Section>\n                    <y_position>{}</y_position>\n                    <Chord>{}</Chord>\n                    <xOffset>{}</xOffset>\n                    <Dihedral>{}</Dihedral>\n                    <Twist>{}</Twist>\n                    <x_number_of_panels>{}</x_number_of_panels>\n                    <x_panel_distribution>{}</x_panel_distribution>\n                    <y_number_of_panels>{}</y_number_of_panels>\n                    <y_panel_distribution>{}</y_panel_distribution>\n                    <Left_Side_FoilName>{}</Left_Side_FoilName>\n                    <Right_Side_FoilName>{}</Right_Side_FoilName>\n                </Section>\n",
                sec.y, sec.chord, sec.offset, sec.dihedral, twist_sign * sec.twist, sec.nx, dist_name(sec.xdist), sec.ny, dist_name(sec.ydist), esc(if mirrored { &sec.foil_right } else { &sec.foil_left }), esc(&sec.foil_right)
            ));
        }
        s.push_str("            </Sections>\n        </wing>\n");
    }
    for (f, n) in &bodies {
        let Some(n) = n else { continue };
        s.push_str(&format!(
            "        <body>\n            <Name>{}</Name>\n            <Type>NURBS</Type>\n            <Position>{},{},{}</Position>\n            <x_degree>{}</x_degree>\n            <hoop_degree>{}</hoop_degree>\n            <x_panels>{}</x_panels>\n            <hoop_panels>{}</hoop_panels>\n            <Inertia>\n                <Volume_Mass>{}</Volume_Mass>\n            </Inertia>\n",
            esc(&f.name), f.position.x, f.position.y, f.position.z, n.degree_u, n.degree_v, f.nx, f.nh, f.mass
        ));
        for fr in &n.frames {
            s.push_str(&format!("            <frame>\n                <Position>{},0,0</Position>\n", fr.x));
            for pt in &fr.points {
                s.push_str(&format!("                <point>{},{},{}</point>\n", pt.x, pt.y, pt.z));
            }
            s.push_str("            </frame>\n");
        }
        s.push_str("        </body>\n");
    }
    s.push_str("    </Plane>\n</explane>\n");
    (s, notes)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Fins, one-sided wings and units as xflr5 and flow5 write them.
    #[test]
    fn fins_units_and_masses() {
        let section = |y: f64, twist: f64| format!("<Section><y_position>{y}</y_position><Chord>0.2</Chord><Twist>{twist}</Twist><Left_Side_FoilName>L</Left_Side_FoilName><Right_Side_FoilName>R</Right_Side_FoilName></Section>");
        let sections = format!("<Sections>{}{}</Sections>", section(0.0, 0.0), section(0.3, 2.0));
        let fin = |flags: &str| format!("<wing><Name>Fin</Name><Type>FIN</Type><Position>1,0.4,0</Position><Tilt_angle>5</Tilt_angle><isFin>true</isFin>{flags}<Inertia><Volume_Mass>0.2</Volume_Mass><Point_Mass><Mass>0.1</Mass><coordinates>0,0,0</coordinates></Point_Mass></Inertia>{sections}</wing>");
        let plane = |wings: &str| format!("<explane version=\"1.0\"><Units><length_unit_to_meter>1</length_unit_to_meter><mass_unit_to_kg>0.001</mass_unit_to_kg></Units><Plane><Name>A &amp; B &#233;</Name><wing><Name>Main</Name><Type>MAINWING</Type>{sections}</wing>{wings}</Plane></explane>");

        let (p, notes) = read_plane_notes(&plane(&fin(""))).unwrap();
        assert_eq!(p.name, "A & B \u{e9}");
        let f = &p.wings[1];
        // the left foils, the leading edge towards +y for a positive tilt; <Volume_Mass> is in kg
        assert_eq!((f.left_half, f.foil(0, true), f.rx, f.rz, f.mass), (true, "L", -90.0, 5.0, 0.2));
        assert!((f.point_masses[0].mass - 1e-4).abs() < 1e-12);
        let root = f.frames(true)[0];
        let along = root.te() - root.le();
        assert!((along.y.atan2(along.x).to_degrees() - 5.0).abs() < 1e-9, "{along:?}");
        assert!(f.frames(true)[1].le().z > 0.29);
        assert!(notes.iter().any(|n| n.contains("y = 0.4")), "{notes:?}");

        // a pair is one fin again in the file
        let (p, notes) = read_plane_notes(&plane(&fin("<isDoubleFin>true</isDoubleFin>"))).unwrap();
        assert!(notes.is_empty(), "{notes:?}");
        let (l, r) = (&p.wings[1], &p.wings[2]);
        assert_eq!((l.position.y, r.position.y, l.mass, r.mass), (-0.4, 0.4, 0.1, 0.1));
        for (a, b) in l.frames(true).iter().zip(r.frames(false)) {
            for (a, b) in [(a.le(), b.le()), (a.te(), b.te())] {
                assert!((a.x - b.x).abs() < 1e-12 && (a.y + b.y).abs() < 1e-12 && (a.z - b.z).abs() < 1e-12);
            }
        }
        let (text, notes) = write_plane_notes(&p);
        assert!(text.contains("<isDoubleFin>true</isDoubleFin>") && notes.is_empty(), "{notes:?}");
        assert_eq!(read_plane(&text).unwrap().wings, p.wings);

        // flow5: one-sided wings are left halves, turned by the last angle about z; metres per unit
        let flow = format!("<xflplane><Units><meter_to_length_unit>0.001</meter_to_length_unit><kg_to_mass_unit>1</kg_to_mass_unit></Units><Plane><wing><Name>Half</Name><Type>OTHERWING</Type><Position>0,0,0</Position><Two_Sided>false</Two_Sided><Rx_angle>-90</Rx_angle><Ry_angle>3</Ry_angle>{}</wing></Plane></xflplane>", sections.replace("0.2<", "200<").replace("0.3<", "300<"));
        let p = read_plane(&flow).unwrap();
        let w = &p.wings[0];
        assert!((w.sections[1].y - 0.3).abs() < 1e-12 && (w.sections[0].chord - 0.2).abs() < 1e-12);
        assert_eq!((w.left_half, w.rx, w.ry, w.rz), (true, -90.0, 0.0, 3.0));

        // a wing file, and a number that is none
        let main = plane("");
        let wing = &main[main.find("<wing>").unwrap()..main.find("</Plane>").unwrap()];
        let (p, notes) = read_plane_notes(&format!("<explane>{wing}</explane>")).unwrap();
        assert!(p.name == "Main" && notes[0].contains("wing file"));
        assert!(read_plane(&main.replace(">0.2<", ">0,2<")).unwrap_err().to_string().contains("0,2"));
    }

    /// What the format cannot hold is said, and masses are kept.
    #[test]
    fn xml_export_says_what_is_lost() {
        let mut p = Plane::default_plane("NACA 2412", "NACA 0009");
        let mass = 1.5;
        let mut body = Fuse::default_pod();
        body.frames.clear();
        body.nurbs = None;
        body.mass = mass;
        body.name = "scan".into();
        body.triangles = vec![[Vec3::ZERO, Vec3::X, Vec3::Y], [Vec3::ZERO, Vec3::Y, Vec3::Z], [Vec3::ZERO, Vec3::Z, Vec3::X], [Vec3::X, Vec3::Z, Vec3::Y]];
        p.fuses = vec![body.clone()];
        let mut half = p.wings[0].clone();
        half.name = "strut".into();
        half.two_sided = false;
        p.wings.push(half);
        let (text, notes) = write_plane_notes(&p);
        assert!(notes.iter().any(|n| n.contains("'scan'") && n.contains("1.5 kg")) && notes.iter().any(|n| n.contains("'strut' has one side only")), "{notes:?}");
        assert!(text.contains("<has_body>false</has_body>"));
        let back = read_plane(&text).unwrap();
        let ballast = back.point_masses.iter().find(|m| m.tag == "scan").unwrap();
        assert!(ballast.mass == mass && (ballast.position - body.skin_centroid()).norm() < 1e-12);
    }

    #[test]
    fn full_flat_panel_box_preserves_sections_volume_and_surface_area() {
        let plane = Plane::default_plane("NACA 0012", "NACA 0012");
        let mut body = String::from("<body><Type>FLATPANELS</Type>");
        for (x, scale) in [(0, 0), (0, 1), (3, 1), (3, 0)] {
            body.push_str("<frame>");
            for (y, z) in [(0, 0), (1, 0), (1, 2), (-1, 2), (-1, 0)] {
                body.push_str(&format!("<point>{x},{},{}</point>", y * scale, z * scale));
            }
            body.push_str("</frame>");
        }
        body.push_str("</body></Plane>");
        let xml = write_plane(&plane).replace("</Plane>", &body);
        let decoded = read_plane(&xml).unwrap();
        let fuse = &decoded.fuses[0];
        for (nx, nh) in [(5, 5), (19, 11), (38, 22)] {
            let tris = fuse.world_triangles(nx, nh);
            let area: f64 = tris.iter().map(|[a, b, c]| (*b - *a).cross(*c - *a).norm() * 0.5).sum();
            let volume: f64 = tris.iter().map(|[a, b, c]| a.dot(b.cross(*c)) / 6.0).sum();
            assert!((area - 32.0).abs() < 1e-8, "{area}");
            assert!((volume - 12.0).abs() < 1e-8, "{volume}");
        }
    }
    #[test]
    fn roundtrip() {
        let p = Plane::default_plane("NACA 2412", "NACA 0009");
        let x = write_plane(&p);
        let q = read_plane(&x).unwrap();
        assert_eq!(q.wings.len(), 3);
        assert_eq!(q.wings[0].sections.len(), 2);
        assert!((q.wings[0].sections[1].chord - 0.19).abs() < 1e-12);
        // the fin comes back as the left half, turned up
        assert!(q.wings[2].rx == -90.0 && !q.wings[2].two_sided && q.wings[2].left_half);
        for (a, b) in p.wings[2].frames(false).iter().zip(q.wings[2].frames(true)) {
            assert!((a.le() - b.le()).norm() < 1e-12 && (a.te() - b.te()).norm() < 1e-12);
        }
        assert!((q.point_masses[0].mass - 0.6).abs() < 1e-12);
    }
}
