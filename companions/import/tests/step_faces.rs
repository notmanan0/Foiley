//! Trimmed faces of STEP bodies: holes, seams, closed splines, facets,
//! cavities and damaged files, on small files written here.
use foiley_core::Vec3;
use foiley_import::step::read_step;
use std::f64::consts::{PI, TAU};

/// Writes entities and hands out their numbers.
#[derive(Default)]
struct Step {
    text: String,
    n: usize,
}

impl Step {
    fn add(&mut self, record: String) -> usize {
        self.n += 1;
        self.text += &format!("#{}={record};\n", self.n);
        self.n
    }
    fn list(ids: &[usize]) -> String {
        format!("({})", ids.iter().map(|i| format!("#{i}")).collect::<Vec<_>>().join(","))
    }
    fn point(&mut self, p: [f64; 3]) -> usize {
        self.add(format!("CARTESIAN_POINT('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }
    fn axes(&mut self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> usize {
        let o = self.point(o);
        let z = self.add(format!("DIRECTION('',({:?},{:?},{:?}))", z[0], z[1], z[2]));
        let x = self.add(format!("DIRECTION('',({:?},{:?},{:?}))", x[0], x[1], x[2]));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn vertex(&mut self, p: [f64; 3]) -> usize {
        let p = self.point(p);
        self.add(format!("VERTEX_POINT('',#{p})"))
    }
    fn line(&mut self, p: [f64; 3], d: [f64; 3]) -> usize {
        let p = self.point(p);
        let d = self.add(format!("DIRECTION('',({:?},{:?},{:?}))", d[0], d[1], d[2]));
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        self.add(format!("LINE('',#{p},#{v})"))
    }
    fn edge(&mut self, a: usize, b: usize, curve: usize) -> usize {
        self.add(format!("EDGE_CURVE('',#{a},#{b},#{curve},.T.)"))
    }
    /// A bound along `edges` (each with its direction).
    fn bound(&mut self, kind: &str, edges: &[(usize, bool)]) -> usize {
        let oriented: Vec<usize> = edges.iter().map(|&(e, fwd)| self.add(format!("ORIENTED_EDGE('',*,*,#{e},{})", if fwd { ".T." } else { ".F." }))).collect();
        let l = self.add(format!("EDGE_LOOP('',{})", Self::list(&oriented)));
        self.add(format!("{kind}('',#{l},.T.)"))
    }
    fn face(&mut self, surface: usize, bounds: &[usize]) -> usize {
        self.add(format!("ADVANCED_FACE('',{},#{surface},.T.)", Self::list(bounds)))
    }
    fn shell(&mut self, faces: &[usize]) -> usize {
        self.add(format!("CLOSED_SHELL('',{})", Self::list(faces)))
    }
    fn file(&self) -> String {
        format!("ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n", self.text)
    }
    /// (area, signed volume, notes) of the triangles.
    fn measure(&self) -> (f64, f64, String) {
        let (t, notes) = read_step(&self.file(), 3).unwrap();
        let area = t.iter().map(|t| 0.5 * (t[1] - t[0]).cross(t[2] - t[0]).norm()).sum();
        let volume = t.iter().map(|t: &[Vec3; 3]| t[0].dot(t[1].cross(t[2])) / 6.0).sum();
        (area, volume, notes.join("; "))
    }
}

fn near(got: f64, want: f64, tol: f64, what: &str) {
    assert!((got - want).abs() <= tol * want.abs(), "{what}: {got} instead of {want}");
}

/// A cylinder of radius 1 and height 4 with a round hole at the angle `phi`,
/// with or without an edge along its seam.
fn drilled_cylinder(phi: f64, seam: bool) -> Step {
    let mut s = Step::default();
    let mut circle = |z: f64| {
        let v = s.vertex([1.0, 0.0, z]);
        let ax = s.axes([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let c = s.add(format!("CIRCLE('',#{ax},1.)"));
        (v, s.edge(v, v, c))
    };
    let ((v0, bottom), (v1, top)) = (circle(0.0), circle(4.0));
    // clockwise seen from outside
    let at = |t: f64| {
        let a = phi - 0.4 * t.cos();
        [a.cos(), a.sin(), 2.0 + 0.6 * t.sin()]
    };
    let n = 60;
    let pts: Vec<usize> = (0..=n).map(|k| s.point(at(TAU * (k % n) as f64 / n as f64))).collect();
    let c = s.add(format!("POLYLINE('',{})", Step::list(&pts)));
    let v = s.vertex(at(0.0));
    let rim = s.edge(v, v, c);
    let hole = s.bound("FACE_BOUND", &[(rim, true)]);
    let mut bounds = if seam {
        let l = s.line([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let e = s.edge(v0, v1, l);
        vec![s.bound("FACE_OUTER_BOUND", &[(bottom, true), (e, true), (top, false), (e, false)])]
    } else {
        vec![s.bound("FACE_BOUND", &[(bottom, true)]), s.bound("FACE_BOUND", &[(top, false)])]
    };
    bounds.push(hole);
    let ax = s.axes([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = s.add(format!("CYLINDRICAL_SURFACE('',#{ax},1.)"));
    let f = s.face(surface, &bounds);
    s.shell(&[f]);
    s
}

/// Wherever a hole lies round a body, it is cut out of it.
#[test]
fn holes_round_a_cylinder() {
    let want = 8.0 * PI - PI * 0.4 * 0.6;
    for k in 0..12 {
        let phi = TAU * k as f64 / 12.0;
        for seam in [false, true] {
            // a real seam edge would be cut by a hole across it
            if seam && k == 0 {
                continue;
            }
            near(drilled_cylinder(phi, seam).measure().0, want, 0.01, &format!("hole at {k} x 30 deg, seam {seam}"));
        }
    }
}

/// A ball with round holes in its sides: the face is what lies left of the
/// loops, not what they enclose.
#[test]
fn balls_with_side_holes() {
    let ball = |axes: &[[f64; 3]], outside: bool| {
        let mut s = Step::default();
        let (sin, cos) = 0.5f64.sin_cos();
        let bounds: Vec<usize> = axes
            .iter()
            .map(|&a| {
                let x = if a[2] == 0.0 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] };
                let ax = s.axes(a.map(|c| c * cos), a, x);
                let c = s.add(format!("CIRCLE('',#{ax},{sin:?})"));
                let v = s.vertex([0, 1, 2].map(|i| a[i] * cos + x[i] * sin));
                let e = s.edge(v, v, c);
                s.bound("FACE_BOUND", &[(e, !outside)])
            })
            .collect();
        let ax = s.axes([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let surface = s.add(format!("SPHERICAL_SURFACE('',#{ax},1.)"));
        let f = s.face(surface, &bounds);
        s.shell(&[f]);
        s.measure().0
    };
    let cap = TAU * (1.0 - 0.5f64.cos());
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]);
    near(ball(&[x], false), cap, 0.02, "the cap alone");
    near(ball(&[x], true), 4.0 * PI - cap, 0.01, "one hole");
    near(ball(&[x, x.map(|c| -c), y], true), 4.0 * PI - 3.0 * cap, 0.01, "three holes");
    near(ball(&[z, y], true), 4.0 * PI - 2.0 * cap, 0.01, "a hole at the pole and one in the side");
}

/// A square drawn as one closed spline, extruded and capped; `split`: with
/// its edges cut in two at the opposite corner, or in the middle of sides
/// (so that one of them runs across the ends of the spline).
#[test]
fn extruded_closed_splines() {
    for split in [None, Some([0.0, 2.0]), Some([1.5, 3.5])] {
        let corner = |t: f64| {
            let t = t.rem_euclid(4.0);
            [[t, 0.0], [1.0, t - 1.0], [3.0 - t, 1.0], [0.0, 4.0 - t]][t as usize]
        };
        let mut s = Step::default();
        let h = 2.0;
        let mut ring = |z: f64| {
            let pts: Vec<usize> = (0..5).map(|k| s.point([corner(k as f64)[0], corner(k as f64)[1], z])).collect();
            let c = s.add(format!("B_SPLINE_CURVE_WITH_KNOTS('',1,{},.UNSPECIFIED.,.T.,.F.,(2,1,1,1,2),(0.,1.,2.,3.,4.),.UNSPECIFIED.)", Step::list(&pts)));
            let ends = split.map_or(vec![0.0], |s| s.to_vec());
            let v: Vec<usize> = ends.iter().map(|&t| s.vertex([corner(t)[0], corner(t)[1], z])).collect();
            let edges: Vec<usize> = (0..v.len()).map(|k| s.edge(v[k], v[(k + 1) % v.len()], c)).collect();
            (c, v[0], edges)
        };
        let ((c, v0, low), (_, v1, high)) = (ring(0.0), ring(h));
        let start = corner(split.map_or(0.0, |s| s[0]));
        let l = s.line([start[0], start[1], 0.0], [0.0, 0.0, 1.0]);
        let seam = s.edge(v0, v1, l);
        let along: Vec<(usize, bool)> = low.iter().map(|&e| (e, true)).collect();
        let against = |e: &[usize]| e.iter().rev().map(|&e| (e, false)).collect::<Vec<_>>();
        let skirt = [along, vec![(seam, true)], against(&high), vec![(seam, false)]].concat();
        let up = s.add("DIRECTION('',(0.,0.,1.))".into());
        let up = s.add(format!("VECTOR('',#{up},1.)"));
        let surface = s.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{c},#{up})"));
        let side = s.bound("FACE_OUTER_BOUND", &skirt);
        let side = s.face(surface, &[side]);
        let mut cap = |z: f64, dir: f64, edges: Vec<(usize, bool)>| {
            let ax = s.axes([0.0, 0.0, z], [0.0, 0.0, dir], [1.0, 0.0, 0.0]);
            let plane = s.add(format!("PLANE('',#{ax})"));
            let b = s.bound("FACE_OUTER_BOUND", &edges);
            s.face(plane, &[b])
        };
        let faces = [side, cap(0.0, -1.0, against(&low)), cap(h, 1.0, high.iter().map(|&e| (e, true)).collect())];
        s.shell(&faces);
        let (area, volume, notes) = s.measure();
        near(area, 4.0 * h + 2.0, 5e-3, &format!("area, split {split:?} ({notes})"));
        near(volume.abs(), h, 5e-3, "volume");
    }
}

/// Faces of a box from `lo` to `hi` as polygons.
fn facets(s: &mut Step, lo: f64, hi: f64) -> usize {
    let p: Vec<usize> = (0..8).map(|k| s.point([0, 1, 2].map(|b| if k >> b & 1 == 1 { hi } else { lo }))).collect();
    let faces: Vec<usize> = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]]
        .iter()
        .map(|f| {
            let l = s.add(format!("POLY_LOOP('',{})", Step::list(&f.map(|i| p[i]))));
            let b = s.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
            s.add(format!("FACE('',(#{b}))"))
        })
        .collect();
    s.shell(&faces)
}

#[test]
fn faceted_bodies_and_cavities() {
    let mut s = Step::default();
    let shell = facets(&mut s, 0.0, 1.0);
    s.add(format!("FACETED_BREP('',#{shell})"));
    let (area, volume, _) = s.measure();
    near(area, 6.0, 1e-9, "area");
    near(volume, 1.0, 1e-9, "volume");
    // a cavity is not part of the outside
    let mut s = Step::default();
    let outer = facets(&mut s, 0.0, 1.0);
    let inner = facets(&mut s, 0.25, 0.75);
    let inner = s.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)"));
    s.add(format!("BREP_WITH_VOIDS('',#{outer},(#{inner}))"));
    let (area, volume, notes) = s.measure();
    near(area, 6.0, 1e-9, "area without the cavity");
    near(volume, 1.0, 1e-9, "volume without the cavity");
    assert!(notes.contains("1 internal cavity"), "{notes}");
}

#[test]
fn damaged_and_unusual_files() {
    let mut s = Step::default();
    facets(&mut s, 0.0, 1.0);
    let good = s.file();
    let count = |text: &str| read_step(text, 1).map(|r| r.0.len());
    let n = count(&good).unwrap();
    // edition 3: named and repeated DATA sections
    assert_eq!(count(&good.replace("DATA;", "DATA('part;1',('AP242'));")), Ok(n));
    let k = good.find("#20=").unwrap();
    assert_eq!(count(&format!("{}ENDSEC;\nDATA;\n{}", &good[..k], &good[k..])), Ok(n));
    // cut off between two records
    assert!(count(&good[..k]).unwrap_err().contains("cut off"));
    // a record is gone
    let line = good[k..].lines().next().unwrap();
    let (_, notes) = read_step(&good.replace(&format!("{line}\n"), ""), 1).unwrap();
    assert!(notes.iter().any(|x| x.contains("#20") && x.contains("damaged")), "{notes:?}");
    // hostile: endless nesting, endless knots
    let nested = good.replace("ENDSEC;\nEND", &format!("#900=X({}{});\nENDSEC;\nEND", "(".repeat(200_000), ")".repeat(200_000)));
    assert!(count(&nested).unwrap_err().contains("nested"));
    let knots = "ISO-10303-21;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#1),(#1,#1)),.UNSPECIFIED.,.F.,.F.,.F.,(2000000000,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\nENDSEC;\n";
    let start = std::time::Instant::now();
    assert!(count(knots).is_err());
    assert!(start.elapsed().as_secs() < 2);
}
