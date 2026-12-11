use foiley_foil2d::xfoil::{XFoil, DTOR};
use std::time::Instant;
fn main() {
    let mut xf = XFoil::new();
    xf.naca(2412);
    xf.lvisc = true; xf.reinf1 = 3e5; let mut r = 0.0; xf.mrcl(1.0, &mut r);
    xf.alfa = 4.0 * DTOR; xf.lalfa = true;
    xf.specal();
    xf.viscal(3);
    xf.setbl();
    let base = xf.clone();
    {
        let mut a = base.clone(); blsolv_ref(&mut a);
        let mut b = base.clone(); b.blsolv();
        let mut nd = 0; let mut mx: f64 = 0.0;
        for iv in 1..=base.nsys { for k in 0..3 { for j in 0..2 {
            let (x, y) = (a.vdel[iv][k][j], b.vdel[iv][k][j]);
            if x.to_bits() != y.to_bits() { nd += 1; mx = mx.max((x-y).abs()/(x.abs()+1e-300)); }
        }}}
        println!("bitwise mismatches: {} / {}  max rel diff {:e}", nd, base.nsys*6, mx);
    }
    let reps = 300;
    for (name, which) in [("ref", 0), ("blocked", 1), ("blocked-1thread", 2)] {
        let mut best = 1e9;
        let mut out = None;
        for _ in 0..reps {
            let mut x = base.clone();
            let t = Instant::now();
            match which {
                0 => blsolv_ref(&mut x),
                1 => x.blsolv(),
                _ => { let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap(); pool.install(|| x.blsolv()); }
            }
            let e = t.elapsed().as_secs_f64();
            if e < best { best = e; }
            out = Some(x.vdel.clone());
        }
        let v = out.unwrap();
        println!("{:16} {:8.1} us   vdel[1]={:?}", name, best * 1e6, v[1][0]);
    }
    // timing of setbl
    let mut best = 1e9;
    for _ in 0..50 { let mut x = base.clone(); let t = Instant::now(); x.setbl(); best = f64::min(best, t.elapsed().as_secs_f64()); }
    println!("setbl {:8.1} us nsys {}", best * 1e6, base.nsys);
    let mut best = 1e9;
    for _ in 0..50 { let mut x = base.clone(); x.blsolv(); let t = Instant::now(); x.update(); best = f64::min(best, t.elapsed().as_secs_f64()); }
    println!("update {:8.1} us", best * 1e6);
}

/// Reference (unblocked) BLSOLV, a direct transcription of the Fortran.
fn blsolv_ref(xf: &mut XFoil) {
    let nsys = xf.nsys;
    let ivte1 = xf.isys[1][xf.iblte[1]];
    let n = xf.n;
    let vacc1 = xf.vaccel;
    let vacc2 = xf.vaccel * 2.0 / (xf.s[n] - xf.s[1]);
    let vacc3 = xf.vaccel * 2.0 / (xf.s[n] - xf.s[1]);
    let ldm = xf.ldm;
    let vm = &mut xf.vm;
    let va = &mut xf.va;
    let vb = &xf.vb;
    let vdel = &mut xf.vdel;
    let idx = |k: usize, l: usize, iv: usize| (iv * 3 + k) * ldm + l;
    let ivz = xf.isys[2][xf.iblte[2] + 1];

    for iv in 1..=nsys {
        let ivp = iv + 1;
        // normalize first row
        let pivot = 1.0 / va[iv][0][0];
        va[iv][0][1] *= pivot;
        for l in iv..=nsys {
            vm[idx(0, l, iv)] *= pivot;
        }
        vdel[iv][0][0] *= pivot;
        vdel[iv][0][1] *= pivot;
        // eliminate lower first column in VA block
        for k in 1..3 {
            let vtmp = va[iv][k][0];
            va[iv][k][1] -= vtmp * va[iv][0][1];
            let (r0, rk) = (idx(0, 0, iv), idx(k, 0, iv));
            for l in iv..=nsys {
                vm[rk + l] -= vtmp * vm[r0 + l];
            }
            vdel[iv][k][0] -= vtmp * vdel[iv][0][0];
            vdel[iv][k][1] -= vtmp * vdel[iv][0][1];
        }
        // normalize second row
        let pivot = 1.0 / va[iv][1][1];
        for l in iv..=nsys {
            vm[idx(1, l, iv)] *= pivot;
        }
        vdel[iv][1][0] *= pivot;
        vdel[iv][1][1] *= pivot;
        // eliminate lower second column
        let vtmp = va[iv][2][1];
        {
            let (r1, r2) = (idx(1, 0, iv), idx(2, 0, iv));
            for l in iv..=nsys {
                vm[r2 + l] -= vtmp * vm[r1 + l];
            }
        }
        vdel[iv][2][0] -= vtmp * vdel[iv][1][0];
        vdel[iv][2][1] -= vtmp * vdel[iv][1][1];
        // normalize third row
        let pivot = 1.0 / vm[idx(2, iv, iv)];
        for l in ivp..=nsys {
            vm[idx(2, l, iv)] *= pivot;
        }
        vdel[iv][2][0] *= pivot;
        vdel[iv][2][1] *= pivot;
        // eliminate upper third column
        let vtmp1 = vm[idx(0, iv, iv)];
        let vtmp2 = vm[idx(1, iv, iv)];
        {
            let (r0, r1, r2) = (idx(0, 0, iv), idx(1, 0, iv), idx(2, 0, iv));
            for l in ivp..=nsys {
                let v3 = vm[r2 + l];
                vm[r0 + l] -= vtmp1 * v3;
                vm[r1 + l] -= vtmp2 * v3;
            }
        }
        vdel[iv][0][0] -= vtmp1 * vdel[iv][2][0];
        vdel[iv][1][0] -= vtmp2 * vdel[iv][2][0];
        vdel[iv][0][1] -= vtmp1 * vdel[iv][2][1];
        vdel[iv][1][1] -= vtmp2 * vdel[iv][2][1];
        // eliminate upper second column
        let vtmp = va[iv][0][1];
        {
            let (r0, r1) = (idx(0, 0, iv), idx(1, 0, iv));
            for l in ivp..=nsys {
                vm[r0 + l] -= vtmp * vm[r1 + l];
            }
        }
        vdel[iv][0][0] -= vtmp * vdel[iv][1][0];
        vdel[iv][0][1] -= vtmp * vdel[iv][1][1];

        if iv == nsys {
            continue;
        }

        // eliminate VB(IV+1) block
        {
            let (head, tail) = vm.split_at_mut(idx(0, 0, ivp));
            let p0 = &head[idx(0, 0, iv)..idx(0, 0, iv) + ldm];
            let p1 = &head[idx(1, 0, iv)..idx(1, 0, iv) + ldm];
            let p2 = &head[idx(2, 0, iv)..idx(2, 0, iv) + ldm];
            for k in 0..3 {
                let vtmp1 = vb[ivp][k][0];
                let vtmp2 = vb[ivp][k][1];
                let vtmp3 = tail[k * ldm + iv];
                let row = &mut tail[k * ldm..(k + 1) * ldm];
                for l in ivp..=nsys {
                    row[l] -= vtmp1 * p0[l] + vtmp2 * p1[l] + vtmp3 * p2[l];
                }
                let d0 = vdel[iv];
                vdel[ivp][k][0] -= vtmp1 * d0[0][0] + vtmp2 * d0[1][0] + vtmp3 * d0[2][0];
                vdel[ivp][k][1] -= vtmp1 * d0[0][1] + vtmp2 * d0[1][1] + vtmp3 * d0[2][1];
            }
        }

        if iv == ivte1 {
            // eliminate VZ block
            let (head, tail) = vm.split_at_mut(idx(0, 0, ivz));
            let p0 = &head[idx(0, 0, iv)..idx(0, 0, iv) + ldm];
            let p1 = &head[idx(1, 0, iv)..idx(1, 0, iv) + ldm];
            for k in 0..3 {
                let vtmp1 = xf.vz[k][0];
                let vtmp2 = xf.vz[k][1];
                let row = &mut tail[k * ldm..(k + 1) * ldm];
                for l in ivp..=nsys {
                    row[l] -= vtmp1 * p0[l] + vtmp2 * p1[l];
                }
                let d0 = vdel[iv];
                vdel[ivz][k][0] -= vtmp1 * d0[0][0] + vtmp2 * d0[1][0];
                vdel[ivz][k][1] -= vtmp1 * d0[0][1] + vtmp2 * d0[1][1];
            }
        }

        if ivp == nsys {
            continue;
        }

        // eliminate lower VM column
        let (head, tail) = vm.split_at_mut(idx(0, 0, iv + 2));
        let p2 = &head[idx(2, 0, iv)..idx(2, 0, iv) + ldm];
        let d2 = vdel[iv][2];
        let blk = 3 * ldm;
        for (kk, rows) in tail[..(nsys - iv - 1) * blk].chunks_exact_mut(blk).enumerate() {
            let kv = iv + 2 + kk;
            let vacc = [vacc1, vacc2, vacc3];
            for k in 0..3 {
                let row = &mut rows[k * ldm..(k + 1) * ldm];
                let vtmp = row[iv];
                if vtmp.abs() > vacc[k] {
                    for l in ivp..=nsys {
                        row[l] -= vtmp * p2[l];
                    }
                    vdel[kv][k][0] -= vtmp * d2[0];
                    vdel[kv][k][1] -= vtmp * d2[1];
                }
            }
        }
    }

    // back substitution
    for iv in (2..=nsys).rev() {
        let vtmp = vdel[iv][2][0];
        for kv in (1..iv).rev() {
            vdel[kv][0][0] -= vm[idx(0, iv, kv)] * vtmp;
            vdel[kv][1][0] -= vm[idx(1, iv, kv)] * vtmp;
            vdel[kv][2][0] -= vm[idx(2, iv, kv)] * vtmp;
        }
        let vtmp = vdel[iv][2][1];
        for kv in (1..iv).rev() {
            vdel[kv][0][1] -= vm[idx(0, iv, kv)] * vtmp;
            vdel[kv][1][1] -= vm[idx(1, iv, kv)] * vtmp;
            vdel[kv][2][1] -= vm[idx(2, iv, kv)] * vtmp;
        }
    }
}
