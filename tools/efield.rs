// efield — native-precision force-field diagnostics for prod_md.
//
// Usage:
//   efield energy <native.pdb>
//   efield probe  <native.pdb>            energy along native -> decoy
//   efield refine <native.pdb> <steps> <sigma>
//   efield fold   <native.pdb> <steps> <sig_hot> <sig_cold>
//
// The engine (tools/gen_prod.rs) and this tool include the same ff.rs, so
// the physics can never drift apart.  Coordinates are integers in
// milli-Angstrom, exactly as in the emitted Coyote program, and the
// integrator mirrors md_step (kick, drift, kick) plus the Andersen
// single-bead velocity replacement.

use std::fs;

include!("ff.rs");

type X = Vec<[i64; 3]>;

fn parse_pdb(path: &str) -> (Vec<String>, X) {
    let text = fs::read_to_string(path).expect("read pdb");
    let mut names = Vec::new();
    let mut x = Vec::new();
    for line in text.lines() {
        if line.starts_with("ENDMDL") && !x.is_empty() {
            break;
        }
        if !line.starts_with("ATOM") {
            continue;
        }
        if line.get(12..16).unwrap_or("").trim() != "CA" {
            continue;
        }
        let chain = line.get(21..22).unwrap_or("");
        if !chain.is_empty() && chain != "A" {
            continue;
        }
        names.push(line.get(17..20).unwrap_or("").trim().to_string());
        let f = |a: usize, b: usize| -> f64 {
            line.get(a..b).unwrap_or("0").trim().parse().unwrap_or(0.0)
        };
        x.push([
            (f(30, 38) * 1000.0).round() as i64,
            (f(38, 46) * 1000.0).round() as i64,
            (f(46, 54) * 1000.0).round() as i64,
        ]);
    }
    (names, x)
}

fn names_ref(names: &[String]) -> Vec<&str> {
    names.iter().map(|s| s.as_str()).collect()
}

fn springs(names: &[String]) -> Vec<(usize, usize, i64, i64)> {
    let n = names.len();
    let nr = names_ref(names);
    let mut v = Vec::new();
    for i in 0..n.saturating_sub(1) {
        v.push((i, i + 1, BOND_R0SQ, BOND_DEN));
    }
    for i in 0..n.saturating_sub(2) {
        let r = i2_rest3(&names[i], &names[i + 1], &names[i + 2]);
        v.push((i, i + 2, r * r, I2_DEN));
    }
    for i in 0..n.saturating_sub(3) {
        let r = i3_rest(&nr, i);
        if r > 0 {
            v.push((i, i + 3, r * r, I3_DEN));
        }
    }
    for i in 0..n.saturating_sub(4) {
        let r = i4_rest(&nr, i);
        if r > 0 {
            v.push((i, i + 4, r * r, I4_DEN));
        }
    }
    v
}

#[derive(Default, Clone, Copy)]
struct Terms {
    bond: f64,
    i2: f64,
    i3: f64,
    i4: f64,
    core: f64,
    att: f64,
    inner: f64,
}

fn energy(names: &[String], x: &X) -> Terms {
    let n = names.len();
    let mut t = Terms::default();
    let nr = names_ref(names);
    for i in 0..n.saturating_sub(1) {
        let j = i + 1;
        let r2 = d2(x, i, j);
        t.bond += sq(r2 - BOND_R0SQ as f64) / (4.0 * BOND_DEN as f64);
    }
    for i in 0..n.saturating_sub(2) {
        let j = i + 2;
        let r0 = i2_rest3(&names[i], &names[i + 1], &names[i + 2]);
        t.i2 += sq(d2(x, i, j) - (r0 * r0) as f64) / (4.0 * I2_DEN as f64);
    }
    for i in 0..n.saturating_sub(3) {
        let r0 = i3_rest(&nr, i);
        if r0 > 0 {
            t.i3 += sq(d2(x, i, i + 3) - (r0 * r0) as f64) / (4.0 * I3_DEN as f64);
        }
    }
    for i in 0..n.saturating_sub(4) {
        let r0 = i4_rest(&nr, i);
        if r0 > 0 {
            t.i4 += sq(d2(x, i, i + 4) - (r0 * r0) as f64) / (4.0 * I4_DEN as f64);
        }
    }
    for i in 0..n {
        for j in i + 4..n {
            let r2 = d2(x, i, j);
            if r2 < NL_CORE2 as f64 {
                t.core += sq(r2 - NL_CORE2 as f64) / (4.0 * NL_CORE_DEN as f64);
            }
            if j - i >= 5 {
                let w = contact_weight(&names[i], &names[j]);
                if w > 0 && r2 > RC2 as f64 && r2 < RC_MAX2 as f64 {
                    t.att += sq(r2 - RC2 as f64) / (4.0 * (ATT_DEN / w) as f64);
                }
                if r2 < RIN2 as f64 {
                    t.inner += sq(r2 - RIN2 as f64) / (4.0 * RIN_DEN as f64);
                }
            }
        }
    }
    t
}

fn d2(x: &X, i: usize, j: usize) -> f64 {
    let dx = (x[j][0] - x[i][0]) as f64;
    let dy = (x[j][1] - x[i][1]) as f64;
    let dz = (x[j][2] - x[i][2]) as f64;
    dx * dx + dy * dy + dz * dz
}

fn sq(v: f64) -> f64 {
    v * v
}

fn force_terms(names: &[String], x: &X) -> ([i64; 4], Vec<[f64; 3]>) {
    // returns per-atom fragility counts and unclamped net force
    let n = names.len();
    let mut f = vec![[0.0f64; 3]; n];
    let mut counts = [0i64; 4];
    let nr = names_ref(names);
    let mut add = |i: usize, j: usize, r2: f64, ref2: f64, den: i64, tag: usize| {
        if (r2 - ref2).abs() > 1e-9 {
            counts[tag] += 1;
        }
        let k = (r2 - ref2) / den as f64;
        for c in 0..3 {
            let d = (x[j][c] - x[i][c]) as f64;
            f[i][c] += k * d;
            f[j][c] -= k * d;
        }
    };
    for i in 0..n.saturating_sub(1) {
        add(i, i + 1, d2(x, i, i + 1), BOND_R0SQ as f64, BOND_DEN, 0);
    }
    for i in 0..n.saturating_sub(2) {
        let r0 = i2_rest3(&names[i], &names[i + 1], &names[i + 2]);
        add(i, i + 2, d2(x, i, i + 2), (r0 * r0) as f64, I2_DEN, 1);
    }
    for i in 0..n.saturating_sub(3) {
        let r0 = i3_rest(&nr, i);
        if r0 > 0 {
            add(i, i + 3, d2(x, i, i + 3), (r0 * r0) as f64, I3_DEN, 2);
        }
    }
    for i in 0..n.saturating_sub(4) {
        let r0 = i4_rest(&nr, i);
        if r0 > 0 {
            add(i, i + 4, d2(x, i, i + 4), (r0 * r0) as f64, I4_DEN, 3);
        }
    }
    for i in 0..n {
        for j in i + 4..n {
            let r2 = d2(x, i, j);
            if r2 < NL_CORE2 as f64 {
                add(i, j, r2, NL_CORE2 as f64, NL_CORE_DEN, 0);
            }
            if j - i >= 5 {
                let w = contact_weight(&names[i], &names[j]);
                if w > 0 && r2 > RC2 as f64 && r2 < RC_MAX2 as f64 {
                    add(i, j, r2, RC2 as f64, ATT_DEN / w, 1);
                }
                if r2 < RIN2 as f64 {
                    add(i, j, r2, RIN2 as f64, RIN_DEN, 0);
                }
            }
        }
    }
    (counts, f)
}

fn kick(names: &[String], x: &X, v: &mut Vec<[i64; 3]>) {
    let mut bump = |i: usize, j: usize, r2: i64, ref2: i64, den: i64| {
        let k = r2 - ref2;
        for c in 0..3 {
            let d = x[j][c] - x[i][c];
            let mut imp = (k * d) / den;
            if imp > 4000 {
                imp = 4000;
            } else if imp < -4000 {
                imp = -4000;
            }
            v[i][c] += imp;
            v[j][c] -= imp;
        }
    };
    for (i, j, r0, den) in springs(names) {
        bump(i, j, d2i(x, i, j), r0, den);
    }
    let n = names.len();
    for i in 0..n {
        for j in i + 4..n {
            let r2 = d2i(x, i, j);
            if r2 < NL_CORE2 {
                bump(i, j, r2, NL_CORE2, NL_CORE_DEN);
            }
            if j - i >= 5 {
                let w = contact_weight(&names[i], &names[j]);
                if w > 0 && r2 > RC2 && r2 < RC_MAX2 {
                    bump(i, j, r2, RC2, ATT_DEN / w);
                }
                if r2 < RIN2 {
                    bump(i, j, r2, RIN2, RIN_DEN);
                }
            }
        }
    }
}

fn d2i(x: &X, i: usize, j: usize) -> i64 {
    let dx = x[j][0] - x[i][0];
    let dy = x[j][1] - x[i][1];
    let dz = x[j][2] - x[i][2];
    dx * dx + dy * dy + dz * dz
}

fn md_step(names: &[String], x: &mut X, v: &mut Vec<[i64; 3]>) {
    kick(names, x, v);
    for p in x.iter_mut() {
        for c in 0..3 {
            p[c] += 0; // placeholder to keep borrow order explicit
        }
    }
    for i in 0..x.len() {
        for c in 0..3 {
            x[i][c] += v[i][c] >> 5;
        }
    }
    kick(names, x, v);
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> i64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % 6001) as i64
    }
    fn next64(&mut self) -> i64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 1) as i64
    }
}

fn decoy(names: &[String], nat: &X) -> X {
    decoy_amp(names, nat, 6000)
}

// Half-amplitude `amp/2` milli-Angstrom perturbation per coordinate,
// drawn from the same deterministic xorshift stream as the generator.
fn decoy_amp(_names: &[String], nat: &X, amp: i64) -> X {
    let mut r = Rng(88172645463325252);
    let half = amp / 2;
    nat.iter()
        .map(|p| {
            [
                p[0] + (r.next() * amp / 6000) - half,
                p[1] + (r.next() * amp / 6000) - half,
                p[2] + (r.next() * amp / 6000) - half,
            ]
        })
        .collect()
}

fn centroid(x: &X) -> [f64; 3] {
    let n = x.len() as f64;
    let mut c = [0.0; 3];
    for p in x {
        for k in 0..3 {
            c[k] += p[k] as f64;
        }
    }
    for k in 0..3 {
        c[k] /= n;
    }
    c
}

fn centered_rmsd(a: &X, b: &X) -> f64 {
    let ca = centroid(a);
    let cb = centroid(b);
    let mut s = 0.0;
    for (p, q) in a.iter().zip(b.iter()) {
        for k in 0..3 {
            let d = (p[k] as f64 - ca[k]) - (q[k] as f64 - cb[k]);
            s += d * d;
        }
    }
    (s / a.len() as f64).sqrt()
}

fn rg(x: &X) -> f64 {
    let c = centroid(x);
    let mut s = 0.0;
    for p in x {
        for k in 0..3 {
            let d = p[k] as f64 - c[k];
            s += d * d;
        }
    }
    (s / x.len() as f64).sqrt()
}

// ---- Kabsch (Horn quaternion) superposition rmsd -----------------------
fn jacobi4(mut a: [[f64; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut v = [[0.0f64; 4]; 4];
    for i in 0..4 {
        v[i][i] = 1.0;
    }
    for _ in 0..64 {
        let mut off = 0.0;
        for i in 0..4 {
            for j in (i + 1)..4 {
                off += a[i][j] * a[i][j];
            }
        }
        if off < 1e-24 {
            break;
        }
        for p in 0..4 {
            for q in (p + 1)..4 {
                if a[p][q].abs() < 1e-30 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if theta >= 0.0 {
                    1.0 / (theta + (theta * theta + 1.0).sqrt())
                } else {
                    -1.0 / (-theta + (theta * theta + 1.0).sqrt())
                };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..4 {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..4 {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..4 {
                    let (vkp, vkq) = (v[k][p], v[k][q]);
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut ev = [0.0; 4];
    for i in 0..4 {
        ev[i] = a[i][i];
    }
    (ev, v)
}

fn rmsd_kabsch(a: &X, b: &X) -> f64 {
    let n = a.len();
    let ca = centroid(a);
    let cb = centroid(b);
    let mut s = [[0.0f64; 3]; 3]; // covariance b^T a
    for i in 0..n {
        let pa = [a[i][0] as f64 - ca[0], a[i][1] as f64 - ca[1], a[i][2] as f64 - ca[2]];
        let pb = [b[i][0] as f64 - cb[0], b[i][1] as f64 - cb[1], b[i][2] as f64 - cb[2]];
        for r in 0..3 {
            for c in 0..3 {
                s[r][c] += pa[r] * pb[c];
            }
        }
    }
    let (sxx, sxy, sxz) = (s[0][0], s[0][1], s[0][2]);
    let (syx, syy, syz) = (s[1][0], s[1][1], s[1][2]);
    let (szx, szy, szz) = (s[2][0], s[2][1], s[2][2]);
    let n_mat = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ];
    let (ev, vec) = jacobi4(n_mat);
    let mut best = 0;
    for i in 1..4 {
        if ev[i] > ev[best] {
            best = i;
        }
    }
    let q = [vec[0][best], vec[1][best], vec[2][best], vec[3][best]];
    let (w, qx, qy, qz) = (q[0], q[1], q[2], q[3]);
    let rot = [
        [1.0 - 2.0 * (qy * qy + qz * qz), 2.0 * (qx * qy - w * qz), 2.0 * (qx * qz + w * qy)],
        [2.0 * (qx * qy + w * qz), 1.0 - 2.0 * (qx * qx + qz * qz), 2.0 * (qy * qz - w * qx)],
        [2.0 * (qx * qz - w * qy), 2.0 * (qy * qz + w * qx), 1.0 - 2.0 * (qx * qx + qy * qy)],
    ];
    let rt = [
        [rot[0][0], rot[1][0], rot[2][0]],
        [rot[0][1], rot[1][1], rot[2][1]],
        [rot[0][2], rot[1][2], rot[2][2]],
    ];
    let eval = |r: &[[f64; 3]; 3]| -> f64 {
        let mut acc = 0.0;
        for i in 0..n {
            let p = [a[i][0] as f64 - ca[0], a[i][1] as f64 - ca[1], a[i][2] as f64 - ca[2]];
            let q2 = [b[i][0] as f64 - cb[0], b[i][1] as f64 - cb[1], b[i][2] as f64 - cb[2]];
            for rr in 0..3 {
                let mut v = 0.0;
                for cc in 0..3 {
                    v += r[rr][cc] * p[cc];
                }
                let d = v - q2[rr];
                acc += d * d;
            }
        }
        (acc / n as f64).sqrt()
    };
    let d1 = eval(&rot);
    let d2 = eval(&rt);
    if d1 <= d2 {
        d1
    } else {
        d2
    }
}

fn contacts(x: &X, cut2: f64) -> i64 {
    let n = x.len();
    let mut c = 0;
    for i in 0..n {
        for j in i + 3..n {
            if d2(x, i, j) <= cut2 {
                c += 1;
            }
        }
    }
    c
}

fn run_relax(names: &[String], start: &X, steps: usize, sig: i64, label: &str, nat: &X) -> X {
    let n = names.len();
    let mut x = start.clone();
    let mut v = vec![[0i64; 3]; n];
    let mut rng: i64 = 123456789;
    for step in 0..steps {
        md_step(names, &mut x, &mut v);
        let bead = step % n;
        for c in 0..3 {
            rng = (rng * 1103515245 + 12345) & 2147483647;
            v[bead][c] = ((rng % 2001) - 1000) * sig / 1000;
        }
        if step % 2000 == 1999 || step + 1 == steps {
            println!(
                "{} step {:6} kabsch {:6.3} cen {:6.3} rg {:6.3} E {:9.1}",
                label,
                step + 1,
                rmsd_kabsch(&x, nat) / 1000.0,
                centered_rmsd(&x, nat) / 1000.0,
                rg(&x) / 1000.0,
                total(energy(names, &x))
            );
        }
    }
    x
}

fn total(t: Terms) -> f64 {
    t.bond + t.i2 + t.i3 + t.i4 + t.core + t.att + t.inner
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mode = a.get(1).map(|s| s.as_str()).unwrap_or("energy");
    let (names, nat) = parse_pdb(&a[2]);
    println!(
        "residues {}  E_native bond {:.0} i2 {:.0} i3 {:.0} i4 {:.0} core {:.0} att {:.0} inner {:.0} total {:.0}",
        names.len(),
        energy(&names, &nat).bond,
        energy(&names, &nat).i2,
        energy(&names, &nat).i3,
        energy(&names, &nat).i4,
        energy(&names, &nat).core,
        energy(&names, &nat).att,
        energy(&names, &nat).inner,
        total(energy(&names, &nat))
    );
    match mode {
        "energy" => {
            let (counts, f) = force_terms(&names, &nat);
            let mut mx = 0.0f64;
            let mut sum = 0.0f64;
            for p in &f {
                let m = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                mx = mx.max(m);
                sum += m;
            }
            println!(
                "unclamped native force: max {:.1} mean {:.1} per-atom (bonddev {}, i2dev {}, i3dev {}, i4dev {})",
                mx,
                sum / f.len() as f64,
                counts[0],
                counts[1],
                counts[2],
                counts[3]
            );
            for i in 0..names.len() {
                println!(
                    "  {:>2} {} force {:9.1}",
                    i + 1,
                    names[i],
                    (f[i][0] * f[i][0] + f[i][1] * f[i][1] + f[i][2] * f[i][2]).sqrt()
                );
            }
        }
        "contactsum" => {
            let n = names.len();
            let (mut sw, mut cnt) = (0i64, 0i64);
            for i in 0..n {
                for j in i + 5..n {
                    if d2(&nat, i, j) <= 64_000_000.0 {
                        cnt += 1;
                        sw += contact_weight(&names[i], &names[j]);
                    }
                }
            }
            println!("contacts {} sum_w {} mean_w {:.2}", cnt, sw, sw as f64 / cnt.max(1) as f64);
        }
        "springs" => {
            for (i, j, r0, den) in springs(&names) {
                let e = sq(d2(&nat, i, j) - r0 as f64) / (4.0 * den as f64);
                let r = d2(&nat, i, j).sqrt() / 1000.0;
                if e > 500.0 {
                    println!("{:>2}-{:<2} {}..{}  r {:5.2} r0 {:5.2} E {:10.0}", i + 1, j + 1, names[i], names[j], r, (r0 as f64).sqrt() / 1000.0, e);
                }
            }
            let n = names.len();
            for i in 0..n {
                for j in i + 4..n {
                    let r = d2(&nat, i, j).sqrt() / 1000.0;
                    if r < 5.2 {
                        println!("core {:>2}-{:<2} {}..{} r {:5.2} E {:10.0}", i + 1, j + 1, names[i], names[j], r,
                            sq(d2(&nat, i, j) - NL_CORE2 as f64) / (4.0 * NL_CORE_DEN as f64));
                    }
                    if j - i >= 5 {
                        let w = contact_weight(&names[i], &names[j]);
                        let r2 = d2(&nat, i, j);
                        if w > 0 && r2 > RC2 as f64 && r2 < RC_MAX2 as f64 {
                            println!("att  {:>2}-{:<2} {}..{} r {:5.2} w {} E {:10.0}", i + 1, j + 1, names[i], names[j], r, w,
                                sq(r2 - RC2 as f64) / (4.0 * (ATT_DEN / w) as f64));
                        }
                    }
                }
            }
        }
        "probe" => {
            let dec = decoy(&names, &nat);
            println!("decoy kabsch {:.3}", rmsd_kabsch(&dec, &nat) / 1000.0);
            for k in 0..=10 {
                let t = k as f64 / 10.0;
                let x: X = (0..nat.len())
                    .map(|i| {
                        let mut p = [0i64; 3];
                        for c in 0..3 {
                            p[c] = (nat[i][c] as f64 + t * (dec[i][c] - nat[i][c]) as f64).round() as i64;
                        }
                        p
                    })
                    .collect();
                let e = energy(&names, &x);
                println!(
                    "t {:4.1} kabsch {:6.3} bond {:8.0} i2 {:7.0} core {:8.0} att {:9.0} total {:10.0}",
                    t,
                    rmsd_kabsch(&x, &nat) / 1000.0,
                    e.bond,
                    e.i2,
                    e.core,
                    e.att,
                    total(e)
                );
            }
        }
        "fromnat" => {
            let steps: usize = a[3].parse().unwrap();
            let sig: i64 = a[4].parse().unwrap();
            let x = run_relax(&names, &nat, steps, sig, "fromnat", &nat);
            println!(
                "final kabsch {:.3} cen {:.3} rg {:.3} contacts {} (native {})",
                rmsd_kabsch(&x, &nat) / 1000.0,
                centered_rmsd(&x, &nat) / 1000.0,
                rg(&x) / 1000.0,
                contacts(&x, 64_000_000.0),
                contacts(&nat, 64_000_000.0)
            );
            let cx = centroid(&x);
            let cn = centroid(&nat);
            print!("per-residue:");
            for i in 0..names.len() {
                let mut s = 0.0;
                for c in 0..3 {
                    let d = (x[i][c] as f64 - cx[c]) - (nat[i][c] as f64 - cn[c]);
                    s += d * d;
                }
                print!(" {:.1}", s.sqrt() / 1000.0);
            }
            println!();
        }
        "refine" => {
            let steps: usize = a[3].parse().unwrap();
            let sig: i64 = a[4].parse().unwrap();
            let amp: i64 = a.get(5).map(|s| s.parse().unwrap()).unwrap_or(6000);
            let dec = decoy_amp(&names, &nat, amp);
            println!("decoy start kabsch {:.3}", rmsd_kabsch(&dec, &nat) / 1000.0);
            let x = run_relax(&names, &dec, steps, sig, "refine", &nat);
            println!(
                "final  kabsch {:.3}  contacts {} (native {})",
                rmsd_kabsch(&x, &nat) / 1000.0,
                contacts(&x, 64_000_000.0),
                contacts(&nat, 64_000_000.0)
            );
        }
        "fold" => {
            let steps: usize = a[3].parse().unwrap();
            let hot: i64 = a[4].parse().unwrap();
            let cold: i64 = a[5].parse().unwrap();
            let hold: usize = a.get(6).map(|s| s.parse().unwrap()).unwrap_or(0);
            let n = names.len();
            let mut x: X = (0..n).map(|i| [i as i64 * 3800, 0, 0]).collect();
            let mut v = vec![[0i64; 3]; n];
            let mut rng: i64 = 123456789;
            for step in 0..steps + hold {
                let sig = if step < steps {
                    hot + ((cold - hot) * step as i64) / steps as i64
                } else {
                    cold
                };
                md_step(&names, &mut x, &mut v);
                let bead = step % n;
                for c in 0..3 {
                    rng = (rng * 1103515245 + 12345) & 2147483647;
                    v[bead][c] = ((rng % 2001) - 1000) * sig / 1000;
                }
                if step % (steps / 12).max(1) == 0 || step + 1 == steps + hold {
                    let n = names.len();
                    let mut sw = 0i64;
                    for i in 0..n {
                        for j in i + 5..n {
                            if d2(&x, i, j) <= 64_000_000.0 {
                                sw += contact_weight(&names[i], &names[j]);
                            }
                        }
                    }
                    println!(
                        "fold step {:6} kabsch {:6.3} rg {:6.3} contacts {} sum_w {} E {:10.0}",
                        step + 1,
                        rmsd_kabsch(&x, &nat) / 1000.0,
                        rg(&x) / 1000.0,
                        contacts(&x, 64_000_000.0),
                        sw,
                        total(energy(&names, &x))
                    );
                }
            }
        }
        "basin" => {
            let relax_steps: usize = a[3].parse().unwrap();
            let steps: usize = a[4].parse().unwrap();
            let reps: usize = a[5].parse().unwrap();
            let hot: i64 = a.get(6).map(|s| s.parse().unwrap()).unwrap_or(7000);
            let cold: i64 = a.get(7).map(|s| s.parse().unwrap()).unwrap_or(2200);
            let n = names.len();
            // Quench the deposited model with the same sigma=0 Andersen
            // removal schedule used by `fromnat`, so "ground" means the
            // force field's own local minimum.
            let g = run_relax(&names, &nat, relax_steps, 0, "quench", &nat);
            println!(
                "ground  to_native {:6.3}  rg {:6.3}  E {:10.0}",
                rmsd_kabsch(&g, &nat) / 1000.0,
                rg(&g) / 1000.0,
                total(energy(&names, &g))
            );
            let mut rows: Vec<(f64, f64, f64, f64)> = Vec::new();
            let mut keep: Vec<X> = Vec::new();
            for rep in 0..reps {
                let mut x: X = (0..n).map(|i| [i as i64 * 3800, 0, 0]).collect();
                let mut v = vec![[0i64; 3]; n];
                let mut rng: i64 = 123456789 + (rep as i64) * 7919;
                for step in 0..steps {
                    md_step(&names, &mut x, &mut v);
                    let sig = hot + ((cold - hot) * step as i64) / steps as i64;
                    let bead = step % n;
                    for c in 0..3 {
                        rng = (rng * 1103515245 + 12345) & 2147483647;
                        v[bead][c] = ((rng % 2001) - 1000) * sig / 1000;
                    }
                }
                rows.push((
                    total(energy(&names, &x)),
                    rmsd_kabsch(&x, &g) / 1000.0,
                    rmsd_kabsch(&x, &nat) / 1000.0,
                    rg(&x) / 1000.0,
                ));
                keep.push(x);
            }
            println!("  rep            E   to_ground   to_native      rg");
            let mut order: Vec<usize> = (0..reps).collect();
            order.sort_by(|&a, &b| rows[a].0.partial_cmp(&rows[b].0).unwrap());
            for &k in order.iter() {
                let r = rows[k];
                println!("{:5}  {:12.0}   {:6.3}      {:6.3}    {:6.3}", k, r.0, r.1, r.2, r.3);
            }
            let closest = rows.iter().map(|r| r.1).fold(f64::INFINITY, f64::min);
            let e_best = rows[order[0]].0;
            println!(
                "summary  best_E {:10.0}  to_ground_of_best_E {:6.3}  closest_to_ground {:6.3}  mean_to_ground {:6.3}",
                e_best,
                rows[order[0]].1,
                closest,
                rows.iter().map(|r| r.1).sum::<f64>() / reps as f64
            );
            let show = |tag: &str, t: &Terms| {
                println!(
                    "{:8} bond {:8.0} i2 {:8.0} i3 {:8.0} i4 {:8.0} core {:8.0} att {:8.0} inner {:8.0} total {:9.0}",
                    tag, t.bond, t.i2, t.i3, t.i4, t.core, t.att, t.inner, total(*t)
                );
            };
            let tg = energy(&names, &g);
            show("ground", &tg);
            let tb = energy(&names, &keep[order[0]]);
            show("bestfold", &tb);
        }
        "rex" => {
            let steps: usize = a[3].parse().unwrap();
            let sigs: Vec<i64> = vec![700, 1000, 1400, 1900, 2600, 3600, 5000];
            let r = sigs.len();
            let n = names.len();
            let mut xs: Vec<X> = (0..r)
                .map(|_| (0..n).map(|i| [i as i64 * 3800, 0, 0]).collect())
                .collect();
            let mut vs: Vec<Vec<[i64; 3]>> = vec![vec![[0i64; 3]; n]; r];
            let mut rng: i64 = 123456789;
            let mut best_e = f64::INFINITY;
            let mut best_x: X = xs[0].clone();
            let swap_every = 120usize;
            let mut attempts = 0i64;
            let mut accepts = 0i64;
            for step in 0..steps {
                for k in 0..r {
                    md_step(&names, &mut xs[k], &mut vs[k]);
                    let bead = step % n;
                    let sig = sigs[k];
                    for c in 0..3 {
                        rng = (rng * 1103515245 + 12345) & 2147483647;
                        vs[k][bead][c] = ((rng % 2001) - 1000) * sig / 1000;
                    }
                }
                let e: Vec<f64> = xs.iter().map(|x| total(energy(&names, x))).collect();
                for k in 0..r {
                    if e[k] < best_e {
                        best_e = e[k];
                        best_x = xs[k].clone();
                    }
                }
                if step % swap_every == 0 && step > 0 {
                    let parity = (step / swap_every) % 2;
                    for k in (parity..r - 1).step_by(2) {
                        let bi = 9.0 / (sigs[k] as f64 * sigs[k] as f64);
                        let bj = 9.0 / (sigs[k + 1] as f64 * sigs[k + 1] as f64);
                        let arg = (bi - bj) * (e[k] - e[k + 1]);
                        rng = (rng * 1103515245 + 12345) & 2147483647;
                        let u = (rng as f64) / 2147483647.0;
                        attempts += 1;
                        if arg >= 0.0 || arg.exp() > u {
                            accepts += 1;
                            xs.swap(k, k + 1);
                            vs.swap(k, k + 1);
                        }
                    }
                }
                if step % (steps / 10).max(1) == 0 || step + 1 == steps {
                    println!(
                        "rex step {:6} cold kabsch {:6.3} rg {:6.3} E {:10.0} bestE {:10.0} bestKabsch {:6.3} acc {:.2}",
                        step + 1,
                        rmsd_kabsch(&xs[0], &nat) / 1000.0,
                        rg(&xs[0]) / 1000.0,
                        e[0],
                        best_e,
                        rmsd_kabsch(&best_x, &nat) / 1000.0,
                        accepts as f64 / attempts.max(1) as f64
                    );
                }
            }
        }
        "zscore" => {
            // Decoy discrimination test: the deposited model must sit in the
            // low-energy tail of a decoy ensemble, and energy must increase
            // with distance from it (funnel condition).
            let n_dec_per: usize = a[3].parse().unwrap();
            let amps: [i64; 7] = [1200, 2400, 3600, 4800, 6000, 8000, 10000];
            let mut es: Vec<f64> = Vec::new();
            let mut rs: Vec<f64> = Vec::new();
            for &amp in amps.iter() {
                for k in 0..n_dec_per {
                    let mut d = decoy_amp(&names, &nat, amp);
                    // different decoy realisation per replicate
                    let mut r = Rng(0x9E3779B97F4A7C15u64 ^ ((amp as u64) << 20) ^ k as u64);
                    for p in d.iter_mut() {
                        for c in 0..3 {
                            p[c] += (r.next64() % 2001) as i64 - 1000;
                        }
                    }
                    es.push(total(energy(&names, &d)));
                    rs.push(rmsd_kabsch(&d, &nat) / 1000.0);
                }
            }
            let m = es.len() as f64;
            let mean = es.iter().sum::<f64>() / m;
            let var = es.iter().map(|e| (e - mean) * (e - mean)).sum::<f64>() / m;
            let sd = var.sqrt();
            let e_nat = total(energy(&names, &nat));
            let mut g = nat.clone();
            let mut gv = vec![[0i64; 3]; names.len()];
            for _ in 0..15000 { md_step(&names, &mut g, &mut gv); }
            let e_g = total(energy(&names, &g));
            let mut better = 0;
            for e in es.iter() { if *e < e_nat { better += 1; } }
            let mr = rs.iter().sum::<f64>() / m;
            let mut cov = 0.0;
            for k in 0..es.len() { cov += (es[k] - mean) * (rs[k] - mr); }
            let sdr = (rs.iter().map(|r| (r - mr) * (r - mr)).sum::<f64>() / m).sqrt();
            let corr = if sdr > 0.0 { cov / m / (sd * sdr) } else { 0.0 };
            println!("decoys {}  E mean {:12.0} sd {:10.0}", es.len(), mean, sd);
            println!("E_native {:12.0}  z {:7.2}  better_than_native {}  rank_frac {:.4}", e_nat, (e_nat - mean) / sd, better, better as f64 / m);
            println!("E_ground {:12.0}  z {:7.2}", e_g, (e_g - mean) / sd);
            println!("pearson(E,rmsd) {:.3}  rmsd_range {:.2}-{:.2}", corr, rs.iter().cloned().fold(f64::INFINITY, f64::min), rs.iter().cloned().fold(0.0, f64::max));
        }
        "readfold" => {
            // Evaluate the reference energy on coordinates printed by the
            // engine, so the two implementations can be compared directly.
            let path = a[3].as_str();
            let tag = a.get(4).map(|v| v.as_str()).unwrap_or("FOLD");
            let text = std::fs::read_to_string(path).expect("read log");
            let n = names.len();
            let mut x: Vec<[i64; 3]> = vec![[0; 3]; n];
            let mut seen = vec![false; n];
            for line in text.lines() {
                let mut it = line.split_whitespace();
                if it.next() != Some(tag) { continue; }
                let idx: usize = match it.next().and_then(|v| v.parse().ok()) { Some(v) => v, None => continue };
                let mut c = [0i64; 3];
                let mut ok = true;
                for k in 0..3 {
                    match it.next().and_then(|v| v.parse::<i64>().ok()) { Some(v) => c[k] = v, None => ok = false }
                }
                if ok && idx < n && !seen[idx] { x[idx] = c; seen[idx] = true; }
            }
            let t = energy(&names, &x);
            println!("residues {}  bond {:.0} i2 {:.0} i3 {:.0} i4 {:.0} core {:.0} att {:.0} inner {:.0} total {:.0}",
                n, t.bond, t.i2, t.i3, t.i4, t.core, t.att, t.inner, total(t));
            let g = run_relax(&names, &nat, 15000, 0, "quench", &nat);
            println!("kabsch_to_native {:.3}  kabsch_to_ground {:.3}  rg {:.3}",
                rmsd_kabsch(&x, &nat) / 1000.0, rmsd_kabsch(&x, &g) / 1000.0, rg(&x) / 1000.0);
        }
        "foldc" => {
            let steps: usize = a[3].parse().unwrap();
            let hot: i64 = a[4].parse().unwrap();
            let cold: i64 = a[5].parse().unwrap();
            let n = names.len();
            let mut x: X = (0..n).map(|i| [i as i64 * 3800, 0, 0]).collect();
            let mut v = vec![[0i64; 3]; n];
            let mut rng: i64 = 123456789;
            for step in 0..steps {
                md_step(&names, &mut x, &mut v);
                let sig = hot + ((cold - hot) * step as i64) / steps as i64;
                let bead = step % n;
                for c in 0..3 {
                    rng = (rng * 1103515245 + 12345) & 2147483647;
                    v[bead][c] = ((rng % 2001) - 1000) * sig / 1000;
                }
            }
            for i in 0..n { println!("DBG {} {} {} {}", i, x[i][0], x[i][1], x[i][2]); }
        }
        "mdconst" => {
            let steps: usize = a[3].parse().unwrap();
            let sig: i64 = a[4].parse().unwrap();
            let n = names.len();
            let mut x: X = (0..n).map(|i| [i as i64 * 3800, 0, 0]).collect();
            let mut v = vec![[0i64; 3]; n];
            let mut rng: i64 = 123456789;
            for step in 0..steps {
                md_step(&names, &mut x, &mut v);
                let bead = step % n;
                for c in 0..3 {
                    rng = (rng * 1103515245 + 12345) & 2147483647;
                    v[bead][c] = ((rng % 2001) - 1000) * sig / 1000;
                }
            }
            for i in 0..n { println!("DBG {} {} {} {}", i, x[i][0], x[i][1], x[i][2]); }
        }
        "dbg1" => {
            let n = names.len();
            let mut x: X = (0..n).map(|i| [i as i64 * 3800, 0, 0]).collect();
            let mut v = vec![[0i64; 3]; n];
            let mut rng: i64 = 123456789;
            md_step(&names, &mut x, &mut v);
            let bead = 0usize;
            let sig: i64 = 7000;
            for c in 0..3 {
                rng = (rng * 1103515245 + 12345) & 2147483647;
                v[bead][c] = ((rng % 2001) - 1000) * sig / 1000;
            }
            for i in 0..n { println!("DBG {} {} {} {}", i, x[i][0], x[i][1], x[i][2]); }
            for i in 0..n { println!("DBGV {} {} {} {}", i, v[i][0], v[i][1], v[i][2]); }
        }
        "qbasin" => {
            // Fold ensemble with a post-anneal sigma=0 quench before
            // ranking: does quenched-energy selection enrich the native
            // basin vs ranking the raw anneal endpoint?
            let steps: usize = a[3].parse().unwrap();
            let reps: usize = a[4].parse().unwrap();
            let quench: usize = a.get(5).map(|v| v.parse().unwrap()).unwrap_or(30000);
            let n = names.len();
            let g = run_relax(&names, &nat, 15000, 0, "quench", &nat);
            println!("ground  to_native {:.3}  E {:.0}", rmsd_kabsch(&g, &nat)/1000.0, total(energy(&names,&g)));
            let mut rows: Vec<(f64,f64,f64,f64,f64)> = Vec::new();
            for rep in 0..reps {
                let mut x: X = (0..n).map(|i| [i as i64*3800,0,0]).collect();
                let mut v = vec![[0i64;3]; n];
                let mut rng: i64 = 123456789 + (rep as i64)*7919;
                for step in 0..steps {
                    md_step(&names,&mut x,&mut v);
                    let sig = 7000 + ((0-7000)*step as i64)/steps as i64;
                    let bead = step % n;
                    for c in 0..3 { rng = (rng*1103515245+12345)&2147483647; v[bead][c] = ((rng%2001)-1000)*sig/1000; }
                }
                let e_raw = total(energy(&names,&x));
                let r_raw = rmsd_kabsch(&x,&nat)/1000.0;
                let xq = run_relax(&names,&x,quench,0,"q", &nat);
                rows.push((total(energy(&names,&xq)), rmsd_kabsch(&xq,&g)/1000.0, rmsd_kabsch(&xq,&nat)/1000.0, e_raw, r_raw));
            }
            let mut order: Vec<usize> = (0..reps).collect();
            order.sort_by(|&a,&b| rows[a].0.partial_cmp(&rows[b].0).unwrap());
            let hits_q = rows.iter().filter(|r| r.2<=3.05).count();
            let hits_r = rows.iter().filter(|r| r.4<=3.05).count();
            println!("rep  E_quench  to_ground  to_native | E_raw r_raw");
            for &k in order.iter() { let r=rows[k]; println!("{:3} {:10.0} {:8.3} {:8.3} | {:10.0} {:6.3}", k, r.0, r.1, r.2, r.3, r.4); }
            println!("summary hits(quenched<=3.05) {}/{}  hits(raw<=3.05) {}/{}  bestE_to_native {:.3}  bestEraw_to_native {:.3}",
                hits_q, reps, hits_r, reps, rows[order[0]].2,
                rows.iter().enumerate().min_by(|a,b| a.1.3.partial_cmp(&b.1.3).unwrap()).unwrap().1.4);
        }
        "mjscore" => {
            // Blind MJ contact scores for coordinates in an engine log:
            // sum of MJ depths over non-local contacts (<=8 A, |i-j|>=5).
            let path = a[3].as_str();
            let tag = a.get(4).map(|v| v.as_str()).unwrap_or("FOLD");
            let text = std::fs::read_to_string(path).expect("read log");
            let n = names.len();
            let mut x: Vec<[i64; 3]> = vec![[0; 3]; n];
            let mut seen = vec![false; n];
            for line in text.lines() {
                let mut it = line.split_whitespace();
                if it.next() != Some(tag) { continue; }
                let idx: usize = match it.next().and_then(|v| v.parse().ok()) { Some(v) => v, None => continue };
                let mut c = [0i64; 3]; let mut ok = true;
                for k in 0..3 { match it.next().and_then(|v| v.parse::<i64>().ok()) { Some(v) => c[k] = v, None => ok = false } }
                if ok && idx < n && !seen[idx] { x[idx] = c; seen[idx] = true; }
            }
            let (mut s101, mut s102) = (0i64, 0i64);
            for i in 0..n { for j in i+5..n {
                if d2i(&x, i, j) <= 64_000_000 {
                    s101 += mj_depth101(&names[i], &names[j]);
                    s102 += mj_depth102(&names[i], &names[j]);
                }
            } }
            println!("mj101 {} mj102 {}", s101, s102);
        }
        "proto" => {
            // Pre-registered protocol-v2 blind fold (docs/BLIND_VALIDATION.md):
            // frozen seeds 123456789+k*7919, 7000->0 anneal, extended init.
            // Prints per-rep energy + MJ102 contact score (selection inputs,
            // computed blind) plus Kabsch/F1 vs native (reporting only).
            let steps: usize = a[3].parse().unwrap();
            let lo: usize = a[4].parse().unwrap();
            let hi: usize = a[5].parse().unwrap();
            let n = names.len();
            if lo == 0 {
                let g = run_relax(&names, &nat, 15000, 0, "ground", &nat);
                println!("ground kabsch {:.3} rg {:.3}", rmsd_kabsch(&g, &nat)/1000.0, rg(&g)/1000.0);
            }
            // native contact set for F1 (|i-j|>=3, <=8 A)
            let mut natc: Vec<(usize,usize)> = Vec::new();
            for i in 0..n { for j in i+3..n {
                if d2(&nat, i, j) <= 64_000_000.0 { natc.push((i,j)); }
            } }
            for rep in lo..hi {
                let seed: i64 = 123456789 + (rep as i64)*7919;
                let mut x: X = (0..n).map(|i| [i as i64*3800,0,0]).collect();
                let mut v = vec![[0i64;3]; n];
                let mut rng: i64 = seed;
                for step in 0..steps {
                    md_step(&names,&mut x,&mut v);
                    let sig = 7000 + ((0-7000)*step as i64)/steps as i64;
                    let bead = step % n;
                    for c in 0..3 { rng = (rng*1103515245+12345)&2147483647; v[bead][c] = ((rng%2001)-1000)*sig/1000; }
                }
                let e = total(energy(&names,&x));
                let mut mj = 0i64;
                for i in 0..n { for j in i+5..n {
                    if d2i(&x,i,j) <= 64_000_000 { mj += mj_depth102(&names[i],&names[j]); }
                } }
                let mut tp = 0i64; let mut mc = 0i64;
                for i in 0..n { for j in i+3..n {
                    if d2i(&x,i,j) <= 64_000_000 {
                        mc += 1;
                        if natc.contains(&(i,j)) { tp += 1; }
                    }
                } }
                let prec = if mc>0 { tp as f64/mc as f64 } else { 0.0 };
                let rec = if !natc.is_empty() { tp as f64/natc.len() as f64 } else { 0.0 };
                let f1 = if prec+rec>0.0 { 2.0*prec*rec/(prec+rec) } else { 0.0 };
                println!("rep {:2} seed {} E {:.0} mj102 {} kabsch {:.3} f1 {:.3} rg {:.3}",
                    rep, seed, e, mj, rmsd_kabsch(&x,&nat)/1000.0, f1, rg(&x)/1000.0);
            }
        }
        "multifold" => {
            let steps: usize = a[3].parse().unwrap();
            let reps: usize = a[4].parse().unwrap();
            let hot: i64 = 7000;
            let cold: i64 = 2200;
            let n = names.len();
            let mut results: Vec<(f64, f64, f64, X)> = Vec::new();
            for rep in 0..reps {
                let mut x: X = (0..n).map(|i| [i as i64 * 3800, 0, 0]).collect();
                let mut v = vec![[0i64; 3]; n];
                let mut rng: i64 = 123456789 + (rep as i64) * 7919;
                for step in 0..steps {
                    let sig = hot + ((cold - hot) * step as i64) / steps as i64;
                    md_step(&names, &mut x, &mut v);
                    let bead = step % n;
                    for c in 0..3 {
                        rng = (rng * 1103515245 + 12345) & 2147483647;
                        v[bead][c] = ((rng % 2001) - 1000) * sig / 1000;
                    }
                }
                let e = total(energy(&names, &x));
                results.push((e, rmsd_kabsch(&x, &nat) / 1000.0, rg(&x) / 1000.0, x));
            }
            for (k, (e, r, g, _)) in results.iter().enumerate() {
                println!("rep {:2}  E {:12.0}  kabsch {:6.3}  rg {:6.3}", k, e, r, g);
            }
            let mut order: Vec<usize> = (0..reps).collect();
            order.sort_by(|&a, &b| results[a].0.partial_cmp(&results[b].0).unwrap());
            println!("--- ranked by energy ---");
            for &k in order.iter() {
                println!("E {:12.0}  kabsch {:6.3}  rg {:6.3}", results[k].0, results[k].1, results[k].2);
            }
            let best = order[0];
            println!("best-by-energy kabsch {:.3} rg {:.3}", results[best].1, results[best].2);
        }
        _ => panic!("unknown mode"),
    }
}
