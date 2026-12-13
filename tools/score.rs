// score — superposition-correct structural scoring for prod_md trajectories.
//
// Usage: score <native.pdb> <run.log> [FOLD|REFINE]
//
// Parses C-alpha coordinates emitted by the Coyote engine (milli-Angstrom
// integer units), then computes:
//   * Kabsch optimal-superposition RMSD (Horn quaternion method, f64)
//   * translation-only (centroid) RMSD, as a cross-check of the in-program
//     diagnostic
//   * radius of gyration
//   * native-contact recovery (precision / recall / F1) at the standard
//     coarse-grained contact definition: |i-j| >= 3 and C-alpha distance
//     <= 8.0 A
//
// No external crates; all math is local so the tool builds with rustc alone.

use std::fs;

#[derive(Clone, Copy)]
struct P3 {
    x: f64,
    y: f64,
    z: f64,
}

fn parse_pdb(path: &str) -> Vec<P3> {
    let text = fs::read_to_string(path).expect("read pdb");
    let mut out = Vec::new();
    for line in text.lines() {
        if line.starts_with("ENDMDL") && !out.is_empty() {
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
        let f = |a: usize, b: usize| -> f64 {
            line.get(a..b).unwrap_or("0").trim().parse().unwrap_or(0.0)
        };
        out.push(P3 {
            x: f(30, 38),
            y: f(38, 46),
            z: f(46, 54),
        });
    }
    out
}

fn parse_coords(path: &str, tag: &str, n: usize) -> Option<Vec<P3>> {
    let text = fs::read_to_string(path).expect("read log");
    let mut out: Vec<Option<P3>> = vec![None; n];
    let mut seen = 0usize;
    for line in text.lines() {
        let mut it = line.split_whitespace();
        if it.next() != Some(tag) {
            continue;
        }
        let idx: usize = match it.next().and_then(|t| t.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let x: f64 = match it.next().and_then(|t| t.parse::<i64>().ok()) {
            Some(v) => v as f64 / 1000.0,
            None => continue,
        };
        let y: f64 = match it.next().and_then(|t| t.parse::<i64>().ok()) {
            Some(v) => v as f64 / 1000.0,
            None => continue,
        };
        let z: f64 = match it.next().and_then(|t| t.parse::<i64>().ok()) {
            Some(v) => v as f64 / 1000.0,
            None => continue,
        };
        if idx < n && out[idx].is_none() {
            out[idx] = Some(P3 { x, y, z });
            seen += 1;
        }
    }
    if seen != n {
        return None;
    }
    Some(out.into_iter().map(|v| v.unwrap()).collect())
}

fn centroid(p: &[P3]) -> P3 {
    let n = p.len() as f64;
    let mut c = P3 { x: 0.0, y: 0.0, z: 0.0 };
    for q in p {
        c.x += q.x;
        c.y += q.y;
        c.z += q.z;
    }
    c.x /= n;
    c.y /= n;
    c.z /= n;
    c
}

fn centered(p: &[P3]) -> Vec<P3> {
    let c = centroid(p);
    p.iter()
        .map(|q| P3 { x: q.x - c.x, y: q.y - c.y, z: q.z - c.z })
        .collect()
}

fn centered_rmsd(a: &[P3], b: &[P3]) -> f64 {
    let ca = centered(a);
    let cb = centered(b);
    let mut s = 0.0;
    for (p, q) in ca.iter().zip(cb.iter()) {
        let dx = p.x - q.x;
        let dy = p.y - q.y;
        let dz = p.z - q.z;
        s += dx * dx + dy * dy + dz * dz;
    }
    (s / a.len() as f64).sqrt()
}

// Cyclic Jacobi eigen-decomposition of a symmetric 4x4 matrix.
// Returns (eigenvalues, eigenvectors-as-columns).
fn jacobi4(mut a: [[f64; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut v = [[0.0f64; 4]; 4];
    for i in 0..4 {
        v[i][i] = 1.0;
    }
    for _sweep in 0..64 {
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
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..4 {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..4 {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut ev = [0.0f64; 4];
    for i in 0..4 {
        ev[i] = a[i][i];
    }
    (ev, v)
}

fn quat_rot(q: [f64; 4]) -> [[f64; 3]; 3] {
    let (w, x, y, z) = (q[0], q[1], q[2], q[3]);
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

fn apply(r: &[[f64; 3]; 3], p: &P3) -> P3 {
    P3 {
        x: r[0][0] * p.x + r[0][1] * p.y + r[0][2] * p.z,
        y: r[1][0] * p.x + r[1][1] * p.y + r[1][2] * p.z,
        z: r[2][0] * p.x + r[2][1] * p.y + r[2][2] * p.z,
    }
}

fn rmsd_after(r: &[[f64; 3]; 3], mob: &[P3], tgt: &[P3]) -> f64 {
    let mut s = 0.0;
    for (p, q) in mob.iter().zip(tgt.iter()) {
        let rp = apply(r, p);
        let dx = rp.x - q.x;
        let dy = rp.y - q.y;
        let dz = rp.z - q.z;
        s += dx * dx + dy * dy + dz * dz;
    }
    (s / mob.len() as f64).sqrt()
}

fn kabsch_rmsd(mob: &[P3], tgt: &[P3]) -> (f64, bool) {
    let a = centered(mob);
    let b = centered(tgt);
    // Covariance S = sum p q^T
    let mut s = [[0.0f64; 3]; 3];
    for (p, q) in a.iter().zip(b.iter()) {
        s[0][0] += p.x * q.x;
        s[0][1] += p.x * q.y;
        s[0][2] += p.x * q.z;
        s[1][0] += p.y * q.x;
        s[1][1] += p.y * q.y;
        s[1][2] += p.y * q.z;
        s[2][0] += p.z * q.x;
        s[2][1] += p.z * q.y;
        s[2][2] += p.z * q.z;
    }
    let (sxx, sxy, sxz) = (s[0][0], s[0][1], s[0][2]);
    let (syx, syy, syz) = (s[1][0], s[1][1], s[1][2]);
    let (szx, szy, szz) = (s[2][0], s[2][1], s[2][2]);
    // Horn's symmetric 4x4 matrix
    let n = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ];
    let (ev, vecs) = jacobi4(n);
    let mut best = 0usize;
    for i in 1..4 {
        if ev[i] > ev[best] {
            best = i;
        }
    }
    let q = [vecs[0][best], vecs[1][best], vecs[2][best], vecs[3][best]];
    let r = quat_rot(q);
    let d1 = rmsd_after(&r, &a, &b);
    // transpose fallback (guards convention)
    let rt = [
        [r[0][0], r[1][0], r[2][0]],
        [r[0][1], r[1][1], r[2][1]],
        [r[0][2], r[1][2], r[2][2]],
    ];
    let d2 = rmsd_after(&rt, &a, &b);
    if d1 <= d2 {
        (d1, true)
    } else {
        (d2, false)
    }
}

fn rg(p: &[P3]) -> f64 {
    let c = centroid(p);
    let mut s = 0.0;
    for q in p {
        let dx = q.x - c.x;
        let dy = q.y - c.y;
        let dz = q.z - c.z;
        s += dx * dx + dy * dy + dz * dz;
    }
    (s / p.len() as f64).sqrt()
}

fn contacts(p: &[P3]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let n = p.len();
    for i in 0..n {
        for j in (i + 3)..n {
            let dx = p[i].x - p[j].x;
            let dy = p[i].y - p[j].y;
            let dz = p[i].z - p[j].z;
            if dx * dx + dy * dy + dz * dz <= 64.0 {
                out.push((i, j));
            }
        }
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: score <native.pdb> <run.log> [FOLD|REFINE]");
        std::process::exit(2);
    }
    let native = parse_pdb(&args[1]);
    let tag = args.get(3).cloned().unwrap_or_else(|| "FOLD".to_string());
    let model = match parse_coords(&args[2], &tag, native.len()) {
        Some(m) => m,
        None => {
            eprintln!("error: no complete {} coordinate block in {}", tag, args[2]);
            std::process::exit(1);
        }
    };
    let (kab, horn_ok) = kabsch_rmsd(&model, &native);
    let cen = centered_rmsd(&model, &native);
    let cn = contacts(&native);
    let cm = contacts(&model);
    let mut tp = 0usize;
    for &(i, j) in &cm {
        if cn.iter().any(|&(a, b)| a == i && b == j) {
            tp += 1;
        }
    }
    let prec = if cm.is_empty() { 0.0 } else { tp as f64 / cm.len() as f64 };
    let rec = if cn.is_empty() { 0.0 } else { tp as f64 / cn.len() as f64 };
    let f1 = if prec + rec > 0.0 { 2.0 * prec * rec / (prec + rec) } else { 0.0 };
    println!("tag {}", tag);
    println!("residues {}", native.len());
    println!("kabsch_rmsd_milli {}", (kab * 1000.0).round() as i64);
    println!("kabsch_rmsd {:.3}", kab);
    println!("centered_rmsd_milli {}", (cen * 1000.0).round() as i64);
    println!("rg_milli {}", (rg(&model) * 1000.0).round() as i64);
    println!("rg_native_milli {}", (rg(&native) * 1000.0).round() as i64);
    println!("contacts_native {}", cn.len());
    println!("contacts_model {}", cm.len());
    println!("contact_tp {}", tp);
    println!("contact_precision_milli {}", (prec * 1000.0).round() as i64);
    println!("contact_recall_milli {}", (rec * 1000.0).round() as i64);
    println!("contact_f1_milli {}", (f1 * 1000.0).round() as i64);
    println!("horn_convention_ok {}", if horn_ok { 1 } else { 0 });
}
