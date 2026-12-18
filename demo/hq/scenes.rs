// ANASTASIS HQ demo: cinematic scene drawing.
// Reversible molecular simulation, exact rewind, blind docking and gates.
use crate::gfx::*;

fn panel_header(c: &mut Canvas, pre: &Pre, x: f32, y: f32, w: f32, title: &str, sub: &str, accent: Col) {
    c.add_rect(x + 30.0, y + 32.0, 4.0, 30.0, accent, 1.0);
    c.text(x + 48.0, y + 50.0, 26.0, &pre.f_display, title, 0.9, WHITE, 0.98, Align::Left);
    c.text(x + 48.0, y + 78.0, 10.5, &pre.f_medium, sub, 1.2, MUTED, 0.92, Align::Left);
    c.add_rect(x + 30.0, y + 98.0, w - 60.0, 0.8, accent, 0.30);
}

struct RowSpec<'a> {
    label: &'a str,
    value: &'a str,
    vcol: Col,
    vk: f32,
}

fn receipt_row(
    c: &mut Canvas,
    pre: &Pre,
    x: f32,
    right: f32,
    y: f32,
    tl: f32,
    reveal: f32,
    row: &RowSpec,
    accent: Col,
) {
    let p = ease_out_cubic(((tl - reveal) / 0.40).max(0.0));
    if p <= 0.001 {
        return;
    }
    let alpha = p.min(1.0);
    let slide = (1.0 - p) * -12.0;
    c.rrect(x + slide, y + 11.0, 7.0, 7.0, 2.0, accent, 0.95 * alpha);
    c.text(x + 24.0 + slide, y + 20.0, 11.5, &pre.f_medium, row.label, 1.1, [0.62, 0.74, 0.87], 0.95 * alpha, Align::Left);
    c.text(right + slide, y + 20.5, 15.0, &pre.f_mono, row.value, 0.6, row.vcol, row.vk * alpha, Align::Right);
    c.add_rect(x, y + 42.0, right - x, 0.7, accent, 0.14 * alpha);
}

fn bar(c: &mut Canvas, x: f32, y: f32, w: f32, h: f32, frac: f32, accent: Col, marker: Option<f32>) {
    c.rrect(x, y, w, h, h * 0.5, [0.07, 0.11, 0.16], 0.92);
    c.rrect_stroke(x, y, w, h, h * 0.5, 0.8, [0.35, 0.48, 0.60], 0.30);
    let fw = (w * clamp01(frac)).max(0.0);
    if fw > 0.5 {
        c.rrect(x, y, fw.max(h), h, h * 0.5, accent, 0.82);
        c.rrect(x, y, fw.max(h), h * 0.45, h * 0.25, lerp3(accent, [1.0, 1.0, 1.0], 0.35), 0.35);
    }
    if let Some(t) = marker {
        let mx = x + w * clamp01(t);
        c.add_rect(mx - 1.0, y - 4.0, 2.0, h + 8.0, [1.0, 1.0, 1.0], 0.85);
    }
}

fn draw_stars(c: &mut Canvas, pre: &Pre, t: f32) {
    for s in &pre.stars {
        let tw = 0.62 + 0.38 * (t * s.speed + s.phase).sin();
        let col = match s.tint {
            0 => [0.72, 0.86, 1.0],
            1 => [1.0, 0.90, 0.78],
            _ => [0.86, 0.80, 1.0],
        };
        c.glow(s.x, s.y, s.rad * 3.8, col, s.bright * tw * 0.55);
    }
}

fn legend(c: &mut Canvas, pre: &Pre, x: f32, y: f32, col: Col, label: &str, alpha: f32) {
    let w = pre.f_mono.width(9.5, label, 0.8);
    c.text(x - w, y, 9.5, &pre.f_mono, label, 0.8, MUTED, 0.85 * alpha, Align::Left);
    c.glow(x - w - 14.0, y - 4.0, 7.0, col, 0.55 * alpha);
    c.rrect(x - w - 17.0, y - 7.0, 5.0, 5.0, 1.2, col, 0.95 * alpha);
}

// ------------------------------------------------------- protein chain

// 21-bead Trp-cage-sized chain: extended rod -> compact folded globule.
fn chain_points(n: usize, progress: f32) -> Vec<[f32; 3]> {
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let fi = i as f32;
        let x0 = (fi - (n as f32 - 1.0) * 0.5) * 1.55;
        let wob = (fi * 0.9).sin() * 0.10;
        let ext = [x0, wob, (fi * 0.7).cos() * 0.08];
        // Compact globule: layered spiral with a few hairpin turns.
        let a = fi * 2.15;
        let rr = 0.72 + 0.28 * (fi * 1.31).sin();
        let fold = [
            a.cos() * rr + 0.42 * (fi * 0.61).sin(),
            0.52 * (fi * 1.73).sin() + 0.16 * (fi * 0.5).cos(),
            a.sin() * rr * 0.92,
        ];
        let p = clamp01(progress);
        let s = p * p * (3.0 - 2.0 * p);
        out.push([
            ext[0] + (fold[0] - ext[0]) * s,
            ext[1] + (fold[1] - ext[1]) * s,
            ext[2] + (fold[2] - ext[2]) * s,
        ]);
    }
    out
}

fn draw_chain(
    c: &mut Canvas,
    pre: &Pre,
    progress: f32,
    cx: f32,
    cy: f32,
    t: f32,
    accent: Col,
    rewind_tint: f32,
) {
    let n = 21usize;
    let pts = chain_points(n, progress);
    let vr = 0.30 + t * 0.12;
    let vt = 0.42 + 0.05 * (t * 0.35).sin();
    // Auto-fit scale so the fold zooms in smoothly as it compacts.
    let mut maxr = 1.0f32;
    for p in &pts {
        let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        if r > maxr {
            maxr = r;
        }
    }
    let scale = (250.0 / maxr).min(140.0);
    let cam = maxr * 4.0 + 6.0;
    let mut proj: Vec<(f32, f32, f32)> = Vec::with_capacity(n);
    for p in &pts {
        let q = rot_y(rot_x(*p, vt), vr);
        let persp = cam / (cam - q[2]);
        proj.push((cx + q[0] * scale * persp, cy - q[1] * scale * persp, q[2]));
    }
    let bond_col = lerp3(accent, A2, rewind_tint);
    // Bonds.
    for i in 0..n - 1 {
        let a = proj[i];
        let b = proj[i + 1];
        let depth = 0.55 + 0.45 * clamp01(((a.2 + b.2) * 0.5 + maxr) / (2.0 * maxr));
        c.line(a.0, a.1, b.0, b.1, bond_col, 0.80 * depth, 3.0);
        c.line(a.0, a.1, b.0, b.1, lerp3(bond_col, [1.0, 1.0, 1.0], 0.55), 0.35 * depth, 1.2);
    }
    // Beads: every third is hydrophobic (amber), others cyan/teal.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| proj[i].2.partial_cmp(&proj[j].2).unwrap_or(std::cmp::Ordering::Equal));
    for &i in &order {
        let q = proj[i];
        let hydro = i % 3 == 0;
        let col = if hydro { A4 } else { [0.48, 0.86, 1.0] };
        let depth = 0.62 + 0.38 * clamp01((q.2 + maxr) / (2.0 * maxr));
        c.dot(q.0, q.1, if hydro { 7.0 } else { 5.4 }, col, 0.96 * depth);
    }
    // Mark the best-energy bead residue.
    let q = proj[10];
    c.brackets(q.0, q.1, 30.0, A1, 0.70, 11.0, 1.5);
    let lab = if progress < 0.05 {
        "EXTENDED CHAIN / STEP 0"
    } else if progress > 0.95 {
        "FOLDED BASIN / 2.258 A KABSCH"
    } else {
        "FOLDING / ENERGY MINIMISATION"
    };
    c.tag(q.0 + 36.0, q.1 - 36.0, 9.5, &pre.f_mono, lab, [0.90, 0.94, 1.0], 0.90);
}

// ------------------------------------------------------------ scene 1

pub fn draw_scene1(c: &mut Canvas, pre: &Pre, tl: f32) {
    let accent = A1;
    let cx = PX + PW * 0.5;
    let cy = PY + PH * 0.535;
    c.panel(PX, PY, PW, PH, accent);
    c.set_clip(PX + 2.0, PY + 2.0, PW - 4.0, PH - 4.0);
    c.glow(cx, cy, 520.0, [0.06, 0.20, 0.36], 0.16);
    let prog = 0.22 + 0.72 * ease_in_out(clamp01((tl - 0.4) / 6.2));
    draw_chain(c, pre, prog, cx, cy, tl + 2.0, accent, 0.0);
    c.tag(PX + 26.0, PY + 34.0, 10.0, &pre.f_mono, "PROD_MD / 21-BEAD TRP-CAGE 1L2Y / BLIND FROM SEQUENCE", [0.72, 0.90, 1.0], 0.90);
    legend(c, pre, PX + PW - 26.0, PY + 34.0, A4, "HYDROPHOBIC", 1.0);
    legend(c, pre, PX + PW - 26.0, PY + 54.0, [0.48, 0.86, 1.0], "POLAR / GLY", 1.0);
    c.tag(PX + 26.0, PY + PH - 28.0, 10.0, &pre.f_mono, "ZERO NATIVE TERMS / DING-BULDYREV-DOKHOLYAN MOTIF WEIGHTS", [0.94, 0.84, 0.62], 0.88);
    c.reset_clip();
    c.rrect_stroke(PX, PY, PW, PH, 16.0, 1.0, accent, 0.45);

    c.panel(RX, PY, RW, PH, accent);
    panel_header(c, pre, RX, PY, RW, "BLIND PROTEIN FOLD", "PRODUCTION FORCE FIELD / EXACT FIXED-POINT MD", accent);
    let rows = [
        RowSpec { label: "KERNEL", value: "PROD_MD", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "TARGET", value: "1L2Y TRP-CAGE", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "ENSEMBLE", value: "20 SEEDS", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "KABSCH RMSD", value: "2.258 A", vcol: A4, vk: 0.98 },
        RowSpec { label: "CONTACT F1", value: "0.676", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "PRECISION / RECALL", value: "0.610 / 0.758", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "RADIUS GYRATION", value: "6.79 / 7.00 A", vcol: [0.76, 0.95, 1.0], vk: 0.95 },
        RowSpec { label: "DECOY RANK", value: "0 / 210", vcol: A4, vk: 0.98 },
        RowSpec { label: "LIVE STATE", value: "4 MiB", vcol: A4, vk: 0.98 },
    ];
    let x = RX + 36.0;
    let right = RX + RW - 36.0;
    for (i, row) in rows.iter().enumerate() {
        receipt_row(c, pre, x, right, PY + 110.0 + i as f32 * 47.0, tl, 0.40 + i as f32 * 0.26, row, accent);
    }
    let yy = PY + 552.0;
    c.text(x, yy + 16.0, 10.5, &pre.f_medium, "FOLD ENERGY", 1.2, MUTED, 0.9, Align::Left);
    c.text(right, yy + 18.0, 17.0, &pre.f_mono, "28444", 0.8, [0.80, 0.93, 1.0], 0.96, Align::Right);
    bar(c, x, yy + 30.0, right - x, 12.0, 0.86, accent, None);
    c.text(x, yy + 64.0, 10.0, &pre.f_mono, "ENERGY RANKING PICKS 2.906 A / PEARSON E-RMSD 0.916", 0.5, [0.62, 0.80, 0.94], 0.90, Align::Left);
    let chip_y = yy + 78.0;
    c.rrect(x, chip_y, right - x, 26.0, 7.0, mulc(accent, 0.10), 0.85);
    c.rrect_stroke(x, chip_y, right - x, 26.0, 7.0, 0.8, accent, 0.35);
    c.text(x + 12.0, chip_y + 17.5, 10.0, &pre.f_mono, "1L2Y / 20 RESIDUES / NO EXTERNAL LIBRARIES", 0.5, [0.84, 0.93, 1.0], 0.92, Align::Left);

    c.text(64.0, 900.0, 11.0, &pre.f_mono, "2.258 A KABSCH / F1 0.676 / R_g 6.79 A / NATIVE RANKS 0 OF 210 DECOYS", 0.6, [0.58, 0.80, 0.92], 0.88, Align::Left);
    c.text(64.0, 926.0, 10.0, &pre.f_medium, "PURE COYOTE-APPLE + RUST / BLIND FROM SEQUENCE / EXACT INTEGER KERNELS", 1.4, DIM, 0.9, Align::Left);
}

// ------------------------------------------------------------ scene 2

pub fn draw_scene2(c: &mut Canvas, pre: &Pre, tl: f32) {
    let going_back = tl >= 3.6 && tl < 7.2;
    let recovered = tl >= 7.2;
    let accent = if recovered { A3 } else if going_back { A2 } else { A4 };
    let progress = if tl < 3.6 {
        ease_in_out(tl / 3.6)
    } else if tl < 7.2 {
        ease_in_out(1.0 - (tl - 3.6) / 3.6)
    } else {
        0.0
    };
    let cx = PX + PW * 0.5;
    let cy = PY + PH * 0.535;
    c.panel(PX, PY, PW, PH, accent);
    c.set_clip(PX + 2.0, PY + 2.0, PW - 4.0, PH - 4.0);
    c.glow(cx, cy, 520.0, if going_back { [0.26, 0.10, 0.32] } else { [0.10, 0.24, 0.30] }, 0.16);
    draw_chain(c, pre, progress, cx, cy, tl + 2.0, accent, if going_back { 0.55 } else { 0.0 });
    if recovered {
        let a = 0.72 + 0.28 * pulse(tl, 1.4);
        c.tag(cx - 190.0, PY + 120.0, 11.0, &pre.f_mono, "STEP 0 / BIT-IDENTICAL / RECOVERED 1", A3, a);
    }
    let status = if recovered {
        ("STATE RECOVERED", A3)
    } else if going_back {
        ("<<< UNCALL REWIND", A2)
    } else {
        ("FORWARD >>> 2,000,000 STEPS", A4)
    };
    c.tag(PX + 26.0, PY + 34.0, 10.0, &pre.f_mono, "HP3D_ANNEAL / ANNEALED 3D LATTICE FOLDER / REVERSIBLE KERNEL", [0.95, 0.90, 0.78], 0.90);
    c.tag(PX + 26.0, PY + PH - 28.0, 10.0, &pre.f_mono, status.0, status.1, 0.92);
    c.reset_clip();
    c.rrect_stroke(PX, PY, PW, PH, 16.0, 1.0, accent, 0.45);

    c.panel(RX, PY, RW, PH, accent);
    panel_header(c, pre, RX, PY, RW, "EXACT REVERSE-TIME REWIND", "NO CHECKPOINTS / NO SAVED TRAJECTORY / COMPILER-DERIVED INVERSE", accent);
    let step_no = if tl < 3.6 {
        (tl / 3.6 * 2_000_000.0) as i64
    } else if tl < 7.2 {
        ((1.0 - (tl - 3.6) / 3.6) * 2_000_000.0) as i64
    } else {
        0
    };
    let rows_s = [
        ("REVCHECK MAX DELTA", "0.000000".to_string()),
        ("STORED SNAPSHOTS", "0".to_string()),
        ("STORED TRAJECTORY", "0 BYTES".to_string()),
        ("FORWARD STEPS", "2,000,000".to_string()),
        ("ACCEPTED MOVES", "938,064".to_string()),
        ("BEST ENERGY", "-13".to_string()),
        ("REWIND_TO_BEST", "1".to_string()),
        ("RECOVERED", if recovered { "1" } else { "..." }.to_string()),
        ("SNAPSHOTS SAVED", "0".to_string()),
    ];
    let x = RX + 36.0;
    let right = RX + RW - 36.0;
    for (i, (l, v)) in rows_s.iter().enumerate() {
        let vcol = if i == 7 {
            if recovered { A3 } else { [0.48, 0.60, 0.70] }
        } else if i == 0 || i == 1 || i == 2 || i == 6 {
            A4
        } else {
            [0.92, 0.88, 1.0]
        };
        let row = RowSpec { label: l, value: v, vcol: vcol, vk: if i == 7 && !recovered { 0.7 } else { 0.96 } };
        receipt_row(c, pre, x, right, PY + 110.0 + i as f32 * 43.0, tl, 0.30 + i as f32 * 0.22, &row, accent);
    }
    c.text(RX + RW * 0.5, PY + 524.0, 21.0, &pre.f_mono, "MAX|DELTA| = 0.000000", 0.9, [1.0, 0.86, 0.50], 0.97, Align::Center);
    let (st, stc) = if recovered {
        ("STATE RECOVERED", A3)
    } else if going_back {
        ("<<< REWIND", A2)
    } else {
        ("FORWARD >>>", A4)
    };
    c.text(x, PY + 574.0, 23.0, &pre.f_display, st, 1.3, stc, 0.97, Align::Left);
    c.text(right, PY + 574.0, 13.0, &pre.f_mono, &format!("STEP {}", step_no), 0.6, [0.74, 0.84, 0.96], 0.92, Align::Right);
    bar(c, x, PY + 594.0, right - x, 10.0, progress, stc, None);
    if recovered {
        let a = 0.75 + 0.25 * pulse(tl, 1.6);
        c.text(x, PY + 638.0, 9.5, &pre.f_mono, "UNFOLD NEEDS ONLY THE MOVE TAPE / BIT-EXACT BIRTH", 0.7, A3, a, Align::Left);
    } else {
        c.text(x, PY + 638.0, 9.5, &pre.f_mono, "UNCALL EVERY MOVE IN REVERSE ORDER / ZERO STATE LOSS", 0.7, [0.60, 0.72, 0.86], 0.88, Align::Left);
    }

    c.text(64.0, 900.0, 11.0, &pre.f_mono, "2,000,000 STEPS THERE AND BACK / BEST E -13 AT STEP 1,592,176 / FINAL E -10 / MAX DELTA 0.000000", 0.6, [0.90, 0.82, 0.66], 0.88, Align::Left);
    c.text(64.0, 926.0, 10.0, &pre.f_medium, "NO CONFORMATION WAS EVER STORED / THE UNFOLD IS THE LITERAL REVERSE OF EVERY MOVE", 1.4, DIM, 0.9, Align::Left);
}

// ------------------------------------------------------------ scene 3

fn draw_dock_pose(c: &mut Canvas, cx: f32, cy: f32, t: f32, lock: f32, accent: Col) {
    // Receptor pocket: 3 atoms in a V.
    let rec = [[-78.0f32, -26.0], [-22.0, 44.0], [34.0, -22.0]];
    let vr = t * 0.25;
    let rot = |x: f32, y: f32| -> (f32, f32) {
        let (s, c) = (vr + 0.5).sin_cos();
        (cx + x * c - y * s * 0.55, cy + x * s * 0.5 + y * c)
    };
    let mut rp = Vec::new();
    for p in &rec {
        rp.push(rot(p[0] * 2.1, p[1] * 2.1));
    }
    for i in 0..3 {
        let a = rp[i];
        c.dot(a.0, a.1, 9.0, [0.42, 0.80, 1.0], 0.95);
        for j in i + 1..3 {
            let b = rp[j];
            c.line(a.0, a.1, b.0, b.1, accent, 0.35, 2.0);
        }
    }
    // Ligand: 3 atoms approaching the pocket along 8-DOF pose.
    let p = ease_out_cubic(clamp01(lock));
    let off = (1.0 - p) * 190.0;
    let lig_pts = [[0.0f32, -34.0], [-30.0, 26.0], [34.0, 22.0]];
    let mut lp = Vec::new();
    for (k, q) in lig_pts.iter().enumerate() {
        let ang = (1.0 - p) * 0.9 + k as f32 * 0.3 + t * 0.15;
        let px = q[0] * (1.0 - 0.35 * (1.0 - p)) + off * 0.65;
        let py = q[1] * (1.0 - 0.35 * (1.0 - p)) - off * 0.62 + 22.0 * ang.sin() * (1.0 - p);
        lp.push(rot(px * 1.45, py * 1.45));
    }
    for i in 0..3 {
        let a = lp[i];
        c.dot(a.0, a.1, 7.2, if i == 0 { A4 } else { [1.0, 0.74, 0.46] }, 0.96);
        for j in i + 1..3 {
            let b = lp[j];
            c.line(a.0, a.1, b.0, b.1, A4, 0.55, 2.2);
        }
    }
    // Pocket lock ring when docked.
    if lock > 0.65 {
        let a = smoothstep(0.65, 0.95, lock);
        let pr = 0.70 + 0.30 * pulse(t, 1.6);
        c.ring(cx + 8.0, cy + 18.0, 92.0, 2.2, A3, 0.75 * a * pr);
        c.ring(cx + 8.0, cy + 18.0, 108.0 + 5.0 * pulse(t, 0.9), 1.2, A3, 0.40 * a);
    }
}

pub fn draw_scene3(c: &mut Canvas, pre: &Pre, tl: f32) {
    let accent = A2;
    let cx = PX + PW * 0.5;
    let cy = PY + PH * 0.535;
    let lock = clamp01(tl / 6.2);
    c.panel(PX, PY, PW, PH, accent);
    c.set_clip(PX + 2.0, PY + 2.0, PW - 4.0, PH - 4.0);
    c.glow(cx, cy, 500.0, [0.22, 0.10, 0.34], 0.16);
    draw_dock_pose(c, cx, cy, tl, lock, accent);
    let docked = lock > 0.8;
    if docked {
        c.tag(cx - 150.0, PY + 118.0, 10.0, &pre.f_mono, "POSE LOCKED / ENERGY DROP -1,710,220", A3, 0.92);
    }
    c.tag(PX + 26.0, PY + 34.0, 10.0, &pre.f_mono, "REVERSIBLE RECEPTOR-LIGAND DOCKING / 8-DOF POSE SPACE", [0.90, 0.80, 1.0], 0.90);
    legend(c, pre, PX + PW - 26.0, PY + 34.0, [0.42, 0.80, 1.0], "RECEPTOR", 1.0);
    legend(c, pre, PX + PW - 26.0, PY + 54.0, A4, "LIGAND", 1.0);
    c.tag(PX + 26.0, PY + PH - 28.0, 10.0, &pre.f_mono, "BLIND GARBLED SCREENING / DP BUDGET / RELEASE PROOF", [0.84, 0.76, 0.98], 0.88);
    c.reset_clip();
    c.rrect_stroke(PX, PY, PW, PH, 16.0, 1.0, accent, 0.45);

    c.panel(RX, PY, RW, PH, accent);
    panel_header(c, pre, RX, PY, RW, "BLIND DOCKING & SCREEN", "REVERSIBLE DOCKING / YAO GARBLED EVALUATION / DP", accent);
    let e = 5_966_852.0 - 1_710_220.0 * ease_out_cubic(lock);
    let rows = [
        RowSpec { label: "KERNEL", value: "DOCK / ENC_REV", vcol: [0.96, 0.88, 1.0], vk: 0.95 },
        RowSpec { label: "POSE DOFS", value: "8", vcol: [0.96, 0.88, 1.0], vk: 0.95 },
        RowSpec { label: "ENERGY START", value: "5,966,852", vcol: [0.96, 0.88, 1.0], vk: 0.95 },
        RowSpec { label: "ENERGY NOW", value: "", vcol: A4, vk: 0.98 },
        RowSpec { label: "ENERGY DROP", value: "-1,710,220", vcol: A4, vk: 0.98 },
        RowSpec { label: "RECOVERED", value: "1", vcol: [0.90, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "GATES", value: "1,247,461", vcol: [0.96, 0.88, 1.0], vk: 0.95 },
        RowSpec { label: "ENC_REV LABELS", value: "13,448,832", vcol: [0.96, 0.88, 1.0], vk: 0.95 },
        RowSpec { label: "WRONG-KEY COLLISIONS", value: "0", vcol: A4, vk: 0.98 },
    ];
    let x = RX + 36.0;
    let right = RX + RW - 36.0;
    let ev = format!("{:.0}", e);
    for (i, row) in rows.iter().enumerate() {
        if i == 3 {
            let r = RowSpec { label: row.label, value: &ev, vcol: row.vcol, vk: row.vk };
            receipt_row(c, pre, x, right, PY + 110.0 + i as f32 * 47.0, tl, 0.40 + i as f32 * 0.26, &r, accent);
        } else {
            receipt_row(c, pre, x, right, PY + 110.0 + i as f32 * 47.0, tl, 0.40 + i as f32 * 0.26, row, accent);
        }
    }
    let yy = PY + 552.0;
    c.text(x, yy + 16.0, 10.5, &pre.f_medium, "DOCKING ENERGY", 1.2, MUTED, 0.9, Align::Left);
    c.text(right, yy + 18.0, 15.0, &pre.f_mono, &format!("{:.0}", e), 0.6, [0.92, 0.86, 1.0], 0.96, Align::Right);
    bar(c, x, yy + 30.0, right - x, 12.0, 0.30 + 0.62 * ease_out_cubic(lock), accent, None);
    c.text(x, yy + 64.0, 10.0, &pre.f_mono, "DP BUDGET HELD / RELEASE PROOF PASS / 0 GARBAGE BITS", 0.5, [0.86, 0.80, 1.0], 0.90, Align::Left);
    let chip_y = yy + 78.0;
    c.rrect(x, chip_y, right - x, 26.0, 7.0, mulc(accent, 0.10), 0.85);
    c.rrect_stroke(x, chip_y, right - x, 26.0, 7.0, 0.8, accent, 0.35);
    c.text(x + 12.0, chip_y + 17.5, 10.0, &pre.f_mono, "RECEPTOR 3 ATOMS / LIGAND 3 ATOMS / BLIND POSE", 0.5, [0.90, 0.82, 1.0], 0.92, Align::Left);

    c.text(64.0, 900.0, 11.0, &pre.f_mono, "ENERGY 5,966,852 -> 4,256,632 / 1,247,461 GATES / 13,448,832 GARBLED LABELS / 0 COLLISIONS", 0.6, [0.80, 0.68, 0.96], 0.88, Align::Left);
    c.text(64.0, 926.0, 10.0, &pre.f_medium, "DOCK AND SCREEN WITHOUT REVEALING THE POSE / DIFFERENTIAL PRIVACY AUDITED", 1.4, DIM, 0.9, Align::Left);
}

// ------------------------------------------------------------ scene 4

fn draw_netlist(c: &mut Canvas, pre: &Pre, cx: f32, cy: f32, tl: f32, accent: Col) {
    // Reversible gate lattice with travelling CNOT pulses.
    let cols = 12i32;
    let rows = 7i32;
    let x0 = cx - 330.0;
    let y0 = cy - 155.0;
    let dx = 60.0f32;
    let dy = 50.0f32;
    // Wires.
    for r in 0..rows {
        let y = y0 + r as f32 * dy;
        c.add_rect(x0 - 20.0, y, (cols as f32 - 1.0) * dx + 40.0, 1.0, [0.24, 0.38, 0.50], 0.42);
    }
    for col in 0..cols {
        for r in 0..rows {
            let x = x0 + col as f32 * dx;
            let y = y0 + r as f32 * dy;
            let active = ((col as f32 * 0.7 + r as f32 * 1.3 - tl * 5.0).sin() * 0.5 + 0.5).powf(6.0);
            let cnot = (col + r) % 2 == 0;
            let colr = if cnot { accent } else { [0.52, 0.86, 1.0] };
            c.dot(x, y, if cnot { 3.6 } else { 2.5 }, colr, 0.50 + 0.50 * active);
            if r + 1 < rows {
                c.line(x, y, x, y + dy, colr, 0.16 + 0.34 * active, 1.2);
            }
        }
    }
    // Central processor block.
    let bx = cx + 60.0;
    let by = cy - 44.0;
    c.rrect(bx, by, 250.0, 88.0, 12.0, [0.02, 0.05, 0.08], 0.90);
    c.rrect_stroke(bx, by, 250.0, 88.0, 12.0, 1.2, accent, 0.75);
    c.rrect_topglow(bx, by, 250.0, 88.0, 12.0, accent, 0.20);
    c.text(bx + 125.0, by + 38.0, 15.0, &pre.f_display, "HWX / E5RT", 1.6, WHITE, 0.95, Align::Center);
    c.text(bx + 125.0, by + 64.0, 9.5, &pre.f_mono, "BARE APPLE NEURAL ENGINE", 1.0, MUTED, 0.92, Align::Center);
    // Feed lines from lattice into block.
    for k in 0..4 {
        let fy = by + 18.0 + k as f32 * 18.0;
        let phase = ((tl * 1.3 + k as f32 * 0.25) % 1.0).max(0.0);
        c.line(bx - 68.0, fy - 8.0 + k as f32 * 2.0, bx, fy, accent, 0.30, 1.2);
        c.dot(bx - 68.0 + 68.0 * phase, fy - 8.0 + k as f32 * 2.0 + 8.0 * phase, 2.6, accent, 0.95);
    }
    c.brackets(bx + 125.0, by + 44.0, 156.0, accent, 0.40, 14.0, 1.4);
    c.tag(cx - 330.0, cy + 178.0, 9.5, &pre.f_mono, "STRUCTURAL VERILOG / 1 ASSIGN PER GATE / 0 BEHAVIORAL CONSTRUCTS", [0.84, 0.94, 1.0], 0.90);
}

pub fn draw_scene4(c: &mut Canvas, pre: &Pre, tl: f32) {
    let accent = A3;
    let cx = PX + PW * 0.5;
    let cy = PY + PH * 0.535;
    c.panel(PX, PY, PW, PH, accent);
    c.set_clip(PX + 2.0, PY + 2.0, PW - 4.0, PH - 4.0);
    c.glow(cx, cy, 520.0, [0.08, 0.28, 0.20], 0.16);
    draw_netlist(c, pre, cx - 40.0, cy - 10.0, tl, accent);
    c.tag(PX + 26.0, PY + 34.0, 10.0, &pre.f_mono, "GATE-LOWERED KERNELS / SILICON PARITY / THERMODYNAMIC CERTIFICATES", [0.78, 0.96, 0.86], 0.90);
    legend(c, pre, PX + PW - 26.0, PY + 34.0, accent, "CNOT / TOFFOLI", 1.0);
    legend(c, pre, PX + PW - 26.0, PY + 54.0, [0.52, 0.86, 1.0], "REVERSIBLE WIRE", 1.0);
    c.tag(PX + 26.0, PY + PH - 28.0, 10.0, &pre.f_mono, "ZERO GARBAGE BITS / LANDAUER FLOOR 0.000E0 J / ADIABATIC RECOVERY", [0.86, 0.94, 1.0], 0.88);
    c.reset_clip();
    c.rrect_stroke(PX, PY, PW, PH, 16.0, 1.0, accent, 0.45);

    c.panel(RX, PY, RW, PH, accent);
    panel_header(c, pre, RX, PY, RW, "GATES, SILICON & ENERGY", "STRUCTURAL VERILOG / HWX-E5RT ANE / LANDAUER CERTIFICATES", accent);
    let rows = [
        RowSpec { label: "HP3D APPLY GATES", value: "4,664", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "OFF-LATTICE MD GATES", value: "20,768,432", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "MHD STEP GATES", value: "301,816", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "POLYMER STEP GATES", value: "26,541,792", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "VERILOG == VM == ANE", value: "1", vcol: A4, vk: 0.98 },
        RowSpec { label: "GARBAGE BITS MAX", value: "0", vcol: A4, vk: 0.98 },
        RowSpec { label: "LANDAUER FLOOR", value: "0.000E0 J", vcol: A4, vk: 0.98 },
        RowSpec { label: "ADIABATIC RECOVERY", value: "15.68x", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
        RowSpec { label: "ANE TRAIN LOSS", value: "0.1758 -> 0.0062", vcol: [0.84, 1.0, 0.92], vk: 0.95 },
    ];
    let x = RX + 36.0;
    let right = RX + RW - 36.0;
    for (i, row) in rows.iter().enumerate() {
        receipt_row(c, pre, x, right, PY + 110.0 + i as f32 * 47.0, tl, 0.40 + i as f32 * 0.26, row, accent);
    }
    let yy = PY + 552.0;
    c.text(x, yy + 16.0, 10.5, &pre.f_medium, "REVTRAIN RECOVERY", 1.2, MUTED, 0.9, Align::Left);
    c.text(right, yy + 18.0, 16.0, &pre.f_mono, "BIT-EXACT / 0 GARBAGE", 0.7, A3, 0.96, Align::Right);
    bar(c, x, yy + 30.0, right - x, 12.0, 0.97, accent, None);
    c.text(x, yy + 64.0, 10.0, &pre.f_mono, "4 MiB LIVE STATE / ON-CHIP ANE TRAINING / 16-STEP REVTRAIN", 0.5, [0.80, 0.94, 0.88], 0.90, Align::Left);
    let chip_y = yy + 78.0;
    c.rrect(x, chip_y, right - x, 26.0, 7.0, mulc(accent, 0.10), 0.85);
    c.rrect_stroke(x, chip_y, right - x, 26.0, 7.0, 0.8, accent, 0.35);
    c.text(x + 12.0, chip_y + 17.5, 10.0, &pre.f_mono, "ZERO PYTHON / ZERO EXTERNAL SCIENTIFIC LIBRARIES", 0.5, [0.82, 0.96, 0.88], 0.92, Align::Left);

    c.text(64.0, 900.0, 11.0, &pre.f_mono, "VERILOG == COYOTE VM == HWX ANE / GARBAGE BITS 0 / LANDAUER 0.000E0 J / RECOVERY 15.68X", 0.6, [0.72, 0.98, 0.78], 0.88, Align::Left);
    c.text(64.0, 926.0, 10.0, &pre.f_medium, "A COMPLETE PHYSICAL BLUEPRINT: FROM REVERSIBLE MD TO CERTIFIED GATES AND SILICON", 1.4, DIM, 0.9, Align::Left);
}

// ------------------------------------------------------------ intro / outro

pub fn draw_intro(c: &mut Canvas, pre: &Pre, tl: f32) {
    let p = ease_out_cubic(((tl - 0.15) / 1.0).max(0.0));
    let out = 1.0 - smoothstep(2.35, 2.95, tl);
    let cx = 960.0;
    let cy = 512.0;
    // Faint folding chain behind the title.
    let pts = chain_points(21, 0.65 + 0.15 * (tl * 0.4).sin());
    let sc = 36.0 + 4.0 * p;
    let mut prev: Option<(f32, f32, f32)> = None;
    for p3 in &pts {
        let q = rot_y(rot_x(*p3, 0.44), 0.4 + tl * 0.18);
        let persp = 5.0 / (5.0 - q[2] * 0.45);
        let cur = (cx + q[0] * sc * persp, cy - q[1] * sc * persp + 60.0, q[2]);
        if let Some(pp) = prev {
            c.line(pp.0, pp.1, cur.0, cur.1, A1, 0.20 * p * out, 2.4);
        }
        c.dot(cur.0, cur.1, 3.4, if (pts.len() % 3) == 0 { A4 } else { A1 }, 0.42 * p * out);
        prev = Some(cur);
    }
    c.glow(cx, cy - 10.0, 520.0, A1, 0.14 * p * out);
    let spacing = 26.0 - 13.0 * p;
    c.text_sh(cx, 540.0, 108.0, &pre.f_display, "ANASTASIS", spacing, WHITE, p * out, Align::Center);
    let lw = 620.0 * ease_out_cubic(((tl - 0.45) / 0.9).max(0.0));
    if lw > 1.0 {
        c.glow(cx, 578.0, lw * 0.35, A1, 0.12 * out);
        c.add_rect(cx - lw * 0.5, 576.5, lw, 1.6, A1, 0.85 * out);
        c.add_rect(cx - lw * 0.5, 576.0, lw, 0.7, lerp3(A1, [1.0, 1.0, 1.0], 0.5), 0.40 * out);
    }
    let a_sub = smoothstep(0.75, 1.45, tl) * out;
    c.text(cx, 628.0, 18.0, &pre.f_medium, "RUN A MOLECULE BACKWARD. PROVE EVERY BIT OF THE ENERGY.", 3.2, [0.80, 0.90, 1.0], 0.92 * a_sub, Align::Center);
    let a_small = smoothstep(1.15, 1.85, tl) * out;
    c.text(cx, 668.0, 11.0, &pre.f_mono, "REVERSIBLE MOLECULAR SIMULATION / COYOTE-APPLE + RUST / BARE ANE", 1.6, MUTED, 0.88 * a_small, Align::Center);
    c.text(cx, 410.0, 10.5, &pre.f_mono, "PROOF FILM", 5.0, A1, 0.80 * p * out, Align::Center);
    let a_tick = smoothstep(0.4, 1.0, tl) * out;
    for &(bx, by, sx, sy) in &[
        (cx - 560.0, 452.0, 1.0f32, 1.0f32),
        (cx + 560.0, 452.0, -1.0, 1.0),
        (cx - 560.0, 696.0, 1.0, -1.0),
        (cx + 560.0, 696.0, -1.0, -1.0),
    ] {
        let xs = if sx > 0.0 { bx } else { bx - 18.0 };
        let ys = if sy > 0.0 { by } else { by - 18.0 };
        c.add_rect(xs, by, 18.0, 1.0, A1, 0.55 * a_tick);
        c.add_rect(bx, ys, 1.0, 18.0, A1, 0.55 * a_tick);
    }
}

pub fn draw_outro(c: &mut Canvas, pre: &Pre, tl: f32) {
    let p = ease_out_cubic((tl / 0.85).max(0.0));
    let cx = 960.0;
    c.glow(cx, 300.0, 460.0, A1, 0.10 * p);
    c.text(cx, 312.0, 42.0, &pre.f_display, "RUN IT BACKWARD", 3.0, WHITE, 0.97 * p, Align::Center);
    c.text(cx, 350.0, 11.5, &pre.f_medium, "ANASTASIS / REVERSIBLE MOLECULAR SIMULATION, GATE-LOWERED AND CERTIFIED", 2.0, MUTED, 0.90 * smoothstep(0.2, 0.9, tl), Align::Center);
    let cards: [(&str, &str, Col); 6] = [
        ("MAX|DELTA|", "0.000000", A4),
        ("GARBAGE BITS", "0", A3),
        ("LANDAUER FLOOR", "0.000E0 J", A3),
        ("BLIND FOLD", "2.258 A RMSD", A1),
        ("GARBLED LABELS", "0 COLLISIONS", A2),
        ("GATE-LOWERED", "4,664 GATES", A1),
    ];
    let cw = 566.0f32;
    let ch = 126.0f32;
    let gx = 28.0f32;
    let gy = 24.0f32;
    let total_w = cw * 2.0 + gx;
    let x0 = (LW - total_w) * 0.5;
    let y0 = 404.0f32;
    for (i, &(label, value, accent)) in cards.iter().enumerate() {
        let col_i = i % 2;
        let row_i = i / 2;
        let rp = ease_out_cubic(((tl - 0.15 - i as f32 * 0.11) / 0.45).max(0.0));
        if rp <= 0.001 {
            continue;
        }
        let slide = (1.0 - rp) * 16.0;
        let x = x0 + col_i as f32 * (cw + gx);
        let y = y0 + row_i as f32 * (ch + gy) + slide;
        c.rrect(x, y, cw, ch, 14.0, [0.016, 0.030, 0.052], 0.78 * rp);
        c.rrect_topglow(x, y, cw, ch, 14.0, accent, 0.14 * rp);
        c.rrect_stroke(x, y, cw, ch, 14.0, 1.0, accent, 0.50 * rp);
        c.add_rect(x + 26.0, y + 26.0, 3.0, 16.0, accent, 0.95 * rp);
        c.text(x + 40.0, y + 39.0, 10.5, &pre.f_mono, label, 1.6, MUTED, 0.92 * rp, Align::Left);
        c.text(x + 28.0, y + 98.0, 34.0, &pre.f_display, value, 1.0, lerp3(accent, WHITE, 0.25), 0.97 * rp, Align::Left);
    }
    let pa = smoothstep(1.1, 1.7, tl);
    if pa > 0.01 {
        c.glow(cx, 878.0, 300.0, A1, 0.10 * pa);
        c.text(cx, 882.0, 14.0, &pre.f_mono, "github.com/savageAZfck/anastasis", 1.2, A1, 0.94 * pa, Align::Center);
    }
}

// ------------------------------------------------------------ chrome

pub fn draw_chrome(c: &mut Canvas, pre: &Pre, t: f32, accent: Col) {
    c.glow(70.0, 40.0, 12.0, accent, 0.55);
    c.rrect(64.0, 34.0, 10.0, 10.0, 2.5, accent, 0.95);
    c.text(86.0, 47.0, 17.0, &pre.f_display, "ANASTASIS", 1.6, WHITE, 0.95, Align::Left);
    let xw = 86.0 + pre.f_display.width(17.0, "ANASTASIS", 1.6) + 18.0;
    c.add_rect(xw, 31.0, 1.0, 18.0, [0.30, 0.42, 0.54], 0.65);
    c.text(xw + 18.0, 46.0, 10.5, &pre.f_medium, "REVERSIBLE MOLECULAR SIMULATION / RUN IT BACKWARD", 1.3, MUTED, 0.90, Align::Left);
    let secs = t.max(0.0) as u32;
    let cs = ((t.max(0.0) - secs as f32) * 100.0) as u32;
    let tc = format!("00:{:02}.{:02}", secs, cs.min(99));
    c.text(1856.0, 46.0, 11.0, &pre.f_mono, &tc, 1.0, [0.72, 0.86, 0.96], 0.90, Align::Right);
    let tw = pre.f_mono.width(11.0, &tc, 1.0);
    c.text(1856.0 - tw - 22.0, 46.0, 10.0, &pre.f_mono, "4K / 60 FPS", 1.0, DIM, 0.9, Align::Right);
    c.add_rect(64.0, 66.0, 1792.0, 0.8, [0.24, 0.36, 0.48], 0.55);

    let bounds = [(T_S1, T_S2), (T_S2, T_S3), (T_S3, T_S4), (T_S4, T_OUTRO)];
    let labels = [
        "01  BLIND FOLD",
        "02  EXACT REWIND",
        "03  BLIND DOCKING",
        "04  GATES / SILICON",
    ];
    let seg_w = 436.0f32;
    let gap = 16.0f32;
    let y = 1024.0f32;
    for i in 0..4 {
        let sx = 64.0 + i as f32 * (seg_w + gap);
        let (t0, t1) = bounds[i];
        let active = t >= t0 && t < t1;
        let done = t >= t1;
        let col = if active { accent } else if done { lerp3(accent, MUTED, 0.55) } else { [0.20, 0.30, 0.40] };
        c.rrect(sx, y, seg_w, 3.0, 1.5, col, if active { 0.95 } else { 0.55 });
        if active {
            let f = clamp01((t - t0) / (t1 - t0));
            let w = (seg_w * f).max(3.0);
            c.glow(sx + w, y + 1.5, 14.0, accent, 0.65);
            c.rrect(sx, y, w, 3.0, 1.5, accent, 1.0);
            c.rrect(sx + w - 2.0, y - 4.5, 4.0, 3.0, 1.0, [1.0, 1.0, 1.0], 0.90);
        }
        let lc = if active { accent } else if done { [0.56, 0.68, 0.80] } else { [0.34, 0.44, 0.55] };
        c.text(sx + 1.0, 1052.0, 9.5, &pre.f_medium, labels[i], 1.4, lc, if active { 0.96 } else { 0.85 }, Align::Left);
    }
    c.text(1856.0, 1052.0, 9.0, &pre.f_mono, "PROOF FILM / 40 SEC", 1.2, DIM, 0.85, Align::Right);
}

// ------------------------------------------------------------ dispatch

pub fn render_frame(c: &mut Canvas, pre: &Pre, t: f32) {
    draw_stars(c, pre, t);
    if t < T_S1 {
        draw_intro(c, pre, t);
        return;
    }
    if t < T_OUTRO {
        let (scene, tl) = if t < T_S2 {
            (1usize, t - T_S1)
        } else if t < T_S3 {
            (2usize, t - T_S2)
        } else if t < T_S4 {
            (3usize, t - T_S3)
        } else {
            (4usize, t - T_S4)
        };
        let accent = match scene {
            1 => A1,
            2 => {
                if tl >= 7.2 {
                    A3
                } else if tl >= 3.6 {
                    A2
                } else {
                    A4
                }
            }
            3 => {
                if tl > 6.2 {
                    A3
                } else {
                    A2
                }
            }
            _ => A3,
        };
        match scene {
            1 => draw_scene1(c, pre, tl),
            2 => draw_scene2(c, pre, tl),
            3 => draw_scene3(c, pre, tl),
            _ => draw_scene4(c, pre, tl),
        }
        draw_chrome(c, pre, t, accent);
    } else {
        draw_outro(c, pre, t - T_OUTRO);
    }
}
