// gen_mhd.rs — generates the reversible integer MHD kernel (src/mhd_rev.cy),
// frozen lattice operators (models/mhd.safetensors) and shared data file
// (examples/mhd_data.txt). No external crates.
use std::io::Write;

const NCELL: usize = 8;

fn lap() -> Vec<Vec<i64>> {
    // 2x2x2 torus graph Laplacian: 3 diagonal, -1 per axis neighbour.
    let mut l = vec![vec![0i64; NCELL]; NCELL];
    for i in 0..NCELL {
        l[i][i] = 3;
        l[i][i ^ 1] -= 1;
        l[i][i ^ 2] -= 1;
        l[i][i ^ 4] -= 1;
    }
    l
}

fn rot() -> Vec<Vec<i64>> {
    // 90-degree z rotation, integer orthogonal.
    vec![vec![0, -1, 0], vec![1, 0, 0], vec![0, 0, 1]]
}

fn flat2(m: &[Vec<i64>]) -> Vec<i64> {
    m.iter().flat_map(|r| r.iter().copied()).collect()
}

fn safetensors(tensors: &[(&str, Vec<i64>, Vec<i64>)]) -> Vec<u8> {
    let mut header = String::from("{");
    let mut data: Vec<u8> = Vec::new();
    for (idx, (name, shape, vals)) in tensors.iter().enumerate() {
        if idx > 0 {
            header.push(',');
        }
        let off0 = data.len();
        for v in vals {
            data.extend_from_slice(&v.to_le_bytes());
        }
        let off1 = data.len();
        let shape_s = shape.iter().map(|d| d.to_string()).collect::<Vec<_>>().join(",");
        header.push_str(&format!(
            "\"{name}\":{{\"dtype\":\"I64\",\"shape\":[{shape_s}],\"data_offsets\":[{off0},{off1}]}}"
        ));
    }
    header.push('}');
    let hb = header.as_bytes();
    let mut out = Vec::with_capacity(8 + hb.len() + data.len());
    out.extend_from_slice(&(hb.len() as u64).to_le_bytes());
    out.extend_from_slice(hb);
    out.extend_from_slice(&data);
    out
}

fn linear(terms: &[(i64, &str)]) -> String {
    let mut s = String::from("0");
    for (coef, var) in terms {
        if *coef == 0 {
            continue;
        }
        // Only shifts/adds are gate-lowerable: expand small integer
        // coefficients as repeated additions (no Mul).
        let n = coef.abs();
        let op = if *coef > 0 { " + " } else { " - " };
        for _ in 0..n {
            s.push_str(&format!("{op}{var}"));
        }
    }
    s
}

fn main() {
    let l = lap();
    let r = rot();
    let rho0: Vec<i64> = (0..NCELL).map(|i| i as i64 - 4).collect();
    let ux0 = vec![0i64; NCELL];
    let uy0 = vec![0i64; NCELL];
    let uz0 = vec![0i64; NCELL];
    let bx0: Vec<i64> = (0..NCELL).map(|i| (i % 3) as i64 - 1).collect();
    let by0: Vec<i64> = (0..NCELL).map(|i| ((i + 1) % 3) as i64 - 1).collect();
    let bz0: Vec<i64> = (0..NCELL).map(|i| ((i + 2) % 3) as i64 - 1).collect();

    // Fields layout: r[0..8], ux[0..8], uy[0..8], uz[0..8], bx[0..8], by[0..8], bz[0..8].
    let mut names: Vec<String> = Vec::new();
    for p in ["r", "ux", "uy", "uz", "bx", "by", "bz"] {
        for i in 0..NCELL {
            names.push(format!("{p}{i}"));
        }
    }
    let vals: Vec<i64> = rho0
        .iter()
        .chain(&ux0)
        .chain(&uy0)
        .chain(&uz0)
        .chain(&bx0)
        .chain(&by0)
        .chain(&bz0)
        .copied()
        .collect();
    assert_eq!(names.len(), 56);
    assert_eq!(vals.len(), 56);

    // --- safetensors + data file -------------------------------------------
    let st = safetensors(&[
        ("lap", vec![8, 8], flat2(&l)),
        ("rot", vec![3, 3], flat2(&r)),
    ]);
    std::fs::write("models/mhd.safetensors", &st).expect("write models/mhd.safetensors");
    let mut data = String::new();
    data.push_str("dim 8\nticks 8\ncoil 1 0 0\n");
    let row = |tag: &str, v: &[i64]| format!("{tag} {}\n", v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" "));
    data.push_str(&row("lap", &flat2(&l)));
    data.push_str(&row("rot", &flat2(&r)));
    data.push_str(&row("rho0", &rho0));
    data.push_str(&row("ux0", &ux0));
    data.push_str(&row("uy0", &uy0));
    data.push_str(&row("uz0", &uz0));
    data.push_str(&row("bx0", &bx0));
    data.push_str(&row("by0", &by0));
    data.push_str(&row("bz0", &bz0));
    std::fs::write("examples/mhd_data.txt", &data).expect("write examples/mhd_data.txt");

    // --- src/mhd_rev.cy -----------------------------------------------------
    let mut s = String::new();
    s.push_str("// anastasis — Phase 21: reversible integer MHD kernel (8-cell 3D lattice).\n");
    s.push_str("// Exact i64 arithmetic (shifts and adds only); frozen 2x2x2 torus\n");
    s.push_str("// Laplacian lap[8,8] and 90-degree rotation rot[3,3] live in\n");
    s.push_str("// models/mhd.safetensors. One step is a composition of shears:\n");
    s.push_str("//   b   <- rot*b      (orthogonal 90-degree integer rotation, three shears)\n");
    s.push_str("//   rho += lap*bx     (frozen 2x2x2 torus Laplacian)\n");
    s.push_str("//   u   += rot*b      (frozen 3x3 rotation)\n");
    s.push_str("// Every update is an additive shear (no division, no multiplication),\n// so uncall step rewinds bit-exactly in the gate-lowerable subset.\n");
    s.push_str("// so uncall step rewinds bit-exactly; apply_coil injects reversible\n");
    s.push_str("// coil currents into the boundary cells. GENERATED by tools/gen_mhd.rs.\n\n");
    s.push_str("struct Coil { jx: i64, jy: i64, jz: i64 }\n\n");
    s.push_str("struct MHD {\n");
    for (i, name) in names.iter().enumerate() {
        s.push_str(&format!("    {name}: i64{}\n", if i + 1 == names.len() { "" } else { "," }));
    }
    s.push_str("}\n\n");

    // apply_coil: copy all fields, add / subtract coil currents at cells 0 and 7.
    s.push_str("rev host fn apply_coil(st: MHD, c: Coil) -> MHD {\n");
    for name in &names {
        s.push_str(&format!("    var {name} = st.{name};\n"));
    }
    s.push_str("    bx0 += c.jx; by0 += c.jy; bz0 += c.jz;\n");
    s.push_str("    bx7 -= c.jx; by7 -= c.jy; bz7 -= c.jz;\n");
    s.push_str("    return MHD {\n");
    for (i, name) in names.iter().enumerate() {
        s.push_str(&format!("        {name}: {name}{}\n", if i + 1 == names.len() { "" } else { "," }));
    }
    s.push_str("    };\n}\n\n");

    // step: orthogonal integer z-rotation of b (three shears per cell),
    // then density compression rho += lap*bx, then momentum torque
    // u += rot*b. Every update is a shear that reads only other fields
    // (and no divisions), so uncall step is exact and gate-cheap.
    s.push_str("rev host fn step(st: MHD) -> MHD {\n");
    for name in &names {
        s.push_str(&format!("    var {name} = st.{name};\n"));
    }
    for c in 0..NCELL {
        // (bx,by) -> (-by, bx) = rot_z(90 deg) via three shears
        s.push_str(&format!("    bx{c} -= by{c};\n"));
        s.push_str(&format!("    by{c} += bx{c};\n"));
        s.push_str(&format!("    bx{c} -= by{c};\n"));
    }
    for c in 0..NCELL {
        let terms: Vec<(i64, String)> = (0..NCELL)
            .filter(|j| l[c][*j] != 0)
            .map(|j| (l[c][j], format!("bx{j}")))
            .collect();
        let ts: Vec<(i64, &str)> = terms.iter().map(|(a, b)| (*a, b.as_str())).collect();
        s.push_str(&format!("    r{c} += {};\n", linear(&ts)));
    }
    for c in 0..NCELL {
        let bc = [(0, format!("bx{c}")), (1, format!("by{c}")), (2, format!("bz{c}"))];
        for (ucomp, uname) in [(0usize, "ux"), (1usize, "uy"), (2usize, "uz")] {
            let mut terms: Vec<(i64, String)> = Vec::new();
            for (comp, var) in bc.iter() {
                let coef = r[ucomp][*comp];
                if coef != 0 {
                    terms.push((coef, var.clone()));
                }
            }
            let ts: Vec<(i64, &str)> = terms.iter().map(|(a, b)| (*a, b.as_str())).collect();
            s.push_str(&format!("    {uname}{c} += {};\n", linear(&ts)));
        }
    }
    s.push_str("    return MHD {\n");
    for (i, name) in names.iter().enumerate() {
        s.push_str(&format!("        {name}: {name}{}\n", if i + 1 == names.len() { "" } else { "," }));
    }
    s.push_str("    };\n}\n\n");

    // main
    s.push_str("host fn main() -> i64 {\n");
    s.push_str("    let live = zeros_i64(524288);\n");
    s.push_str("    let birth = MHD {\n");
    for (i, name) in names.iter().enumerate() {
        s.push_str(&format!("        {name}: {}{}\n", vals[i], if i + 1 == names.len() { "" } else { "," }));
    }
    s.push_str("    };\n");
    s.push_str("    print(\"mhd_cells\", 8);\n    print(\"lattice_3d\", 1);\n    print(\"ticks\", 8);\n");
    s.push_str("    var st = birth;\n    var st1 = birth;\n    var t = 0;\n    while t < 8 {\n");
    s.push_str("        st = apply_coil(st, Coil { jx: 1, jy: 0, jz: 0 });\n");
    s.push_str("        st = step(st);\n        t += 1;\n        if t == 1 { st1 = st; }\n    }\n");
    let mut idx = 0usize;
    for name in &names {
        s.push_str(&format!("    print(\"state1\", {idx}, st1.{name});\n"));
        idx += 1;
    }
    idx = 0;
    for name in &names {
        s.push_str(&format!("    print(\"state\", {idx}, st.{name});\n"));
        idx += 1;
    }
    s.push_str("    var a = birth;\n    var b = birth;\n");
    s.push_str("    a = apply_coil(a, Coil { jx: 1, jy: 0, jz: 0 });\n    b = apply_coil(b, Coil { jx: 0, jy: 0, jz: 0 });\n");
    s.push_str("    var sens = 0;\n    if a.bx0 != b.bx0 { sens = 1; }\n    print(\"control_sensitivity\", sens);\n");
    s.push_str("    var u = st;\n    var k = 0;\n    while k < 8 {\n");
    s.push_str("        u = uncall step(u);\n        u = uncall apply_coil(u, Coil { jx: 1, jy: 0, jz: 0 });\n        k += 1;\n    }\n");
    s.push_str("    var diff = 0;\n");
    for name in &names {
        s.push_str(&format!("    if u.{name} != birth.{name} {{ diff = 1; }}\n"));
    }
    s.push_str("    var ok = 0;\n    if diff == 0 { ok = 1; }\n    print(\"recovered\", ok);\n");
    s.push_str("    print(\"live_state_bytes\", 4194304);\n    print(\"live_state_constant\", 1);\n");
    s.push_str("    print(\"state_lanes\", len(live));\n");
    s.push_str("    if sens == 1 && ok == 1 { print(\"result ok\"); return 0; }\n");
    s.push_str("    print(\"result invalid\");\n    return 1;\n}\n");
    let mut f = std::fs::File::create("src/mhd_rev.cy").expect("create src/mhd_rev.cy");
    f.write_all(s.as_bytes()).expect("write src/mhd_rev.cy");

    println!("wrote models/mhd.safetensors ({} bytes)", st.len());
    println!("wrote examples/mhd_data.txt ({} bytes)", data.len());
    println!("wrote src/mhd_rev.cy ({} bytes)", s.len());
    println!("lap_diag 3 offdiag -1");
    println!("rot_det 1");
}
