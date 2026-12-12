// tools/gen_offlattice_tensor.cy — Phase 11: emit the tensor off-lattice model.
//
//   bin/anastasis gen11        (20-residue 1L2Y tensor model)
//   bin/anastasis gen13        (12-residue model — n-generic)
//
// Reads a job file (gen_offlattice_tensor_job.txt: input, model output,
// data output) naming a normalized coordinate input such as
// `examples/offlattice_1l2y.input`, and emits the tensor model plus the
// packed term tensors for safetensors packing. The same generator
// serves any residue count n >= 4.
//
// The emitted model carries the SAME force field as Phase 10 in two layouts:
//
//   1. `rev host fn step(Off)` — the exact reversible core on scalar struct
//      fields. This is the gate-lowerable rung: revcheck proves
//      inv∘f = id, rev_emit lowers it to NOT/CNOT/Toffoli with zero
//      garbage. Integer add/sub/shift only — no float, sqrt, division,
//      multiplier, or clamp in the kernel.
//
//   2. The tensor kernel (`force_t`/`step_t`/`unstep_t`) — the same
//      velocity Verlet over a flat row-major state [pos(3n) | vel(3n)]
//      driven by packed parameter tensors (pairs/rest/ttype/gains flat
//      [i64] lists, identically packed in models/*.safetensors). This is
//      the ANE-facing layout: fixed-shape tensors, term-parallel force
//      evaluation, no per-atom scalar wiring.
//
// `main` runs both layouts 16 steps, proves them bitwise identical
// (tensor_equiv_max_delta 0), and rewinds both exactly.
//
// Pure Coyote. No Python, no external library, no float in the kernel.

cap fs

// --- parsing helpers --------------------------------------------------------

host fn trim(s: str) -> str {
    var a = 0;
    var b = len(s);
    while a < b && slice_str(s, a, a + 1) == " " { a += 1; }
    while b > a && slice_str(s, b - 1, b) == " " { b -= 1; }
    return slice_str(s, a, b);
}

host fn token(s: str, k: i64) -> str {
    let p = split(s, " ");
    if k < len(p) { return p[k]; }
    return "";
}

host fn prefix(s: str, p: str) -> i64 {
    if len(s) < len(p) { return 0; }
    if slice_str(s, 0, len(p)) == p { return 1; }
    return 0;
}

// Integer tokens must be [-]digits only: parse_num yields NaN on
// garbage, which would silently cast to 0 — reject instead.
host fn is_int_token(s: str) -> i64 {
    if len(s) == 0 { return 0; }
    var i = 0;
    if slice_str(s, 0, 1) == "-" { i = 1; }
    if i >= len(s) { return 0; }
    while i < len(s) {
        let c = slice_str(s, i, i + 1);
        if c != "0" && c != "1" && c != "2" && c != "3" && c != "4"
            && c != "5" && c != "6" && c != "7" && c != "8" && c != "9" { return 0; }
        i += 1;
    }
    return 1;
}

host fn isqrt(v: i64) -> i64 {
    if v <= 0 { return 0; }
    var x = v;
    var y = (x + 1) / 2;
    while y < x {
        x = y;
        y = (x + v / x) / 2;
    }
    return x;
}

// --- residue chemistry ------------------------------------------------------

host fn is_hydrophobic(c: str) -> i64 {
    if c == "A" { return 1; }
    if c == "V" { return 1; }
    if c == "I" { return 1; }
    if c == "L" { return 1; }
    if c == "M" { return 1; }
    if c == "F" { return 1; }
    if c == "Y" { return 1; }
    if c == "W" { return 1; }
    return 0;
}

// HP/MJ-style contact strength: hydrophobic core strongest, mixed weak,
// polar neutral.
host fn contact_weight(a: str, b: str) -> i64 {
    let ha = is_hydrophobic(a);
    let hb = is_hydrophobic(b);
    if ha == 1 {
        if hb == 1 { return 3; }
        return 1;
    }
    if hb == 1 { return 1; }
    return 0;
}

host fn d2(a: i64, b: i64, xs: [i64], ys: [i64], zs: [i64]) -> i64 {
    let dx = xs[a] - xs[b];
    let dy = ys[a] - ys[b];
    let dz = zs[a] - zs[b];
    return dx * dx + dy * dy + dz * dz;
}

// --- source fragments -------------------------------------------------------

host fn ashr(e: str, k: i64) -> str {
    return "(shr(" + e + ", " + str(k) + ") - shl(shr(" + e + ", 63), " + str(64 - k) + "))";
}

// gain > 0: arithmetic shift right; gain < 0: shift left; 0: identity.
host fn gain(e: str, g: i64) -> str {
    if g == 0 { return "(" + e + ")"; }
    if g > 0 { return ashr(e, g); }
    return "shl(" + e + ", " + str(0 - g) + ")";
}

host fn array_literal(v: str, n: i64) -> str {
    var s = "[";
    var i = 0;
    while i < n {
        if i > 0 { s = s + ", "; }
        s = s + "st." + v + str(i);
        i += 1;
    }
    return s + "]";
}

host fn int_array(vals: [i64]) -> str {
    var s = "[";
    var i = 0;
    while i < len(vals) {
        if i > 0 { s = s + ", "; }
        s = s + str(vals[i]);
        i += 1;
    }
    return s + "]";
}

host fn struct_body(n: i64) -> str {
    var s = "struct Off {\n";
    var i = 0;
    while i < n {
        s = s + "    x" + str(i) + ": i64,\n";
        s = s + "    y" + str(i) + ": i64,\n";
        s = s + "    z" + str(i) + ": i64,\n";
        s = s + "    vx" + str(i) + ": i64,\n";
        s = s + "    vy" + str(i) + ": i64,\n";
        s = s + "    vz" + str(i) + ": i64,\n";
        i += 1;
    }
    return s + "}\n\n";
}

host fn unpack(n: i64) -> str {
    var s = "";
    var i = 0;
    while i < n {
        s = s + "    var x" + str(i) + " = st.x" + str(i) + ";\n";
        s = s + "    var y" + str(i) + " = st.y" + str(i) + ";\n";
        s = s + "    var z" + str(i) + " = st.z" + str(i) + ";\n";
        s = s + "    var vx" + str(i) + " = st.vx" + str(i) + ";\n";
        s = s + "    var vy" + str(i) + " = st.vy" + str(i) + ";\n";
        s = s + "    var vz" + str(i) + " = st.vz" + str(i) + ";\n";
        i += 1;
    }
    return s;
}

host fn repack(n: i64) -> str {
    var s = "    return Off {\n";
    var i = 0;
    while i < n {
        s = s + "        x" + str(i) + ": x" + str(i) + ", y" + str(i) + ": y" + str(i)
            + ", z" + str(i) + ": z" + str(i) + ",\n";
        s = s + "        vx" + str(i) + ": vx" + str(i) + ", vy" + str(i) + ": vy" + str(i)
            + ", vz" + str(i) + ": vz" + str(i) + ",\n";
        i += 1;
    }
    return s + "    };\n";
}

host fn spring_terms(ti: [i64], tj: [i64], tx: [i64], ty: [i64], tz: [i64],
                     g: i64, label: str) -> str {
    var s = "";
    var k = 0;
    while k < len(ti) {
        let i = ti[k];
        let j = tj[k];
        let ax = gain("((x" + str(j) + " - x" + str(i) + ") - (" + str(tx[k]) + "))", g);
        let ay = gain("((y" + str(j) + " - y" + str(i) + ") - (" + str(ty[k]) + "))", g);
        let az = gain("((z" + str(j) + " - z" + str(i) + ") - (" + str(tz[k]) + "))", g);
        s = s + "    // " + label + " " + str(i) + "-" + str(j) + "\n";
        s = s + "    vx" + str(i) + " += " + ax + ";\n";
        s = s + "    vy" + str(i) + " += " + ay + ";\n";
        s = s + "    vz" + str(i) + " += " + az + ";\n";
        s = s + "    vx" + str(j) + " -= " + ax + ";\n";
        s = s + "    vy" + str(j) + " -= " + ay + ";\n";
        s = s + "    vz" + str(j) + " -= " + az + ";\n";
        k += 1;
    }
    return s;
}

host fn drift_block(n: i64, sh: i64) -> str {
    var s = "";
    var i = 0;
    while i < n {
        s = s + "    x" + str(i) + " += " + ashr("vx" + str(i), sh) + ";\n";
        s = s + "    y" + str(i) + " += " + ashr("vy" + str(i), sh) + ";\n";
        s = s + "    z" + str(i) + " += " + ashr("vz" + str(i), sh) + ";\n";
        i += 1;
    }
    return s;
}

host fn kick(n: i64,
             bi: [i64], bj: [i64], brx: [i64], bry: [i64], brz: [i64],
             ai: [i64], aj: [i64], arx: [i64], ary: [i64], arz: [i64],
             di: [i64], dj: [i64], drx: [i64], dry: [i64], drz: [i64],
             ci: [i64], cj: [i64], crx: [i64], cry: [i64], crz: [i64],
             bond_g: i64, angle_g: i64, dih_g: i64, cont_g: i64) -> str {
    var s = "    // half kick\n";
    s = s + spring_terms(bi, bj, brx, bry, brz, bond_g, "bond");
    s = s + spring_terms(ai, aj, arx, ary, arz, angle_g, "angle");
    s = s + spring_terms(di, dj, drx, dry, drz, dih_g, "dihedral");
    s = s + spring_terms(ci, cj, crx, cry, crz, cont_g, "contact");
    return s;
}

host fn init_literal(n: i64, xs: [i64], ys: [i64], zs: [i64]) -> str {
    var s = "    var st = Off {\n";
    var i = 0;
    while i < n {
        s = s + "        x" + str(i) + ": " + str(xs[i]) + ", y" + str(i) + ": " + str(ys[i])
            + ", z" + str(i) + ": " + str(zs[i]) + ",\n";
        s = s + "        vx" + str(i) + ": 0, vy" + str(i) + ": 0, vz" + str(i) + ": 0,\n";
        i += 1;
    }
    return s + "    };\n";
}

host fn verify_recovery(n: i64, xs: [i64], ys: [i64], zs: [i64]) -> str {
    var s = "    var ok = 1;\n";
    var i = 0;
    while i < n {
        s = s + "    if st.x" + str(i) + " != " + str(xs[i]) + " { ok = 0; }\n";
        s = s + "    if st.y" + str(i) + " != " + str(ys[i]) + " { ok = 0; }\n";
        s = s + "    if st.z" + str(i) + " != " + str(zs[i]) + " { ok = 0; }\n";
        s = s + "    if st.vx" + str(i) + " != 0 { ok = 0; }\n";
        s = s + "    if st.vy" + str(i) + " != 0 { ok = 0; }\n";
        s = s + "    if st.vz" + str(i) + " != 0 { ok = 0; }\n";
        i += 1;
    }
    return s;
}

// --- energy (host-side diagnostic; multiplication is fine here) ------------

host fn energy_terms(ti: str, tj: str, tx: str, ty: str, tz: str,
                     w: i64, sh: i64) -> str {
    var s = "    var k = 0;\n";
    s = s + "    while k < len(" + ti + ") {\n";
    s = s + "        let ax = xs[" + tj + "[k]] - xs[" + ti + "[k]] - " + tx + "[k];\n";
    s = s + "        let ay = ys[" + tj + "[k]] - ys[" + ti + "[k]] - " + ty + "[k];\n";
    s = s + "        let az = zs[" + tj + "[k]] - zs[" + ti + "[k]] - " + tz + "[k];\n";
    s = s + "        e += shr(" + str(w) + " * (ax * ax + ay * ay + az * az), " + str(sh) + ");\n";
    s = s + "        k += 1;\n";
    s = s + "    }\n";
    return s;
}

host fn energy_fn(n: i64,
                  bi: [i64], bj: [i64], brx: [i64], bry: [i64], brz: [i64],
                  ai: [i64], aj: [i64], arx: [i64], ary: [i64], arz: [i64],
                  di: [i64], dj: [i64], drx: [i64], dry: [i64], drz: [i64],
                  ci: [i64], cj: [i64], crx: [i64], cry: [i64], crz: [i64],
                  bond_g: i64, angle_g: i64, dih_g: i64, cont_g: i64) -> str {
    var s = "host fn energy(st: Off) -> i64 {\n";
    s = s + "    var xs: [i64] = " + array_literal("x", n) + ";\n";
    s = s + "    var ys: [i64] = " + array_literal("y", n) + ";\n";
    s = s + "    var zs: [i64] = " + array_literal("z", n) + ";\n";
    s = s + "    var bi: [i64] = " + int_array(bi) + ";\n";
    s = s + "    var bj: [i64] = " + int_array(bj) + ";\n";
    s = s + "    var brx: [i64] = " + int_array(brx) + ";\n";
    s = s + "    var bry: [i64] = " + int_array(bry) + ";\n";
    s = s + "    var brz: [i64] = " + int_array(brz) + ";\n";
    s = s + "    var ai: [i64] = " + int_array(ai) + ";\n";
    s = s + "    var aj: [i64] = " + int_array(aj) + ";\n";
    s = s + "    var arx: [i64] = " + int_array(arx) + ";\n";
    s = s + "    var ary: [i64] = " + int_array(ary) + ";\n";
    s = s + "    var arz: [i64] = " + int_array(arz) + ";\n";
    s = s + "    var di: [i64] = " + int_array(di) + ";\n";
    s = s + "    var dj: [i64] = " + int_array(dj) + ";\n";
    s = s + "    var drx: [i64] = " + int_array(drx) + ";\n";
    s = s + "    var dry: [i64] = " + int_array(dry) + ";\n";
    s = s + "    var drz: [i64] = " + int_array(drz) + ";\n";
    s = s + "    var ci: [i64] = " + int_array(ci) + ";\n";
    s = s + "    var cj: [i64] = " + int_array(cj) + ";\n";
    s = s + "    var crx: [i64] = " + int_array(crx) + ";\n";
    s = s + "    var cry: [i64] = " + int_array(cry) + ";\n";
    s = s + "    var crz: [i64] = " + int_array(crz) + ";\n";
    s = s + "    var e = 0;\n";
    s = s + energy_terms("bi", "bj", "brx", "bry", "brz", shl(1, 0 - bond_g), 10);
    s = s + energy_terms("ai", "aj", "arx", "ary", "arz", shl(1, 0 - angle_g), 10);
    s = s + energy_terms("di", "dj", "drx", "dry", "drz", shl(1, 0 - dih_g), 10);
    s = s + energy_terms("ci", "cj", "crx", "cry", "crz", shl(1, 0 - cont_g), 10);
    s = s + "    return e;\n";
    s = s + "}\n\n";
    return s;
}

// --- tensor kernel (flat state, packed parameter tensors) -------------------
//
// State: [pos(3n) | vel(3n)] row-major, the [20,3] position/velocity tensors
// flattened. Parameters are the packed term tensors: pairs[k] = (i, j),
// rest[k] = rest vector, ttype[k] in {0 bond, 1 angle, 2 dihedral,
// 3 contact}, gains[t] the signed shift gain per family. The identical
// numbers are packed in models/offlattice_*.safetensors (I64, row-major).
//
// force_t evaluates every spring term against pos and scatter-adds the
// impulse ±gain·(pos_j − pos_i − rest). step_t is velocity Verlet:
// half-kick → drift (arithmetic >> 5) → half-kick. unstep_t is its exact
// inverse: un-kick at pos′, un-drift, un-kick at pos — recomputing each
// force from the positions it acts on, Bennett-style.

host fn tensor_kernel() -> str {
    var s = "// --- tensor kernel: flat state, packed parameter tensors --------------\n";
    s = s + "host fn ashr5(v: i64) -> i64 {\n";
    s = s + "    return shr(v, 5) - shl(shr(v, 63), 59);\n";
    s = s + "}\n\n";
    s = s + "host fn force_t(pos: [i64], pairs: [i64], rest: [i64], ttype: [i64], gains: [i64]) -> [i64] {\n";
    s = s + "    var f: [i64] = [];\n";
    s = s + "    var m = 0;\n";
    s = s + "    while m < len(pos) { push(f, 0); m += 1; }\n";
    s = s + "    var k = 0;\n";
    s = s + "    while k < len(ttype) {\n";
    s = s + "        let i = pairs[k * 2];\n";
    s = s + "        let j = pairs[k * 2 + 1];\n";
    s = s + "        let g = gains[ttype[k]];\n";
    s = s + "        var c = 0;\n";
    s = s + "        while c < 3 {\n";
    s = s + "            let d = pos[j * 3 + c] - pos[i * 3 + c] - rest[k * 3 + c];\n";
    s = s + "            var fc = 0;\n";
    s = s + "            if g < 0 { fc = shl(d, 0 - g); }\n";
    s = s + "            else { if g > 0 { fc = shr(d, g) - shl(shr(d, 63), 64 - g); } }\n";
    s = s + "            f[i * 3 + c] = f[i * 3 + c] + fc;\n";
    s = s + "            f[j * 3 + c] = f[j * 3 + c] - fc;\n";
    s = s + "            c += 1;\n";
    s = s + "        }\n";
    s = s + "        k += 1;\n";
    s = s + "    }\n";
    s = s + "    return f;\n";
    s = s + "}\n\n";
    s = s + "host fn pack_state(pos: [i64], vel: [i64]) -> [i64] {\n";
    s = s + "    var acc: [i64] = [];\n";
    s = s + "    var i = 0;\n";
    s = s + "    while i < len(pos) { push(acc, pos[i]); i += 1; }\n";
    s = s + "    i = 0;\n";
    s = s + "    while i < len(vel) { push(acc, vel[i]); i += 1; }\n";
    s = s + "    return acc;\n";
    s = s + "}\n\n";
    s = s + "host fn step_t(st: [i64], pairs: [i64], rest: [i64], ttype: [i64], gains: [i64]) -> [i64] {\n";
    s = s + "    let half = len(st) / 2;\n";
    s = s + "    var pos: [i64] = [];\n";
    s = s + "    var vel: [i64] = [];\n";
    s = s + "    var i = 0;\n";
    s = s + "    while i < half {\n";
    s = s + "        push(pos, st[i]);\n";
    s = s + "        push(vel, st[half + i]);\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    let f0 = force_t(pos, pairs, rest, ttype, gains);\n";
    s = s + "    var v1: [i64] = [];\n";
    s = s + "    i = 0;\n";
    s = s + "    while i < half {\n";
    s = s + "        push(v1, vel[i] + f0[i]);\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    var p2: [i64] = [];\n";
    s = s + "    i = 0;\n";
    s = s + "    while i < half {\n";
    s = s + "        push(p2, pos[i] + ashr5(v1[i]));\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    let f1 = force_t(p2, pairs, rest, ttype, gains);\n";
    s = s + "    var v2: [i64] = [];\n";
    s = s + "    i = 0;\n";
    s = s + "    while i < half {\n";
    s = s + "        push(v2, v1[i] + f1[i]);\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    return pack_state(p2, v2);\n";
    s = s + "}\n\n";
    s = s + "host fn unstep_t(st: [i64], pairs: [i64], rest: [i64], ttype: [i64], gains: [i64]) -> [i64] {\n";
    s = s + "    let half = len(st) / 2;\n";
    s = s + "    var pos: [i64] = [];\n";
    s = s + "    var vel: [i64] = [];\n";
    s = s + "    var i = 0;\n";
    s = s + "    while i < half {\n";
    s = s + "        push(pos, st[i]);\n";
    s = s + "        push(vel, st[half + i]);\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    let f1 = force_t(pos, pairs, rest, ttype, gains);\n";
    s = s + "    var v1: [i64] = [];\n";
    s = s + "    i = 0;\n";
    s = s + "    while i < half {\n";
    s = s + "        push(v1, vel[i] - f1[i]);\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    var p1: [i64] = [];\n";
    s = s + "    i = 0;\n";
    s = s + "    while i < half {\n";
    s = s + "        push(p1, pos[i] - ashr5(v1[i]));\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    let f0 = force_t(p1, pairs, rest, ttype, gains);\n";
    s = s + "    var v0: [i64] = [];\n";
    s = s + "    i = 0;\n";
    s = s + "    while i < half {\n";
    s = s + "        push(v0, v1[i] - f0[i]);\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    return pack_state(p1, v0);\n";
    s = s + "}\n\n";
    return s;
}

// --- tensor <-> scalar glue ---------------------------------------------------

host fn pack_t(n: i64) -> str {
    var s = "host fn pack_t(st: [i64]) -> Off {\n";
    s = s + "    return Off {\n";
    var i = 0;
    while i < n {
        s = s + "        x" + str(i) + ": st[" + str(i * 3) + "], y" + str(i) + ": st[" + str(i * 3 + 1)
            + "], z" + str(i) + ": st[" + str(i * 3 + 2) + "],\n";
        s = s + "        vx" + str(i) + ": st[" + str(3 * n + i * 3) + "], vy" + str(i) + ": st[" + str(3 * n + i * 3 + 1)
            + "], vz" + str(i) + ": st[" + str(3 * n + i * 3 + 2) + "],\n";
        i += 1;
    }
    s = s + "    };\n";
    s = s + "}\n\n";
    return s;
}

host fn unpack_t(n: i64) -> str {
    var s = "host fn unpack_t(st: Off) -> [i64] {\n";
    s = s + "    var acc: [i64] = [];\n";
    var i = 0;
    while i < n {
        s = s + "    push(acc, st.x" + str(i) + ");\n";
        s = s + "    push(acc, st.y" + str(i) + ");\n";
        s = s + "    push(acc, st.z" + str(i) + ");\n";
        i += 1;
    }
    i = 0;
    while i < n {
        s = s + "    push(acc, st.vx" + str(i) + ");\n";
        s = s + "    push(acc, st.vy" + str(i) + ");\n";
        s = s + "    push(acc, st.vz" + str(i) + ");\n";
        i += 1;
    }
    s = s + "    return acc;\n";
    s = s + "}\n\n";
    return s;
}

// --- whole model --------------------------------------------------------------

host fn body11(n: i64, seq: str, xs: [i64], ys: [i64], zs: [i64],
               bi: [i64], bj: [i64], brx: [i64], bry: [i64], brz: [i64],
               ai: [i64], aj: [i64], arx: [i64], ary: [i64], arz: [i64],
               di: [i64], dj: [i64], drx: [i64], dry: [i64], drz: [i64],
               ci: [i64], cj: [i64], crx: [i64], cry: [i64], crz: [i64],
               ti: [i64], tj: [i64], trx: [i64], try_: [i64], trz: [i64], ttype: [i64],
               steps: i64) -> str {
    let bond_g = -2;
    let angle_g = -2;
    let dih_g = -1;
    let cont_g = -1;
    let drift_sh = 5;
    let nterms = len(ti);

    // flat parameter tensors (row-major flattening of the safetensors)
    var fpairs: [i64] = [];
    var frest: [i64] = [];
    var k = 0;
    while k < nterms {
        push(fpairs, ti[k]);
        push(fpairs, tj[k]);
        push(frest, trx[k]);
        push(frest, try_[k]);
        push(frest, trz[k]);
        k += 1;
    }
    var fgains: [i64] = [];
    push(fgains, bond_g);
    push(fgains, angle_g);
    push(fgains, dih_g);
    push(fgains, cont_g);

    // flat initial state [pos | vel]
    var tinit: [i64] = [];
    var i = 0;
    while i < n {
        push(tinit, xs[i]);
        push(tinit, ys[i]);
        push(tinit, zs[i]);
        i += 1;
    }
    i = 0;
    while i < 3 * n {
        push(tinit, 0);
        i += 1;
    }

    var s = "// anastasis — Phase 11: tensor off-lattice protein MD.\n";
    s = s + "//\n";
    s = s + "// " + str(n) + " residues, sequence " + seq + ".\n";
    s = s + "// Exact Q-format integer velocity Verlet in two provably identical\n";
    s = s + "// layouts over one force field (" + str(nterms) + " packed spring terms):\n";
    s = s + "//   1. `rev host fn step(Off)` — scalar struct-field core; revcheck\n";
    s = s + "//      proves inv∘f = id and rev_emit lowers it to NOT/CNOT/Toffoli\n";
    s = s + "//      with zero garbage.\n";
    s = s + "//   2. The tensor kernel (force_t/step_t/unstep_t) — flat row-major\n";
    s = s + "//      state [pos(3n) | vel(3n)] driven by packed parameter tensors\n";
    s = s + "//      (pairs/rest/ttype/gains), the same numbers packed as I64\n";
    s = s + "//      safetensors in models/ for the ANE stratum.\n";
    s = s + "// Terms are linear in the positions, so every half-kick inverts by\n";
    s = s + "// subtraction. No float, sqrt, division, multiplier, or clamp in the\n";
    s = s + "// kernel. main runs both layouts and proves them bitwise identical.\n";
    s = s + "// GENERATED by tools/gen_offlattice_tensor.cy — edit the generator, not this file.\n\n";
    s = s + struct_body(n) + "\n";

    s = s + "rev host fn step(st: Off) -> Off {\n";
    s = s + unpack(n) + "\n";
    s = s + kick(n, bi, bj, brx, bry, brz, ai, aj, arx, ary, arz,
                 di, dj, drx, dry, drz, ci, cj, crx, cry, crz,
                 bond_g, angle_g, dih_g, cont_g) + "\n";
    s = s + "    // drift\n" + drift_block(n, drift_sh) + "\n";
    s = s + kick(n, bi, bj, brx, bry, brz, ai, aj, arx, ary, arz,
                 di, dj, drx, dry, drz, ci, cj, crx, cry, crz,
                 bond_g, angle_g, dih_g, cont_g) + "\n";
    s = s + repack(n);
    s = s + "}\n\n";

    s = s + energy_fn(n, bi, bj, brx, bry, brz, ai, aj, arx, ary, arz,
                      di, dj, drx, dry, drz, ci, cj, crx, cry, crz,
                      bond_g, angle_g, dih_g, cont_g) + "\n";

    s = s + tensor_kernel();
    s = s + pack_t(n);
    s = s + unpack_t(n);

    s = s + "host fn tpairs() -> [i64] { return " + int_array(fpairs) + "; }\n\n";
    s = s + "host fn trest() -> [i64] { return " + int_array(frest) + "; }\n\n";
    s = s + "host fn ttypes() -> [i64] { return " + int_array(ttype) + "; }\n\n";
    s = s + "host fn tgains() -> [i64] { return " + int_array(fgains) + "; }\n\n";
    s = s + "host fn tinit() -> [i64] { return " + int_array(tinit) + "; }\n\n";

    s = s + "host fn main() -> i64 {\n";
    s = s + init_literal(n, xs, ys, zs);
    s = s + "    print(\"anastasis tensor offlattice\");\n";
    s = s + "    print(\"residues\", " + str(n) + ");\n";
    s = s + "    print(\"force_terms\", " + str(nterms) + ");\n";
    s = s + "    print(\"bonds\", " + str(len(bi)) + ");\n";
    s = s + "    print(\"angles\", " + str(len(ai)) + ");\n";
    s = s + "    print(\"dihedrals\", " + str(len(di)) + ");\n";
    s = s + "    print(\"contacts\", " + str(len(ci)) + ");\n";
    s = s + "    print(\"steps\", " + str(steps) + ");\n";
    s = s + "    print(\"scale_milli\", 1000);\n";
    s = s + "    print(\"state_len\", " + str(6 * n) + ");\n";
    s = s + "    print(\"sequence\", \"" + seq + "\");\n";
    s = s + "    let e0 = energy(st);\n";
    s = s + "    var t = 0;\n";
    s = s + "    while t < " + str(steps) + " {\n";
    s = s + "        st = step(st);\n";
    s = s + "        t += 1;\n";
    s = s + "    }\n";
    s = s + "    let stF = st;\n";
    s = s + "    let e1 = energy(st);\n";
    s = s + "    print(\"energy_start\", e0);\n";
    s = s + "    print(\"energy_end\", e1);\n";
    s = s + "    print(\"energy_delta\", e1 - e0);\n";
    s = s + "    let prs = tpairs();\n";
    s = s + "    let rst = trest();\n";
    s = s + "    let typ = ttypes();\n";
    s = s + "    let gns = tgains();\n";
    s = s + "    var tst = tinit();\n";
    s = s + "    t = 0;\n";
    s = s + "    while t < " + str(steps) + " {\n";
    s = s + "        tst = step_t(tst, prs, rst, typ, gns);\n";
    s = s + "        t += 1;\n";
    s = s + "    }\n";
    s = s + "    let su = unpack_t(stF);\n";
    s = s + "    let pk = unpack_t(pack_t(tst));\n";
    s = s + "    var maxd = 0;\n";
    s = s + "    var i = 0;\n";
    s = s + "    while i < len(su) {\n";
    s = s + "        var d = su[i] - tst[i];\n";
    s = s + "        if d < 0 { d = 0 - d; }\n";
    s = s + "        if d > maxd { maxd = d; }\n";
    s = s + "        var d2 = pk[i] - tst[i];\n";
    s = s + "        if d2 < 0 { d2 = 0 - d2; }\n";
    s = s + "        if d2 > maxd { maxd = d2; }\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    var equiv_ok = 0;\n";
    s = s + "    if maxd == 0 { equiv_ok = 1; }\n";
    s = s + "    print(\"tensor_equiv_max_delta\", maxd);\n";
    s = s + "    print(\"tensor_equiv\", equiv_ok);\n";
    s = s + "    t = 0;\n";
    s = s + "    while t < " + str(steps) + " {\n";
    s = s + "        st = uncall step(st);\n";
    s = s + "        t += 1;\n";
    s = s + "    }\n";
    s = s + verify_recovery(n, xs, ys, zs);
    s = s + "    print(\"recovered\", ok);\n";
    s = s + "    let tinit2 = tinit();\n";
    s = s + "    t = 0;\n";
    s = s + "    while t < " + str(steps) + " {\n";
    s = s + "        tst = unstep_t(tst, prs, rst, typ, gns);\n";
    s = s + "        t += 1;\n";
    s = s + "    }\n";
    s = s + "    var tok = 1;\n";
    s = s + "    i = 0;\n";
    s = s + "    while i < len(tst) {\n";
    s = s + "        if tst[i] != tinit2[i] { tok = 0; }\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    print(\"tensor_recovered\", tok);\n";
    s = s + "    if ok == 1 && tok == 1 && equiv_ok == 1 {\n";
    s = s + "        print(\"result ok\");\n";
    s = s + "        return 0;\n";
    s = s + "    }\n";
    s = s + "    print(\"result invalid\");\n";
    s = s + "    return 1;\n";
    s = s + "}\n";
    return s;
}

// --- main ---------------------------------------------------------------------

host fn main() -> i64 {
    // Job file (written by bin/anastasis gen11/gen13):
    //   line 1: normalized input path
    //   line 2: emitted model path
    //   line 3: emitted tensor-data path
    //   line 4: safetensors path prefix (e.g. "models/offlattice_")
    let job = read_file("gen_offlattice_tensor_job.txt");
    let jl = split(job, "\n");
    var inp = "";
    var out_model = "";
    var out_data = "";
    var st_prefix = "";
    if len(jl) > 0 { inp = trim(jl[0]); }
    if len(jl) > 1 { out_model = trim(jl[1]); }
    if len(jl) > 2 { out_data = trim(jl[2]); }
    if len(jl) > 3 { st_prefix = trim(jl[3]); }
    if len(inp) == 0 {
        print("missing_input");
        print("result invalid");
        return 2;
    }
    if len(out_model) == 0 {
        print("missing_output");
        print("result invalid");
        return 2;
    }
    if len(out_data) == 0 {
        print("missing_data_output");
        print("result invalid");
        return 2;
    }
    if len(st_prefix) == 0 {
        print("missing_safetensors_prefix");
        print("result invalid");
        return 2;
    }
    let cfg = read_file(inp);
    let lines = split(cfg, "\n");
    var n = 0;
    var seq = "";
    var xs: [i64] = [];
    var ys: [i64] = [];
    var zs: [i64] = [];
    var i = 0;
    var bad_tok = 0;
    while i < len(lines) {
        let ln = lines[i];
        if prefix(ln, "residues ") == 1 {
            if is_int_token(token(ln, 1)) == 0 { bad_tok = 1; }
            else { n = i64(parse_num(token(ln, 1))); }
        }
        if prefix(ln, "seq ") == 1 { seq = token(ln, 1); }
        if prefix(ln, "coord ") == 1 {
            if is_int_token(token(ln, 2)) == 0 || is_int_token(token(ln, 3)) == 0 || is_int_token(token(ln, 4)) == 0 {
                bad_tok = 1;
            } else {
                push(xs, i64(parse_num(token(ln, 2))));
                push(ys, i64(parse_num(token(ln, 3))));
                push(zs, i64(parse_num(token(ln, 4))));
            }
        }
        i += 1;
    }
    if bad_tok == 1 {
        print("bad_token");
        print("result invalid");
        return 1;
    }
    if n < 4 {
        print("too_few_residues");
        print("result invalid");
        return 1;
    }
    if len(xs) != n {
        print("coordinate_count_mismatch", len(xs), n);
        print("result invalid");
        return 1;
    }
    if len(seq) != n {
        print("sequence_length_mismatch", len(seq), n);
        print("result invalid");
        return 1;
    }

    // bond terms: (i, i+1), rest = the input direction rescaled to 3.8 A
    var bi: [i64] = [];
    var bj: [i64] = [];
    var brx: [i64] = [];
    var bry: [i64] = [];
    var brz: [i64] = [];
    i = 0;
    while i + 1 < n {
        let dxv = xs[i + 1] - xs[i];
        let dyv = ys[i + 1] - ys[i];
        let dzv = zs[i + 1] - zs[i];
        let len = isqrt(dxv * dxv + dyv * dyv + dzv * dzv);
        if len == 0 {
            print("zero_length_bond", i);
            print("result invalid");
            return 1;
        }
        push(bi, i);
        push(bj, i + 1);
        push(brx, dxv * 3800 / len);
        push(bry, dyv * 3800 / len);
        push(brz, dzv * 3800 / len);
        i += 1;
    }

    // angle terms: (i, i+2), rest = the input 1-3 separation
    var ai: [i64] = [];
    var aj: [i64] = [];
    var arx: [i64] = [];
    var ary: [i64] = [];
    var arz: [i64] = [];
    i = 0;
    while i + 2 < n {
        push(ai, i);
        push(aj, i + 2);
        push(arx, xs[i + 2] - xs[i]);
        push(ary, ys[i + 2] - ys[i]);
        push(arz, zs[i + 2] - zs[i]);
        i += 1;
    }

    // dihedral terms: (i, i+3), rest = the input 1-4 separation
    var di: [i64] = [];
    var dj: [i64] = [];
    var drx: [i64] = [];
    var dry: [i64] = [];
    var drz: [i64] = [];
    i = 0;
    while i + 3 < n {
        push(di, i);
        push(dj, i + 3);
        push(drx, xs[i + 3] - xs[i]);
        push(dry, ys[i + 3] - ys[i]);
        push(drz, zs[i + 3] - zs[i]);
        i += 1;
    }

    // static contact map: nonlocal pairs inside 8 A. Hydrophobic pairs
    // contract toward 88% of their input separation; all others toward 96%.
    let rcut2 = 64000000;
    var ci: [i64] = [];
    var cj: [i64] = [];
    var crx: [i64] = [];
    var cry: [i64] = [];
    var crz: [i64] = [];
    var a = 0;
    while a < n {
        var b = a + 3;
        while b < n {
            let dd = d2(a, b, xs, ys, zs);
            if dd < rcut2 {
                let w = contact_weight(slice_str(seq, a, a + 1), slice_str(seq, b, b + 1));
                var pct = 96;
                if w == 3 { pct = 88; }
                push(ci, a);
                push(cj, b);
                push(crx, (xs[b] - xs[a]) * pct / 100);
                push(cry, (ys[b] - ys[a]) * pct / 100);
                push(crz, (zs[b] - zs[a]) * pct / 100);
            }
            b += 1;
        }
        a += 1;
    }

    // concatenate all terms into the packed tensors
    var ti: [i64] = [];
    var tj: [i64] = [];
    var trx: [i64] = [];
    var try_: [i64] = [];
    var trz: [i64] = [];
    var ttype: [i64] = [];
    i = 0;
    while i < len(bi) {
        push(ti, bi[i]); push(tj, bj[i]);
        push(trx, brx[i]); push(try_, bry[i]); push(trz, brz[i]);
        push(ttype, 0);
        i += 1;
    }
    i = 0;
    while i < len(ai) {
        push(ti, ai[i]); push(tj, aj[i]);
        push(trx, arx[i]); push(try_, ary[i]); push(trz, arz[i]);
        push(ttype, 1);
        i += 1;
    }
    i = 0;
    while i < len(di) {
        push(ti, di[i]); push(tj, dj[i]);
        push(trx, drx[i]); push(try_, dry[i]); push(trz, drz[i]);
        push(ttype, 2);
        i += 1;
    }
    i = 0;
    while i < len(ci) {
        push(ti, ci[i]); push(tj, cj[i]);
        push(trx, crx[i]); push(try_, cry[i]); push(trz, crz[i]);
        push(ttype, 3);
        i += 1;
    }

    let nterms = len(ti);
    print("residues", n);
    print("bonds", len(bi));
    print("angles", len(ai));
    print("dihedrals", len(di));
    print("contacts", len(ci));
    print("total_terms", nterms);

    let steps = 16;
    let model = body11(n, seq, xs, ys, zs,
                       bi, bj, brx, bry, brz,
                       ai, aj, arx, ary, arz,
                       di, dj, drx, dry, drz,
                       ci, cj, crx, cry, crz,
                       ti, tj, trx, try_, trz, ttype, steps);
    write_file(out_model, model);
    print("wrote " + out_model + " bytes", len(model));

    // --- packed tensor data for safetensors -----------------------------------

    var data = "";
    data = data + "n_terms " + str(nterms) + "\n";
    data = data + "n_residues " + str(n) + "\n";
    data = data + "seq " + seq + "\n";
    i = 0;
    while i < nterms {
        data = data + "rest " + str(i) + " " + str(trx[i]) + " " + str(try_[i]) + " " + str(trz[i]) + "\n";
        data = data + "pairs " + str(i) + " " + str(ti[i]) + " " + str(tj[i]) + "\n";
        data = data + "ttype " + str(i) + " " + str(ttype[i]) + "\n";
        i += 1;
    }
    data = data + "gains -2 -2 -1 -1\n";
    i = 0;
    while i < n {
        data = data + "coord " + str(i) + " " + str(xs[i]) + " " + str(ys[i]) + " " + str(zs[i]) + "\n";
        i += 1;
    }
    write_file(out_data, data);
    print("wrote " + out_data);

    // --- native safetensors emission (coyote-apple write_safetensors_i64) ------

    var fpairs: [i64] = [];
    var frest: [i64] = [];
    var q = 0;
    while q < nterms {
        push(fpairs, ti[q]);
        push(fpairs, tj[q]);
        push(frest, trx[q]);
        push(frest, try_[q]);
        push(frest, trz[q]);
        q += 1;
    }
    var shape_rest: [i64] = [];
    push(shape_rest, nterms);
    push(shape_rest, 3);
    var shape_pairs: [i64] = [];
    push(shape_pairs, nterms);
    push(shape_pairs, 2);
    var shape_types: [i64] = [];
    push(shape_types, nterms);
    var shape_gains: [i64] = [];
    push(shape_gains, 4);
    var fgains: [i64] = [];
    push(fgains, -2);
    push(fgains, -2);
    push(fgains, -1);
    push(fgains, -1);
    write_safetensors_i64(st_prefix + "rest.safetensors", "rest", shape_rest, frest);
    write_safetensors_i64(st_prefix + "pairs.safetensors", "pairs", shape_pairs, fpairs);
    write_safetensors_i64(st_prefix + "types.safetensors", "types", shape_types, ttype);
    write_safetensors_i64(st_prefix + "gains.safetensors", "gains", shape_gains, fgains);
    print("wrote " + st_prefix + "rest/pairs/types/gains.safetensors");
    print("result ok");
    return 0;
}
