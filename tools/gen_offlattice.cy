// tools/gen_offlattice.cy — Phase 10: emit the off-lattice protein model.
//
//   bin/anastasis import-pdb examples/pdb/1L2Y.pdb --out src/offlattice.cy
//
// Pure Coyote. Reads `gen_offlattice_job.txt`:
//
//   line 0: normalized coordinate file (tools/import_pdb.cy output)
//   line 1: output model path
//   line 2: forward steps
//
// The emitted model is one `rev host fn step(Off) -> Off`: velocity
// Verlet in exact Q-format integers. The certified kernel is an
// anisotropic elastic network: every force is a linear function of the
// positions (adds, subtracts, shifts, dual-branch `fi`), so `v += F(x)`
// inverts as `v -= F(x)` and `rev_emit` lowers the whole step to NOT /
// CNOT / Toffoli gates with zero ancilla garbage. There is no float,
// no sqrt, no division, no multiplication, and no clamp in the kernel.
//
// Coordinates are milli-angstrom (1 A = 1000); dt is a shift. The
// ladder is:
//
//   covalent bond     harmonic spring about a 3.8 A rest vector
//   bond angle        harmonic spring about the input 1-3 separation
//   dihedral          harmonic spring about the input 1-4 separation
//   contact           HP/MJ-weighted spring about the input contact vector
//
// The contact map is static: every pair (i,j), j >= i+3, whose C-alpha
// distance is below 8 A in the input structure. Hydrophobic pairs
// contract toward 88% of their input separation, all others toward 96%.
// No Python, no external library, no float in the kernel.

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

host fn d2(a: i64, b: i64, xs: [i64], ys: [i64], zs: [i64]) -> i64 {
    let dx = xs[a] - xs[b];
    let dy = ys[a] - ys[b];
    let dz = zs[a] - zs[b];
    return dx * dx + dy * dy + dz * dz;
}

// --- emitted declarations ---------------------------------------------------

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

// --- force ladder -----------------------------------------------------------
//
// Every term is a harmonic spring with a fixed rest vector:
//
//     F_i = -k (r_ij - r0_ij),    F_j = +k (r_ij - r0_ij)
//
// The rest vectors encode four physical interactions:
//
//   bond       i, i+1   rest = 3.8 A along the input bond direction
//   angle      i, i+2   rest = the input 1-3 separation
//   dihedral   i, i+3   rest = the input 1-4 separation
//   contact    i, j     rest = the input contact vector, scaled by an
//                       HP/MJ factor (hydrophobic pairs contract more)
//
// Each term is symmetric, so the net force is exactly zero; each term is
// linear in the positions, so the kick inverts by subtraction and the gate
// lowering needs no multiplier, no division, and no branch.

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
             bond_g: i64, angle_g: i64, dih_g: i64, cont_g: i64,
             mask: i64) -> str {
    var s = "    // half kick\n";
    if mask % 2 >= 1 {
        s = s + spring_terms(bi, bj, brx, bry, brz, bond_g, "bond");
    }
    if (mask / 2) % 2 >= 1 {
        s = s + spring_terms(ai, aj, arx, ary, arz, angle_g, "angle");
    }
    if (mask / 4) % 2 >= 1 {
        s = s + spring_terms(di, dj, drx, dry, drz, dih_g, "dihedral");
    }
    if (mask / 8) % 2 >= 1 {
        s = s + spring_terms(ci, cj, crx, cry, crz, cont_g, "contact");
    }
    return s;
}

// --- initial state and verification ----------------------------------------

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

host fn coord_prints(tag: str, n: i64) -> str {
    var s = "";
    var i = 0;
    while i < n {
        s = s + "    print(\"" + tag + "\", " + str(i) + ", st.x" + str(i)
            + ", st.y" + str(i) + ", st.z" + str(i) + ");\n";
        i += 1;
    }
    return s;
}

// --- energy (host-side diagnostic; multiplication is fine here) ------------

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

host fn energy_terms(dst: str, ti: str, tj: str, tx: str, ty: str, tz: str,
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
    s = s + energy_terms("e", "bi", "bj", "brx", "bry", "brz", shl(1, 0 - bond_g), 10);
    s = s + energy_terms("e", "ai", "aj", "arx", "ary", "arz", shl(1, 0 - angle_g), 10);
    s = s + energy_terms("e", "di", "dj", "drx", "dry", "drz", shl(1, 0 - dih_g), 10);
    s = s + energy_terms("e", "ci", "cj", "crx", "cry", "crz", shl(1, 0 - cont_g), 10);
    s = s + "    return e;\n";
    s = s + "}\n\n";
    return s;
}

// --- whole model ------------------------------------------------------------

host fn body(n: i64, seq: str, xs: [i64], ys: [i64], zs: [i64],
             bi: [i64], bj: [i64], brx: [i64], bry: [i64], brz: [i64],
             ai: [i64], aj: [i64], arx: [i64], ary: [i64], arz: [i64],
             di: [i64], dj: [i64], drx: [i64], dry: [i64], drz: [i64],
             ci: [i64], cj: [i64], crx: [i64], cry: [i64], crz: [i64],
             steps: i64, mask: i64) -> str {
    let r0 = 3800;
    let bond_g = -2;
    let angle_g = -2;
    let dih_g = -1;
    let cont_g = -1;
    let drift_sh = 5;

    var s = "// anastasis — Phase 10: off-lattice C-alpha protein MD.\n";
    s = s + "//\n";
    s = s + "// " + str(n) + " residues, sequence " + seq + ".\n";
    s = s + "// Exact Q-format integer velocity Verlet, milli-angstrom coordinates.\n";
    s = s + "// The force field is a harmonic elastic network with four exact terms:\n";
    s = s + "// covalent bonds (rest 3.8 A), 1-3 bond-angle restraints, 1-4 dihedral\n";
    s = s + "// restraints, and an HP/MJ-weighted nonbonded contact map. Every term is\n";
    s = s + "// linear in the positions, so the kernel lowers to NOT/CNOT/Toffoli with\n";
    s = s + "// zero garbage. No float, sqrt, division, multiplier, or clamp.\n";
    s = s + "// GENERATED by tools/gen_offlattice.cy — edit the generator, not this file.\n\n";
    s = s + struct_body(n) + "\n";

    s = s + "rev host fn step(st: Off) -> Off {\n";
    s = s + unpack(n) + "\n";
    s = s + kick(n, bi, bj, brx, bry, brz, ai, aj, arx, ary, arz,
                 di, dj, drx, dry, drz, ci, cj, crx, cry, crz,
                 bond_g, angle_g, dih_g, cont_g, mask) + "\n";
    s = s + "    // drift\n" + drift_block(n, drift_sh) + "\n";
    s = s + kick(n, bi, bj, brx, bry, brz, ai, aj, arx, ary, arz,
                 di, dj, drx, dry, drz, ci, cj, crx, cry, crz,
                 bond_g, angle_g, dih_g, cont_g, mask) + "\n";
    s = s + repack(n);
    s = s + "}\n\n";

    s = s + energy_fn(n, bi, bj, brx, bry, brz, ai, aj, arx, ary, arz,
                      di, dj, drx, dry, drz, ci, cj, crx, cry, crz,
                      bond_g, angle_g, dih_g, cont_g) + "\n";

    s = s + "host fn main() -> i64 {\n";
    s = s + init_literal(n, xs, ys, zs);
    s = s + "    let steps = " + str(steps) + ";\n";
    s = s + "    print(\"anastasis offlattice\");\n";
    s = s + "    print(\"residues\", " + str(n) + ");\n";
    s = s + "    print(\"steps\", steps);\n";
    s = s + "    print(\"scale_milli\", 1000);\n";
    s = s + "    print(\"r0_milli\", " + str(r0) + ");\n";
    s = s + "    print(\"sequence\", \"" + seq + "\");\n";
    s = s + "    print(\"bonds\", " + str(len(bi)) + ");\n";
    s = s + "    print(\"angles\", " + str(len(ai)) + ");\n";
    s = s + "    print(\"dihedrals\", " + str(len(di)) + ");\n";
    s = s + "    print(\"contacts\", " + str(len(ci)) + ");\n";
    s = s + "    let e0 = energy(st);\n";
    s = s + "    print(\"anastasis_begin\");\n";
    s = s + "    var t = 0;\n";
    s = s + "    while t < steps {\n";
    s = s + "        st = step(st);\n";
    s = s + "        t += 1;\n";
    s = s + "    }\n";
    s = s + "    let e1 = energy(st);\n";
    s = s + "    print(\"energy_start\", e0);\n";
    s = s + "    print(\"energy_end\", e1);\n";
    s = s + "    print(\"energy_delta\", e1 - e0);\n";
    s = s + coord_prints("folded_coord", n) + "\n";
    s = s + "    t = 0;\n";
    s = s + "    while t < steps {\n";
    s = s + "        st = uncall step(st);\n";
    s = s + "        t += 1;\n";
    s = s + "    }\n";
    s = s + verify_recovery(n, xs, ys, zs) + "\n";
    s = s + "    print(\"recovered\", ok);\n";
    s = s + coord_prints("rewound_coord", n);
    s = s + "    print(\"anastasis_end\");\n";
    s = s + "    return ok;\n";
    s = s + "}\n";
    return s;
}

// --- ingest -----------------------------------------------------------------

host fn main() -> i64 {
    let cfg = read_file("gen_offlattice_job.txt");
    let cl = split(cfg, "\n");
    var inp = "";
    var outp = "";
    var steps = 2000;
    var mask = 15;
    if len(cl) > 0 { inp = trim(cl[0]); }
    if len(cl) > 1 { outp = trim(cl[1]); }
    if len(cl) > 2 { if trim(cl[2]) != "" { steps = i64(parse_num(trim(cl[2]))); } }
    if len(cl) > 3 { if trim(cl[3]) != "" { mask = i64(parse_num(trim(cl[3]))); } }
    if len(inp) == 0 {
        print("missing_input");
        print("result invalid");
        return 2;
    }
    if len(outp) == 0 {
        print("missing_output");
        print("result invalid");
        return 2;
    }
    if steps < 1 { steps = 1; }
    if mask < 1 { mask = 15; }

    let text = read_file(inp);
    let lines = split(text, "\n");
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

    let model = body(n, seq, xs, ys, zs,
                     bi, bj, brx, bry, brz,
                     ai, aj, arx, ary, arz,
                     di, dj, drx, dry, drz,
                     ci, cj, crx, cry, crz, steps, mask);
    write_file(outp, model);
    print("input " + inp);
    print("residues", n);
    print("sequence " + seq);
    print("contacts", len(ci));
    print("steps", steps);
    print("mask", mask);
    print("wrote " + outp);
    print("model_bytes", len(model));
    print("result ok");
    return 0;
}
