// tools/gen_offlattice_step.cy — Phase 18: emit the composed-step i64
// tensor rev kernel model.
//
//   bin/anastasis gen18
//
// Reads a job file (gen_offlattice_step_job.txt: input, model output)
// naming a normalized coordinate input, and emits
// `src/offlattice_tensor_step.cy`: a single `rev host fn step` over a
// struct of i64 tensors (pos/vel) performing a whole velocity-Verlet
// step — half-kick, drift, half-kick — with the force expressed as
// dense incidence matmul by frozen params (the same
// `models/offlattice_rev_*` safetensors emitted by
// tools/gen_offlattice_rev.cy; run gen15 first). One rev fn, one
// gate proof: revcheck proves step_inv∘step = id and rev_emit lowers
// the composed step directly with zero garbage.
//
// Pure Coyote. No Python, no shell packer.

cap fs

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

host fn main() -> i64 {
    let job = read_file("gen_offlattice_step_job.txt");
    let jl = split(job, "\n");
    var inp = "";
    var out_model = "";
    if len(jl) > 0 { inp = trim(jl[0]); }
    if len(jl) > 1 { out_model = trim(jl[1]); }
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

    let cfg = read_file(inp);
    let lines = split(cfg, "\n");
    var n = 0;
    var seq = "";
    var xs: [i64] = [];
    var ys: [i64] = [];
    var zs: [i64] = [];
    var bad_tok = 0;
    var i = 0;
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
    print("residues", n);
    print("sequence " + seq);

    // Term count only (params themselves are emitted by gen15/gen17):
    // bonds + angles + dihedrals + contacts within 8 A.
    var eterms = (n - 1) + (n - 2) + (n - 3);
    var ca = 0;
    while ca < n {
        var cb = ca + 3;
        while cb < n {
            let dxv = xs[cb] - xs[ca];
            let dyv = ys[cb] - ys[ca];
            let dzv = zs[cb] - zs[ca];
            if dxv * dxv + dyv * dyv + dzv * dzv < 64000000 {
                eterms += 1;
            }
            cb += 1;
        }
        ca += 1;
    }
    print("total_terms", eterms);

    var s = "// anastasis — Phase 18: composed-step i64 tensor rev MD.\n";
    s = s + "//\n";
    s = s + "// " + str(n) + " residues, sequence " + seq + ".\n";
    s = s + "// One `rev host fn step` over a struct of i64 tensors performs a\n";
    s = s + "// whole velocity-Verlet step (half-kick, drift, half-kick) with\n";
    s = s + "// the force as dense incidence matmul by frozen params (the\n";
    s = s + "// models/offlattice_rev_* safetensors from gen15). Composition\n";
    s = s + "// is the revck multi-var discipline: each update reads other\n";
    s = s + "// state vars, never itself. revcheck proves the derived inverse\n";
    s = s + "// and rev_emit lowers the composed step with zero garbage.\n";
    s = s + "// GENERATED by tools/gen_offlattice_step.cy — edit the generator, not this file.\n\n";
    s = s + "param gmat: frozen i64[" + str(eterms) + ", " + str(n) + "] @ \"models/offlattice_rev_gmat.safetensors::gmat\"\n";
    s = s + "param smat: frozen i64[" + str(n) + ", " + str(eterms) + "] @ \"models/offlattice_rev_smat.safetensors::smat\"\n";
    s = s + "param restp: frozen i64[" + str(eterms) + ", 3] @ \"models/offlattice_rev_rest.safetensors::rest\"\n";
    s = s + "param gainp: frozen i64[" + str(eterms) + ", 3] @ \"models/offlattice_rev_gain87.safetensors::gain87\"\n";
    s = s + "param pos0: frozen i64[" + str(n) + ", 3] @ \"models/offlattice_rev_pos0.safetensors::pos0\"\n";
    s = s + "param vel0: frozen i64[" + str(n) + ", 3] @ \"models/offlattice_rev_vel0.safetensors::vel0\"\n\n";
    s = s + "struct Pair {\n";
    s = s + "    pos: i64[" + str(n) + ", 3],\n";
    s = s + "    vel: i64[" + str(n) + ", 3],\n";
    s = s + "}\n\n";
    s = s + "// --- one composed Verlet step: half-kick, drift, half-kick ------------\n";
    s = s + "rev host fn step(st: Pair) -> Pair {\n";
    s = s + "    var pos = st.pos;\n";
    s = s + "    var vel = st.vel;\n";
    s = s + "    vel += smat @ (gainp * (gmat @ pos - restp));\n";
    s = s + "    pos += vel / 32;\n";
    s = s + "    vel += smat @ (gainp * (gmat @ pos - restp));\n";
    s = s + "    return Pair { pos: pos, vel: vel };\n";
    s = s + "}\n\n";
    s = s + "host fn main() -> i64 {\n";
    s = s + "    print(\"anastasis tensor step offlattice\");\n";
    s = s + "    print(\"residues\", " + str(n) + ");\n";
    s = s + "    print(\"force_terms\", " + str(eterms) + ");\n";
    s = s + "    print(\"steps\", 16);\n";
    s = s + "    print(\"anastasis_begin\");\n";
    s = s + "    var st = Pair { pos: pos0, vel: vel0 };\n";
    s = s + "    var t = 0;\n";
    s = s + "    while t < 16 {\n";
    s = s + "        st = step(st);\n";
    s = s + "        t += 1;\n";
    s = s + "    }\n";
    s = s + "    var idx = 0;\n";
    s = s + "    while idx < " + str(n) + " {\n";
    s = s + "        var c = 0;\n";
    s = s + "        while c < 3 {\n";
    s = s + "            print(\"final\", idx * 3 + c, st.pos[idx][c]);\n";
    s = s + "            c += 1;\n";
    s = s + "        }\n";
    s = s + "        idx += 1;\n";
    s = s + "    }\n";
    s = s + "    idx = 0;\n";
    s = s + "    while idx < " + str(n) + " {\n";
    s = s + "        var c = 0;\n";
    s = s + "        while c < 3 {\n";
    s = s + "            print(\"final\", " + str(3 * n) + " + idx * 3 + c, st.vel[idx][c]);\n";
    s = s + "            c += 1;\n";
    s = s + "        }\n";
    s = s + "        idx += 1;\n";
    s = s + "    }\n";
    s = s + "    t = 0;\n";
    s = s + "    while t < 16 {\n";
    s = s + "        st = uncall step(st);\n";
    s = s + "        t += 1;\n";
    s = s + "    }\n";
    s = s + "    var ok = 1;\n";
    s = s + "    idx = 0;\n";
    s = s + "    while idx < " + str(n) + " {\n";
    s = s + "        var c = 0;\n";
    s = s + "        while c < 3 {\n";
    s = s + "            if st.pos[idx][c] != pos0[idx][c] { ok = 0; }\n";
    s = s + "            if st.vel[idx][c] != vel0[idx][c] { ok = 0; }\n";
    s = s + "            c += 1;\n";
    s = s + "        }\n";
    s = s + "        idx += 1;\n";
    s = s + "    }\n";
    s = s + "    print(\"recovered\", ok);\n";
    s = s + "    print(\"anastasis_end\");\n";
    s = s + "    if ok == 1 {\n";
    s = s + "        print(\"result ok\");\n";
    s = s + "        return 0;\n";
    s = s + "    }\n";
    s = s + "    print(\"result invalid\");\n";
    s = s + "    return 1;\n";
    s = s + "}\n";

    write_file(out_model, s);
    print("wrote " + out_model + " bytes", len(s));
    print("result ok");
    return 0;
}
