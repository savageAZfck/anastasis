// tools/gen_offlattice_rev.cy — Phase 15: emit the first-class i64
// tensor reversible MD kernel.
//
//   bin/anastasis gen15
//
// Reads a job file (gen_offlattice_rev_job.txt: input, model output,
// safetensors prefix) naming a normalized coordinate input, computes
// the identical 87-term force field as the other generators, and emits:
//
//   src/offlattice_tensor_rev.cy        — `rev fn` kick/drift over
//      static i64[20, 3] tensors (matmul by frozen incidence params,
//      elementwise updates, floor-div drift), gate-lowered by the
//      i64 tensor pass with zero garbage
//   models/offlattice_{gmat,smat}.safetensors  — incidence matrices
//   models/offlattice_gain87.safetensors       — per-term gain factors
//   models/offlattice_pos0/vel0.safetensors    — initial state tensors
//
// Rank-2 params follow the engine storage convention: safetensors
// files hold [N, K] transposed storage; the generator transposes
// declared [K, N] values before native emission
// (write_safetensors_i64) under its own prefix, leaving the Phase 11
// artifacts untouched.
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

// Transpose a declared [R, C] row-major flat list into [C, R] storage.
host fn transpose(r: i64, c: i64, vals: [i64]) -> [i64] {
    var acc: [i64] = [];
    var j = 0;
    while j < c {
        var i = 0;
        while i < r {
            push(acc, vals[i * c + j]);
            i += 1;
        }
        j += 1;
    }
    return acc;
}

host fn shape2(a: i64, b: i64) -> [i64] {
    var s: [i64] = [];
    push(s, a);
    push(s, b);
    return s;
}

host fn main() -> i64 {
    let job = read_file("gen_offlattice_rev_job.txt");
    let jl = split(job, "\n");
    var inp = "";
    var out_model = "";
    var st_prefix = "";
    if len(jl) > 0 { inp = trim(jl[0]); }
    if len(jl) > 1 { out_model = trim(jl[1]); }
    if len(jl) > 2 { st_prefix = trim(jl[2]); }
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

    var ti: [i64] = [];
    var tj: [i64] = [];
    var trx: [i64] = [];
    var try_: [i64] = [];
    var trz: [i64] = [];
    var ttype: [i64] = [];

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
        push(ti, i);
        push(tj, i + 1);
        push(trx, dxv * 3800 / len);
        push(try_, dyv * 3800 / len);
        push(trz, dzv * 3800 / len);
        push(ttype, 0);
        i += 1;
    }
    i = 0;
    while i + 2 < n {
        push(ti, i);
        push(tj, i + 2);
        push(trx, xs[i + 2] - xs[i]);
        push(try_, ys[i + 2] - ys[i]);
        push(trz, zs[i + 2] - zs[i]);
        push(ttype, 1);
        i += 1;
    }
    i = 0;
    while i + 3 < n {
        push(ti, i);
        push(tj, i + 3);
        push(trx, xs[i + 3] - xs[i]);
        push(try_, ys[i + 3] - ys[i]);
        push(trz, zs[i + 3] - zs[i]);
        push(ttype, 2);
        i += 1;
    }
    let rcut2 = 64000000;
    var a = 0;
    while a < n {
        var b = a + 3;
        while b < n {
            let dd = d2(a, b, xs, ys, zs);
            if dd < rcut2 {
                let w = contact_weight(slice_str(seq, a, a + 1), slice_str(seq, b, b + 1));
                var pct = 96;
                if w == 3 { pct = 88; }
                push(ti, a);
                push(tj, b);
                push(trx, (xs[b] - xs[a]) * pct / 100);
                push(try_, (ys[b] - ys[a]) * pct / 100);
                push(trz, (zs[b] - zs[a]) * pct / 100);
                push(ttype, 3);
            }
            b += 1;
        }
        a += 1;
    }

    let nterms = len(ti);
    print("residues", n);
    print("total_terms", nterms);

    // Declared dense incidence G [E, N]: G[k, i] = -1, G[k, j] = +1.
    var gdecl: [i64] = [];
    var q = 0;
    while q < nterms * n {
        push(gdecl, 0);
        q += 1;
    }
    q = 0;
    while q < nterms {
        gdecl[q * n + ti[q]] = 0 - 1;
        gdecl[q * n + tj[q]] = 1;
        q += 1;
    }
    // Declared S [N, E] = -G^T: S[i,k] = +1 (first), -1 (second).
    var sdecl: [i64] = [];
    q = 0;
    while q < n * nterms {
        push(sdecl, 0);
        q += 1;
    }
    q = 0;
    while q < nterms {
        sdecl[ti[q] * nterms + q] = 1;
        sdecl[tj[q] * nterms + q] = 0 - 1;
        q += 1;
    }
    // Declared rest [E, 3] (storage handled by the existing rest file
    // only if shapes align — emit our own storage-order file instead).
    var rdecl: [i64] = [];
    q = 0;
    while q < nterms {
        push(rdecl, trx[q]);
        push(rdecl, try_[q]);
        push(rdecl, trz[q]);
        q += 1;
    }
    // Per-term gain factors [E, 3]: 2^-g (4 bond/angle, 2 dihedral/contact).
    var gains_decl: [i64] = [0 - 2, 0 - 2, 0 - 1, 0 - 1];
    var gaindecl: [i64] = [];
    q = 0;
    while q < nterms {
        let f = shl(1, 0 - gains_decl[ttype[q]]);
        push(gaindecl, f);
        push(gaindecl, f);
        push(gaindecl, f);
        q += 1;
    }
    // Initial positions [N, 3]; velocities zero.
    var pdecl: [i64] = [];
    q = 0;
    while q < n {
        push(pdecl, xs[q]);
        push(pdecl, ys[q]);
        push(pdecl, zs[q]);
        q += 1;
    }
    var vdecl: [i64] = [];
    q = 0;
    while q < 3 * n {
        push(vdecl, 0);
        q += 1;
    }

    // Native safetensors emission in engine [N, K] storage order.
    write_safetensors_i64(
        st_prefix + "gmat.safetensors", "gmat",
        shape2(n, nterms), transpose(nterms, n, gdecl)
    );
    write_safetensors_i64(
        st_prefix + "smat.safetensors", "smat",
        shape2(nterms, n), transpose(n, nterms, sdecl)
    );
    write_safetensors_i64(
        st_prefix + "rest.safetensors", "rest",
        shape2(3, nterms), transpose(nterms, 3, rdecl)
    );
    write_safetensors_i64(
        st_prefix + "gain87.safetensors", "gain87",
        shape2(3, nterms), transpose(nterms, 3, gaindecl)
    );
    write_safetensors_i64(
        st_prefix + "pos0.safetensors", "pos0",
        shape2(3, n), transpose(n, 3, pdecl)
    );
    write_safetensors_i64(
        st_prefix + "vel0.safetensors", "vel0",
        shape2(3, n), transpose(n, 3, vdecl)
    );
    print("wrote " + st_prefix + "gmat/smat/rest/gain87/pos0/vel0.safetensors");

    // --- emit the i64 tensor rev kernel model --------------------------------
    var s = "// anastasis — Phase 15: i64 tensor reversible off-lattice MD.\n";
    s = s + "//\n";
    s = s + "// " + str(n) + " residues, sequence " + seq + ". " + str(nterms) + " spring terms.\n";
    s = s + "// First-class i64 tensor rung: `rev fn` kick/drift over static\n";
    s = s + "// i64[" + str(n) + ", 3] tensors. Force evaluation is dense\n";
    s = s + "// incidence matmul by frozen params — G @ pos displacements,\n";
    s = s + "// per-term power-of-two gains, S @ impulses scatter — plus\n";
    s = s + "// elementwise updates and floor-division drift (arithmetic\n";
    s = s + "// >> 5). No indexed stores: the class revck admits is exactly\n";
    s = s + "// what the i64 tensor gate pass lowers, garbage_bits = 0.\n";
    s = s + "// GENERATED by tools/gen_offlattice_rev.cy — edit the generator, not this file.\n\n";
    s = s + "param gmat: frozen i64[" + str(nterms) + ", " + str(n) + "] @ \"" + st_prefix + "gmat.safetensors::gmat\"\n";
    s = s + "param smat: frozen i64[" + str(n) + ", " + str(nterms) + "] @ \"" + st_prefix + "smat.safetensors::smat\"\n";
    s = s + "param restp: frozen i64[" + str(nterms) + ", 3] @ \"" + st_prefix + "rest.safetensors::rest\"\n";
    s = s + "param gainp: frozen i64[" + str(nterms) + ", 3] @ \"" + st_prefix + "gain87.safetensors::gain87\"\n";
    s = s + "param pos0: frozen i64[" + str(n) + ", 3] @ \"" + st_prefix + "pos0.safetensors::pos0\"\n";
    s = s + "param vel0: frozen i64[" + str(n) + ", 3] @ \"" + st_prefix + "vel0.safetensors::vel0\"\n\n";
    s = s + "// --- half kick: vel += S @ (gain * (G @ pos - rest)) -------------------\n";
    s = s + "rev fn kick(vel: i64[" + str(n) + ", 3], pos: i64[" + str(n) + ", 3]) -> i64[" + str(n) + ", 3] {\n";
    s = s + "    var v = vel\n";
    s = s + "    let d = gmat @ pos\n";
    s = s + "    let fc = gainp * (d - restp)\n";
    s = s + "    let f = smat @ fc\n";
    s = s + "    v += f\n";
    s = s + "    v\n";
    s = s + "}\n\n";
    s = s + "// --- drift: pos += vel / 32 (floor = arithmetic >> 5) ------------------\n";
    s = s + "rev fn drift(pos: i64[" + str(n) + ", 3], vel: i64[" + str(n) + ", 3]) -> i64[" + str(n) + ", 3] {\n";
    s = s + "    var v = pos\n";
    s = s + "    let d = vel / 32\n";
    s = s + "    v += d\n";
    s = s + "    v\n";
    s = s + "}\n\n";
    s = s + "host fn main() -> i64 {\n";
    s = s + "    print(\"anastasis tensor rev offlattice\");\n";
    s = s + "    print(\"residues\", " + str(n) + ");\n";
    s = s + "    print(\"force_terms\", " + str(nterms) + ");\n";
    s = s + "    print(\"steps\", 16);\n";
    s = s + "    print(\"anastasis_begin\");\n";
    s = s + "    var pos = pos0\n";
    s = s + "    var vel = vel0\n";
    s = s + "    var t = 0;\n";
    s = s + "    while t < 16 {\n";
    s = s + "        vel = kick(vel, pos)\n";
    s = s + "        pos = drift(pos, vel)\n";
    s = s + "        vel = kick(vel, pos)\n";
    s = s + "        t += 1;\n";
    s = s + "    }\n";
    s = s + "    var idx = 0;\n";
    s = s + "    while idx < " + str(n) + " {\n";
    s = s + "        var c = 0;\n";
    s = s + "        while c < 3 {\n";
    s = s + "            print(\"final\", idx * 3 + c, pos[idx][c]);\n";
    s = s + "            c += 1;\n";
    s = s + "        }\n";
    s = s + "        idx += 1;\n";
    s = s + "    }\n";
    s = s + "    idx = 0;\n";
    s = s + "    while idx < " + str(n) + " {\n";
    s = s + "        var c = 0;\n";
    s = s + "        while c < 3 {\n";
    s = s + "            print(\"final\", " + str(3 * n) + " + idx * 3 + c, vel[idx][c]);\n";
    s = s + "            c += 1;\n";
    s = s + "        }\n";
    s = s + "        idx += 1;\n";
    s = s + "    }\n";
    s = s + "    t = 0;\n";
    s = s + "    while t < 16 {\n";
    s = s + "        vel = uncall kick(vel, pos)\n";
    s = s + "        pos = uncall drift(pos, vel)\n";
    s = s + "        vel = uncall kick(vel, pos)\n";
    s = s + "        t += 1;\n";
    s = s + "    }\n";
    s = s + "    var ok = 1;\n";
    s = s + "    idx = 0;\n";
    s = s + "    while idx < " + str(n) + " {\n";
    s = s + "        var c = 0;\n";
    s = s + "        while c < 3 {\n";
    s = s + "            if pos[idx][c] != pos0[idx][c] { ok = 0; }\n";
    s = s + "            if vel[idx][c] != vel0[idx][c] { ok = 0; }\n";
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
