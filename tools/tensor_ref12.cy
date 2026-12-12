// tools/tensor_ref12.cy — Phase 13: Coyote reference trajectory for the
// 12-residue packed tensor model, recomputed from
// examples/offlattice_tensor12_data.txt alone (no model literals).
// Identical logic to tools/tensor_ref.cy on the second structure;
// prove13.sh compares this integer trajectory against the compiled
// CoreML graph executed on Apple silicon.
//
//   coyote run tools/tensor_ref12.cy --cpu
//
// Prints the flat final state [pos(3n) | vel(3n)] after 16 steps, the
// largest |state| seen, and the largest partial force sum accumulated
// during scatter (the fp32 exactness domain bound: both must stay
// below 2^24 for the silicon graph to be bit-exact).

cap fs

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

// Integer tokens must be [-]digits only (NaN casts would silently
// become 0 — corrupted data must reject, never read as zeros).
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

host fn ashr5(v: i64) -> i64 {
    return shr(v, 5) - shl(shr(v, 63), 59);
}

// Force over the packed tensors. Returns [f(3n)..., max_partial_sum]:
// the last lane is the largest |running partial sum| seen while
// scatter-adding impulses, which bounds every fp32 intermediate.
host fn force_ref(pos: [i64], pairs: [i64], rest: [i64], ttype: [i64], gains: [i64]) -> [i64] {
    var f: [i64] = [];
    var m = 0;
    while m < len(pos) { push(f, 0); m += 1; }
    var maxp = 0;
    var k = 0;
    while k < len(ttype) {
        let i = pairs[k * 2];
        let j = pairs[k * 2 + 1];
        let g = gains[ttype[k]];
        var c = 0;
        while c < 3 {
            let d = pos[j * 3 + c] - pos[i * 3 + c] - rest[k * 3 + c];
            var fc = 0;
            if g < 0 { fc = shl(d, 0 - g); }
            else { if g > 0 { fc = shr(d, g) - shl(shr(d, 63), 64 - g); } }
            f[i * 3 + c] = f[i * 3 + c] + fc;
            if f[i * 3 + c] < 0 {
                if 0 - f[i * 3 + c] > maxp { maxp = 0 - f[i * 3 + c]; }
            } else {
                if f[i * 3 + c] > maxp { maxp = f[i * 3 + c]; }
            }
            f[j * 3 + c] = f[j * 3 + c] - fc;
            if f[j * 3 + c] < 0 {
                if 0 - f[j * 3 + c] > maxp { maxp = 0 - f[j * 3 + c]; }
            } else {
                if f[j * 3 + c] > maxp { maxp = f[j * 3 + c]; }
            }
            c += 1;
        }
        k += 1;
    }
    push(f, maxp);
    return f;
}

host fn main() -> i64 {
    let cfg = read_file("examples/offlattice_tensor12_data.txt");
    let lines = split(cfg, "\n");
    var nterms = 0;
    var n = 0;
    var pairs: [i64] = [];
    var rest: [i64] = [];
    var ttype: [i64] = [];
    var gains: [i64] = [];
    var pos: [i64] = [];
    var i = 0;
    var bad_tok = 0;
    while i < len(lines) {
        let ln = lines[i];
        if prefix(ln, "n_terms ") == 1 {
            if is_int_token(token(ln, 1)) == 0 { bad_tok = 1; }
            else { nterms = i64(parse_num(token(ln, 1))); }
        }
        if prefix(ln, "n_residues ") == 1 {
            if is_int_token(token(ln, 1)) == 0 { bad_tok = 1; }
            else { n = i64(parse_num(token(ln, 1))); }
        }
        if prefix(ln, "rest ") == 1 {
            if is_int_token(token(ln, 2)) == 0 || is_int_token(token(ln, 3)) == 0 || is_int_token(token(ln, 4)) == 0 { bad_tok = 1; }
            else {
                push(rest, i64(parse_num(token(ln, 2))));
                push(rest, i64(parse_num(token(ln, 3))));
                push(rest, i64(parse_num(token(ln, 4))));
            }
        }
        if prefix(ln, "pairs ") == 1 {
            if is_int_token(token(ln, 2)) == 0 || is_int_token(token(ln, 3)) == 0 { bad_tok = 1; }
            else {
                push(pairs, i64(parse_num(token(ln, 2))));
                push(pairs, i64(parse_num(token(ln, 3))));
            }
        }
        if prefix(ln, "ttype ") == 1 {
            if is_int_token(token(ln, 2)) == 0 { bad_tok = 1; }
            else { push(ttype, i64(parse_num(token(ln, 2)))); }
        }
        if prefix(ln, "gains ") == 1 {
            var c = 1;
            while c <= 4 {
                if is_int_token(token(ln, c)) == 0 { bad_tok = 1; }
                else { push(gains, i64(parse_num(token(ln, c)))); }
                c += 1;
            }
        }
        if prefix(ln, "coord ") == 1 {
            if is_int_token(token(ln, 2)) == 0 || is_int_token(token(ln, 3)) == 0 || is_int_token(token(ln, 4)) == 0 { bad_tok = 1; }
            else {
                push(pos, i64(parse_num(token(ln, 2))));
                push(pos, i64(parse_num(token(ln, 3))));
                push(pos, i64(parse_num(token(ln, 4))));
            }
        }
        i += 1;
    }
    if bad_tok == 1 {
        print("bad_token");
        print("result invalid");
        return 1;
    }
    if nterms == 0 || n == 0 || len(ttype) != nterms || len(pos) != 3 * n {
        print("bad_data");
        print("result invalid");
        return 1;
    }
    var vel: [i64] = [];
    i = 0;
    while i < 3 * n { push(vel, 0); i += 1; }

    let steps = 16;
    var max_abs = 0;
    i = 0;
    while i < 3 * n {
        if pos[i] < 0 {
            if 0 - pos[i] > max_abs { max_abs = 0 - pos[i]; }
        } else {
            if pos[i] > max_abs { max_abs = pos[i]; }
        }
        i += 1;
    }
    var max_partial = 0;
    var t = 0;
    while t < steps {
        let f0r = force_ref(pos, pairs, rest, ttype, gains);
        if f0r[len(f0r) - 1] > max_partial { max_partial = f0r[len(f0r) - 1]; }
        var v1: [i64] = [];
        i = 0;
        while i < 3 * n {
            push(v1, vel[i] + f0r[i]);
            i += 1;
        }
        var p2: [i64] = [];
        i = 0;
        while i < 3 * n {
            push(p2, pos[i] + ashr5(v1[i]));
            i += 1;
        }
        let f1r = force_ref(p2, pairs, rest, ttype, gains);
        if f1r[len(f1r) - 1] > max_partial { max_partial = f1r[len(f1r) - 1]; }
        pos = p2;
        var nv: [i64] = [];
        i = 0;
        while i < 3 * n {
            push(nv, v1[i] + f1r[i]);
            i += 1;
        }
        vel = nv;
        i = 0;
        while i < 3 * n {
            if pos[i] < 0 {
                if 0 - pos[i] > max_abs { max_abs = 0 - pos[i]; }
            } else {
                if pos[i] > max_abs { max_abs = pos[i]; }
            }
            if vel[i] < 0 {
                if 0 - vel[i] > max_abs { max_abs = 0 - vel[i]; }
            } else {
                if vel[i] > max_abs { max_abs = vel[i]; }
            }
            i += 1;
        }
        t += 1;
    }

    print("residues", n);
    print("force_terms", nterms);
    print("steps", steps);
    i = 0;
    while i < 3 * n {
        print("state", i, pos[i]);
        i += 1;
    }
    i = 0;
    while i < 3 * n {
        print("state", 3 * n + i, vel[i]);
        i += 1;
    }
    print("max_abs_state", max_abs);
    print("max_partial_sum", max_partial);
    print("result ok");
    return 0;
}
