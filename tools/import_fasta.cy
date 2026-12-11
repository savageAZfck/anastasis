// tools/import_fasta.cy — Phase 9: real protein ingestion and model emission.
//
//   bin/anastasis import examples/trp_cage_1l2y.fasta --out src/trp_cage.cy
//
// Pure Coyote. Reads the job file `import_job.txt`:
//
//   line 0: input FASTA path
//   line 1: output model path
//   line 2: reversible Monte Carlo steps (optional, default 50000)
//   line 3: seed for the deterministic LCG (optional, default 123456789)
//
// It validates every residue against the 20-letter IUPAC amino-acid
// alphabet (rejecting gaps, stops, digits and anything else), maps the
// sequence to the HP hydrophobicity alphabet, prints the length, the
// residue composition and the HP bitmask, and writes a reversible 3D
// lattice model built on the exact packed-3-bit primitive from
// src/hp3d.cy — generalized to 21 bonds per i64 word so any length fits.
//
// The emitted model is a single `rev host fn apply` over a word-packed
// conformation. The inverse is compiler-derived; the kernel is an XOR
// involution. No Python, no external library, no float.

cap fs

// --- IUPAC amino acids -------------------------------------------------------

host fn aa_code(c: str) -> i64 {
    if c == "A" { return 0; }
    if c == "a" { return 0; }
    if c == "C" { return 1; }
    if c == "c" { return 1; }
    if c == "D" { return 2; }
    if c == "d" { return 2; }
    if c == "E" { return 3; }
    if c == "e" { return 3; }
    if c == "F" { return 4; }
    if c == "f" { return 4; }
    if c == "G" { return 5; }
    if c == "g" { return 5; }
    if c == "H" { return 6; }
    if c == "h" { return 6; }
    if c == "I" { return 7; }
    if c == "i" { return 7; }
    if c == "K" { return 8; }
    if c == "k" { return 8; }
    if c == "L" { return 9; }
    if c == "l" { return 9; }
    if c == "M" { return 10; }
    if c == "m" { return 10; }
    if c == "N" { return 11; }
    if c == "n" { return 11; }
    if c == "P" { return 12; }
    if c == "p" { return 12; }
    if c == "Q" { return 13; }
    if c == "q" { return 13; }
    if c == "R" { return 14; }
    if c == "r" { return 14; }
    if c == "S" { return 15; }
    if c == "s" { return 15; }
    if c == "T" { return 16; }
    if c == "t" { return 16; }
    if c == "V" { return 17; }
    if c == "v" { return 17; }
    if c == "W" { return 18; }
    if c == "w" { return 18; }
    if c == "Y" { return 19; }
    if c == "y" { return 19; }
    return -1;
}

host fn upper(c: str) -> str {
    if c == "a" { return "A"; }
    if c == "b" { return "B"; }
    if c == "c" { return "C"; }
    if c == "d" { return "D"; }
    if c == "e" { return "E"; }
    if c == "f" { return "F"; }
    if c == "g" { return "G"; }
    if c == "h" { return "H"; }
    if c == "i" { return "I"; }
    if c == "j" { return "J"; }
    if c == "k" { return "K"; }
    if c == "l" { return "L"; }
    if c == "m" { return "M"; }
    if c == "n" { return "N"; }
    if c == "o" { return "O"; }
    if c == "p" { return "P"; }
    if c == "q" { return "Q"; }
    if c == "r" { return "R"; }
    if c == "s" { return "S"; }
    if c == "t" { return "T"; }
    if c == "u" { return "U"; }
    if c == "v" { return "V"; }
    if c == "w" { return "W"; }
    if c == "x" { return "X"; }
    if c == "y" { return "Y"; }
    if c == "z" { return "Z"; }
    return c;
}

// H = A V I L M F Y W ; P = R N D C Q E G H K P S T
host fn hp_of(code: i64) -> i64 {
    if code == 0 { return 1; }
    if code == 17 { return 1; }
    if code == 7 { return 1; }
    if code == 9 { return 1; }
    if code == 10 { return 1; }
    if code == 4 { return 1; }
    if code == 19 { return 1; }
    if code == 18 { return 1; }
    return 0;
}

host fn res3(code: i64) -> str {
    if code == 0 { return "ALA"; }
    if code == 1 { return "CYS"; }
    if code == 2 { return "ASP"; }
    if code == 3 { return "GLU"; }
    if code == 4 { return "PHE"; }
    if code == 5 { return "GLY"; }
    if code == 6 { return "HIS"; }
    if code == 7 { return "ILE"; }
    if code == 8 { return "LYS"; }
    if code == 9 { return "LEU"; }
    if code == 10 { return "MET"; }
    if code == 11 { return "ASN"; }
    if code == 12 { return "PRO"; }
    if code == 13 { return "GLN"; }
    if code == 14 { return "ARG"; }
    if code == 15 { return "SER"; }
    if code == 16 { return "THR"; }
    if code == 17 { return "VAL"; }
    if code == 18 { return "TRP"; }
    if code == 19 { return "TYR"; }
    return "UNK";
}

// --- emitted model -----------------------------------------------------------

host fn emit_energy() -> str {
    var s = "";
    s = s + "host fn iabs(a: i64) -> i64 {\n";
    s = s + "    if a < 0 { return 0 - a; }\n";
    s = s + "    return a;\n";
    s = s + "}\n\n";
    s = s + "host fn energy(p: P, seq: [i64]) -> i64 {\n";
    s = s + "    let n = len(seq);\n";
    s = s + "    var xs: [i64] = [];\n";
    s = s + "    var ys: [i64] = [];\n";
    s = s + "    var zs: [i64] = [];\n";
    s = s + "    push(xs, 0);\n";
    s = s + "    push(ys, 0);\n";
    s = s + "    push(zs, 0);\n";
    s = s + "    var x = 0;\n";
    s = s + "    var y = 0;\n";
    s = s + "    var z = 0;\n";
    s = s + "    var b = 0;\n";
    s = s + "    while b < n - 1 {\n";
    s = s + "        let d = getdir(p, b);\n";
    s = s + "        if d == 0 { x += 1; }\n";
    s = s + "        if d == 1 { x -= 1; }\n";
    s = s + "        if d == 2 { y += 1; }\n";
    s = s + "        if d == 3 { y -= 1; }\n";
    s = s + "        if d == 4 { z += 1; }\n";
    s = s + "        if d == 5 { z -= 1; }\n";
    s = s + "        push(xs, x);\n";
    s = s + "        push(ys, y);\n";
    s = s + "        push(zs, z);\n";
    s = s + "        b += 1;\n";
    s = s + "    }\n";
    s = s + "    var valid = 1;\n";
    s = s + "    var i = 0;\n";
    s = s + "    while i < n {\n";
    s = s + "        var j = 0;\n";
    s = s + "        while j < i {\n";
    s = s + "            if xs[i] == xs[j] {\n";
    s = s + "                if ys[i] == ys[j] {\n";
    s = s + "                    if zs[i] == zs[j] { valid = 0; }\n";
    s = s + "                }\n";
    s = s + "            }\n";
    s = s + "            j += 1;\n";
    s = s + "        }\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    if valid == 0 { return 1000000; }\n";
    s = s + "    var e = 0;\n";
    s = s + "    i = 0;\n";
    s = s + "    while i < n {\n";
    s = s + "        var j = 0;\n";
    s = s + "        while j < i {\n";
    s = s + "            if i - j > 1 {\n";
    s = s + "                let dx = iabs(xs[i] - xs[j]);\n";
    s = s + "                let dy = iabs(ys[i] - ys[j]);\n";
    s = s + "                let dz = iabs(zs[i] - zs[j]);\n";
    s = s + "                if dx + dy + dz == 1 {\n";
    s = s + "                    if seq[i] == 1 && seq[j] == 1 { e -= 1; }\n";
    s = s + "                }\n";
    s = s + "            }\n";
    s = s + "            j += 1;\n";
    s = s + "        }\n";
    s = s + "        i += 1;\n";
    s = s + "    }\n";
    s = s + "    return e;\n";
    s = s + "}\n\n";
    return s;
}

host fn emit_main(tag: str, bitmask: str, n: i64, w: i64, steps: i64, seed: i64) -> str {
    var s = "";
    var i = 0;
    s = s + "host fn main() -> i64 {\n";
    s = s + "    var seq: [i64] = [";
    i = 0;
    while i < n {
        if i > 0 { s = s + ", "; }
        s = s + slice_str(bitmask, i, i + 1);
        i += 1;
    }
    s = s + "];\n";
    s = s + "    let n = len(seq);\n";
    s = s + "    let steps = " + str(steps) + ";\n";
    s = s + "    let seed = " + str(seed) + ";\n";
    s = s + "    var p = P { ";
    i = 0;
    while i < w {
        if i > 0 { s = s + ", "; }
        s = s + "w" + str(i) + ": 0";
        i += 1;
    }
    s = s + " };\n";
    s = s + "    var tape: [i64] = [];\n";
    s = s + "    var e_cur = energy(p, seq);\n";
    s = s + "    var best_e = e_cur;\n";
    i = 0;
    while i < w {
        s = s + "    var best_w" + str(i) + " = p.w" + str(i) + ";\n";
        i += 1;
    }
    s = s + "    var accepted = 0;\n";
    s = s + "    var rng = seed;\n";
    s = s + "    var step = 0;\n";
    s = s + "    while step < steps {\n";
    s = s + "        rng = bitand(rng * 1103515245 + 12345, 2147483647);\n";
    s = s + "        let i = (shr(rng, 8)) % (n - 1);\n";
    s = s + "        let old = getdir(p, i);\n";
    s = s + "        let nd = (shr(rng, 3)) % 6;\n";
    s = s + "        let delta = bitxor(old, nd);\n";
    s = s + "        let wi = i / 21;\n";
    s = s + "        let off = 3 * (i % 21);\n";
    s = s + "        let dsh = shl(delta, off);\n";
    i = 0;
    while i < w {
        s = s + "        var td" + str(i) + " = 0;\n";
        s = s + "        if wi == " + str(i) + " { td" + str(i) + " = dsh; }\n";
        i += 1;
    }
    s = s + "        let tm = M { ";
    i = 0;
    while i < w {
        if i > 0 { s = s + ", "; }
        s = s + "d" + str(i) + ": td" + str(i);
        i += 1;
    }
    s = s + ", acc: 1 };\n";
    s = s + "        let trial = apply(p, tm);\n";
    s = s + "        let e_new = energy(trial, seq);\n";
    s = s + "        var accept = 0;\n";
    s = s + "        if e_new < 1000000 {\n";
    s = s + "            if e_new <= e_cur {\n";
    s = s + "                accept = 1;\n";
    s = s + "            } else {\n";
    s = s + "                let r = (shr(rng, 11)) % 1000;\n";
    s = s + "                if r < 50 { accept = 1; }\n";
    s = s + "            }\n";
    s = s + "        }\n";
    s = s + "        let mv = bitor(bitor(i, shl(delta, 16)), shl(accept, 32));\n";
    s = s + "        push(tape, mv);\n";
    i = 0;
    while i < w {
        s = s + "        var rd" + str(i) + " = 0;\n";
        s = s + "        if wi == " + str(i) + " { rd" + str(i) + " = dsh; }\n";
        i += 1;
    }
    s = s + "        let rm = M { ";
    i = 0;
    while i < w {
        if i > 0 { s = s + ", "; }
        s = s + "d" + str(i) + ": rd" + str(i);
        i += 1;
    }
    s = s + ", acc: accept };\n";
    s = s + "        p = apply(p, rm);\n";
    s = s + "        if accept == 1 {\n";
    s = s + "            accepted += 1;\n";
    s = s + "            e_cur = e_new;\n";
    s = s + "        }\n";
    s = s + "        if e_cur < best_e {\n";
    s = s + "            best_e = e_cur;\n";
    i = 0;
    while i < w {
        s = s + "            best_w" + str(i) + " = p.w" + str(i) + ";\n";
        i += 1;
    }
    s = s + "        }\n";
    s = s + "        step += 1;\n";
    s = s + "    }\n";
    s = s + "    let final_e = e_cur;\n";
    s = s + "    var k = len(tape);\n";
    s = s + "    while k > 0 {\n";
    s = s + "        k -= 1;\n";
    s = s + "        let mvv = tape[k];\n";
    s = s + "        let i = bitand(mvv, 65535);\n";
    s = s + "        let delta = bitand(shr(mvv, 16), 7);\n";
    s = s + "        let accept = bitand(shr(mvv, 32), 1);\n";
    s = s + "        let wi = i / 21;\n";
    s = s + "        let off = 3 * (i % 21);\n";
    s = s + "        let dsh = shl(delta, off);\n";
    i = 0;
    while i < w {
        s = s + "        var ud" + str(i) + " = 0;\n";
        s = s + "        if wi == " + str(i) + " { ud" + str(i) + " = dsh; }\n";
        i += 1;
    }
    s = s + "        let um = M { ";
    i = 0;
    while i < w {
        if i > 0 { s = s + ", "; }
        s = s + "d" + str(i) + ": ud" + str(i);
        i += 1;
    }
    s = s + ", acc: accept };\n";
    s = s + "        p = uncall apply(p, um);\n";
    s = s + "    }\n";
    s = s + "    var ok = 1;\n";
    i = 0;
    while i < w {
        s = s + "    if p.w" + str(i) + " != 0 { ok = 0; }\n";
        i += 1;
    }
    s = s + "    print(\"anastasis_begin\");\n";
    s = s + "    print(\"anastasis " + tag + "\");\n";
    s = s + "    print(\"residues\", n);\n";
    s = s + "    print(\"steps\", steps);\n";
    s = s + "    print(\"seed\", seed);\n";
    s = s + "    print(\"final_energy\", final_e);\n";
    s = s + "    print(\"best_energy\", best_e);\n";
    s = s + "    print(\"accepted\", accepted);\n";
    s = s + "    print(\"recovered\", ok);\n";
    s = s + "    let bp = P { ";
    i = 0;
    while i < w {
        if i > 0 { s = s + ", "; }
        s = s + "w" + str(i) + ": best_w" + str(i);
        i += 1;
    }
    s = s + " };\n";
    s = s + "    print(\"best_coord\", 0, 0, 0, 0);\n";
    s = s + "    var bx = 0;\n";
    s = s + "    var by = 0;\n";
    s = s + "    var bz = 0;\n";
    s = s + "    var b = 0;\n";
    s = s + "    while b < n - 1 {\n";
    s = s + "        let d = getdir(bp, b);\n";
    s = s + "        if d == 0 { bx += 1; }\n";
    s = s + "        if d == 1 { bx -= 1; }\n";
    s = s + "        if d == 2 { by += 1; }\n";
    s = s + "        if d == 3 { by -= 1; }\n";
    s = s + "        if d == 4 { bz += 1; }\n";
    s = s + "        if d == 5 { bz -= 1; }\n";
    s = s + "        b += 1;\n";
    s = s + "        print(\"best_coord\", b, bx, by, bz);\n";
    s = s + "    }\n";
    s = s + "    print(\"rewound_coord\", 0, 0, 0, 0);\n";
    s = s + "    var rx = 0;\n";
    s = s + "    var ry = 0;\n";
    s = s + "    var rz = 0;\n";
    s = s + "    var q = 0;\n";
    s = s + "    while q < n - 1 {\n";
    s = s + "        let rd = getdir(p, q);\n";
    s = s + "        if rd == 0 { rx += 1; }\n";
    s = s + "        if rd == 1 { rx -= 1; }\n";
    s = s + "        if rd == 2 { ry += 1; }\n";
    s = s + "        if rd == 3 { ry -= 1; }\n";
    s = s + "        if rd == 4 { rz += 1; }\n";
    s = s + "        if rd == 5 { rz -= 1; }\n";
    s = s + "        q += 1;\n";
    s = s + "        print(\"rewound_coord\", q, rx, ry, rz);\n";
    s = s + "    }\n";
    s = s + "    print(\"anastasis_end\");\n";
    s = s + "    return ok;\n";
    s = s + "}\n";
    return s;
}

host fn emit_model(tag: str, seq: str, bitmask: str, n: i64, steps: i64, seed: i64) -> str {
    let w = (n - 2) / 21 + 1;
    var s = "";
    var i = 0;
    s = s + "// anastasis — Phase 9: " + tag + " from a real FASTA sequence.\n";
    s = s + "//\n";
    s = s + "// " + str(n) + " residues. 3 bits per bond, 21 bonds per i64 word.\n";
    s = s + "// sequence " + seq + "\n";
    s = s + "// hp       " + bitmask + "\n";
    s = s + "// GENERATED by tools/import_fasta.cy — edit the importer, not this file.\n\n";
    s = s + "struct P {\n";
    i = 0;
    while i < w {
        s = s + "    w" + str(i) + ": i64,\n";
        i += 1;
    }
    s = s + "}\n\n";
    s = s + "struct M {\n";
    i = 0;
    while i < w {
        s = s + "    d" + str(i) + ": i64,\n";
        i += 1;
    }
    s = s + "    acc: i64,\n";
    s = s + "}\n\n";
    s = s + "rev host fn apply(p: P, m: M) -> P {\n";
    i = 0;
    while i < w {
        s = s + "    var a" + str(i) + " = p.w" + str(i) + ";\n";
        i += 1;
    }
    s = s + "    if m.acc == 1 {\n";
    i = 0;
    while i < w {
        s = s + "        a" + str(i) + " ^= m.d" + str(i) + ";\n";
        i += 1;
    }
    s = s + "    } else {\n";
    i = 0;
    while i < w {
        s = s + "        a" + str(i) + " ^= 0;\n";
        i += 1;
    }
    s = s + "    } fi (m.acc == 1);\n";
    s = s + "    return P { ";
    i = 0;
    while i < w {
        if i > 0 { s = s + ", "; }
        s = s + "w" + str(i) + ": a" + str(i);
        i += 1;
    }
    s = s + " };\n";
    s = s + "}\n\n";
    s = s + "host fn getdir(p: P, b: i64) -> i64 {\n";
    s = s + "    let wi = b / 21;\n";
    s = s + "    let off = 3 * (b % 21);\n";
    s = s + "    var wv = 0;\n";
    i = 0;
    while i < w {
        s = s + "    if wi == " + str(i) + " { wv = p.w" + str(i) + "; }\n";
        i += 1;
    }
    s = s + "    return bitand(shr(wv, off), 7);\n";
    s = s + "}\n\n";
    s = s + emit_energy();
    s = s + emit_main(tag, bitmask, n, w, steps, seed);
    return s;
}

// --- ingest -----------------------------------------------------------------

host fn base_tag(path: str) -> str {
    var start = 0;
    var i = 0;
    while i < len(path) {
        if slice_str(path, i, i + 1) == "/" { start = i + 1; }
        i += 1;
    }
    var end = len(path);
    i = start;
    while i < len(path) {
        if slice_str(path, i, i + 1) == "." { end = i; }
        i += 1;
    }
    return slice_str(path, start, end);
}

host fn int_or(s: str, d: i64) -> i64 {
    let v = i64(parse_num(s));
    if v > 0 { return v; }
    return d;
}

host fn do_import(inp: str, outp: str, steps: i64, seed: i64) -> i64 {
    let text = read_file(inp);
    let lines = split(text, "\n");
    var header = "";
    var seq = "";
    var bad = 0;
    var nh = 0;
    var multi = 0;
    var stray = 0;
    var i = 0;
    while i < len(lines) {
        var ln = lines[i];
        let L = len(ln);
        if L > 0 {
            if slice_str(ln, L - 1, L) == "\r" { ln = slice_str(ln, 0, L - 1); }
        }
        if len(ln) > 0 {
            let c0 = slice_str(ln, 0, 1);
            if c0 == ">" {
                if nh == 0 {
                    header = slice_str(ln, 1, len(ln));
                    nh = 1;
                } else {
                    multi = 1;
                }
            } else {
                if c0 != ";" {
                    if nh == 0 { stray = 1; }
                    var j = 0;
                    while j < len(ln) {
                        let ch = slice_str(ln, j, j + 1);
                        let code = aa_code(ch);
                        if code >= 0 {
                            seq = seq + upper(ch);
                        } else {
                            let is_space = ch == " ";
                            let is_tab = ch == "\t";
                            if is_space == false && is_tab == false {
                                bad = 1;
                            }
                        }
                        j += 1;
                    }
                }
            }
        }
        i += 1;
    }
    if nh == 0 {
        print("missing_header");
        print("result invalid");
        return 1;
    }
    if stray == 1 {
        print("sequence_before_header");
        print("result invalid");
        return 1;
    }
    if multi == 1 {
        print("multiple_records");
        print("result invalid");
        return 1;
    }
    if bad == 1 {
        print("invalid_residue");
        print("result invalid");
        return 1;
    }
    if len(seq) == 0 {
        print("empty_sequence");
        print("result invalid");
        return 1;
    }
    let n = len(seq);
    print("input " + inp);
    print("id " + header);
    print("length", n);

    var c = 0;
    while c < 20 {
        var cnt = 0;
        var t = 0;
        while t < n {
            let code = aa_code(slice_str(seq, t, t + 1));
            if code == c { cnt += 1; }
            t += 1;
        }
        if cnt > 0 { print("residue", res3(c), cnt); }
        c += 1;
    }

    var hcount = 0;
    var pcount = 0;
    var bitmask = "";
    var k = 0;
    while k < n {
        let code = aa_code(slice_str(seq, k, k + 1));
        let hp = hp_of(code);
        if hp == 1 {
            hcount += 1;
            bitmask = bitmask + "1";
        } else {
            pcount += 1;
            bitmask = bitmask + "0";
        }
        k += 1;
    }
    print("hydrophobic", hcount);
    print("polar", pcount);
    print("hp_bitmask " + bitmask);

    let tag = base_tag(outp);
    let model = emit_model(tag, seq, bitmask, n, steps, seed);
    write_file(outp, model);
    print("wrote " + outp);
    print("model_bytes", len(model));
    print("result ok");
    return 0;
}

host fn main() -> i64 {
    let cfg = read_file("import_job.txt");
    let lines = split(cfg, "\n");
    var inp = "";
    var outp = "";
    var steps = 50000;
    var seed = 123456789;
    if len(lines) > 0 { inp = lines[0]; }
    if len(lines) > 1 { outp = lines[1]; }
    if len(lines) > 2 { steps = int_or(lines[2], 50000); }
    if len(lines) > 3 { seed = int_or(lines[3], 123456789); }
    if len(inp) == 0 {
        print("result invalid");
        return 2;
    }
    if len(outp) == 0 {
        print("result invalid");
        return 2;
    }
    return do_import(inp, outp, steps, seed);
}
