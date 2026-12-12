// tools/export_pdb.cy — Phase 9: Protein Data Bank export.
//
//   bin/anastasis export --pdb docs/trp_cage_folded.pdb
//
// Pure Coyote. Reads the job file `export_job.txt`:
//
//   line 0: model run log (run9.txt)
//   line 1: input FASTA path
//   line 2: certificate path
//   line 3: folded PDB output path
//   line 4: rewound PDB output path
//
// It decodes the packed 3-bit-per-bond 3D walk into C-alpha coordinates
// scaled to 3.8 A peptide-bond spacing, maps the FASTA residues to their
// three-letter names, and writes valid PDB records for both the best
// folded conformation and the rewound initial extended chain. It then
// verifies that the rewound coordinates are exactly (i * 3.8, 0, 0).
// No Python, no external library, no float.

cap fs

struct Coords {
    xs: [i64],
    ys: [i64],
    zs: [i64],
    n: i64,
}

// --- residue names ----------------------------------------------------------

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

// --- formatting -------------------------------------------------------------

host fn pad_left(s: str, n: i64) -> str {
    var buf = s;
    while len(buf) < n { buf = " " + buf; }
    return buf;
}

// milli-units -> fixed 3-decimal string, e.g. 3800 -> "3.800"
host fn fixed3(m: i64) -> str {
    var neg = 0;
    var a = m;
    if a < 0 {
        neg = 1;
        a = 0 - a;
    }
    let ip = a / 1000;
    let fp = a % 1000;
    var s = "";
    if neg == 1 { s = "-"; }
    s = s + str(ip) + ".";
    s = s + str(fp / 100);
    s = s + str((fp / 10) % 10);
    s = s + str(fp % 10);
    return s;
}

// --- parsing ----------------------------------------------------------------

host fn read_seq(path: str) -> str {
    let text = read_file(path);
    let lines = split(text, "\n");
    var seq = "";
    var i = 0;
    while i < len(lines) {
        var ln = lines[i];
        let L = len(ln);
        if L > 0 {
            if slice_str(ln, L - 1, L) == "\r" { ln = slice_str(ln, 0, L - 1); }
        }
        if len(ln) > 0 {
            let c0 = slice_str(ln, 0, 1);
            if c0 != ">" && c0 != ";" {
                var j = 0;
                while j < len(ln) {
                    let ch = slice_str(ln, j, j + 1);
                    let code = aa_code(ch);
                    if code >= 0 {
                        seq = seq + ch;
                    } else {
                        let is_space = ch == " ";
                        let is_tab = ch == "\t";
                        if is_space == false && is_tab == false { return ""; }
                    }
                    j += 1;
                }
            }
        }
        i += 1;
    }
    return seq;
}

host fn trim_str(s: str) -> str {
    var a = 0;
    var b = len(s);
    while a < b && slice_str(s, a, a + 1) == " " { a += 1; }
    while b > a && slice_str(s, b - 1, b) == " " { b -= 1; }
    return slice_str(s, a, b);
}

host fn str_after(text: str, key: str) -> str {
    let lines = split(text, "\n");
    var i = 0;
    while i < len(lines) {
        let p = split(lines[i], " ");
        if len(p) >= 2 && p[0] == key {
            return trim_str(slice_str(lines[i], len(key) + 1, len(lines[i])));
        }
        i += 1;
    }
    return "";
}

host fn num_after(text: str, key: str) -> i64 {
    let lines = split(text, "\n");
    var i = 0;
    while i < len(lines) {
        let p = split(lines[i], " ");
        var j = 0;
        while j + 1 < len(p) {
            if p[j] == key {
                return i64(parse_num(p[j + 1]));
            }
            j += 1;
        }
        i += 1;
    }
    return 0;
}

host fn collect(text: str, tag: str) -> Coords {
    let lines = split(text, "\n");
    var xs: [i64] = [];
    var ys: [i64] = [];
    var zs: [i64] = [];
    var i = 0;
    while i < len(lines) {
        let p = split(lines[i], " ");
        if len(p) >= 5 && p[0] == tag {
            push(xs, i64(parse_num(p[2])));
            push(ys, i64(parse_num(p[3])));
            push(zs, i64(parse_num(p[4])));
        }
        i += 1;
    }
    return Coords { xs: xs, ys: ys, zs: zs, n: len(xs) };
}

// --- PDB records ------------------------------------------------------------

host fn pdb_text(tag: str, seq: str, c: Coords, energy: i64, steps: i64, cert_sha: str) -> str {
    var s = "HEADER    ANASTASIS PROTEIN FOLD\n";
    s = s + "REMARK   1 " + tag + "\n";
    s = s + "REMARK   2 RESIDUES " + str(c.n) + "\n";
    s = s + "REMARK   3 ENERGY " + str(energy) + " STEPS " + str(steps) + "\n";
    s = s + "REMARK   4 CERTIFICATE SHA256 " + cert_sha + "\n";
    s = s + "REMARK   5 REVERSIBLE APPLY_INV^N O APPLY^N = ID\n";
    var i = 0;
    while i < c.n {
        let code = aa_code(slice_str(seq, i, i + 1));
        let rn = res3(code);
        let x = c.xs[i] * 3800;
        let y = c.ys[i] * 3800;
        let z = c.zs[i] * 3800;
        s = s + "ATOM  " + pad_left(str(i + 1), 5) + " " + " CA " + " " + rn + " " + "A" + pad_left(str(i + 1), 4) + "    " + pad_left(fixed3(x), 8) + pad_left(fixed3(y), 8) + pad_left(fixed3(z), 8) + "  1.00  0.00           C\n";
        i += 1;
    }
    i = 0;
    while i + 1 < c.n {
        s = s + "CONECT" + pad_left(str(i + 1), 5) + pad_left(str(i + 2), 5) + "\n";
        i += 1;
    }
    s = s + "END\n";
    return s;
}

// Off-lattice export: coordinates are already milli-angstrom integers, so
// they are written without rescaling. This is what makes the rewound PDB
// byte-identical, coordinate for coordinate, to the input structure.
host fn pdb_text_off(tag: str, seq: str, c: Coords, energy: i64, steps: i64,
                     cert_sha: str, source: str) -> str {
    var s = "HEADER    ANASTASIS OFF-LATTICE PROTEIN\n";
    s = s + "REMARK   1 " + tag + "\n";
    s = s + "REMARK   2 RESIDUES " + str(c.n) + "\n";
    s = s + "REMARK   3 ENERGY " + str(energy) + " STEPS " + str(steps) + "\n";
    s = s + "REMARK   4 CERTIFICATE SHA256 " + cert_sha + "\n";
    s = s + "REMARK   5 REVERSIBLE APPLY_INV^N O APPLY^N = ID\n";
    s = s + "REMARK   6 COORDINATES MILLI-ANGSTROM SOURCE " + source + "\n";
    var i = 0;
    while i < c.n {
        let code = aa_code(slice_str(seq, i, i + 1));
        let rn = res3(code);
        s = s + "ATOM  " + pad_left(str(i + 1), 5) + " " + " CA " + " " + rn + " " + "A" + pad_left(str(i + 1), 4) + "    " + pad_left(fixed3(c.xs[i]), 8) + pad_left(fixed3(c.ys[i]), 8) + pad_left(fixed3(c.zs[i]), 8) + "  1.00  0.00           C\n";
        i += 1;
    }
    i = 0;
    while i + 1 < c.n {
        s = s + "CONECT" + pad_left(str(i + 1), 5) + pad_left(str(i + 2), 5) + "\n";
        i += 1;
    }
    s = s + "END\n";
    return s;
}

host fn main() -> i64 {
    let cfg = read_file("export_job.txt");
    let lines = split(cfg, "\n");
    var runp = "run9.txt";
    var fastap = "examples/trp_cage_1l2y.fasta";
    var certp = "certs/trp_cage.cert.json";
    var folded = "docs/trp_cage_folded.pdb";
    var rewound = "docs/trp_cage_rewound.pdb";
    var mode = "lattice";
    var normp = "";
    var source = "unknown";
    if len(lines) > 0 { runp = lines[0]; }
    if len(lines) > 1 { fastap = lines[1]; }
    if len(lines) > 2 { certp = lines[2]; }
    if len(lines) > 3 { folded = lines[3]; }
    if len(lines) > 4 { rewound = lines[4]; }
    if len(lines) > 5 { mode = trim_str(lines[5]); }
    if len(lines) > 6 { normp = trim_str(lines[6]); }
    if len(lines) > 7 { source = trim_str(lines[7]); }

    let run = read_file(runp);
    let cert_sha = sha256(read_file(certp));

    if mode == "offlattice" {
        let seq = str_after(run, "sequence");
        let steps = num_after(run, "steps");
        let e0 = num_after(run, "energy_start");
        let e1 = num_after(run, "energy_end");
        let fc = collect(run, "folded_coord");
        let rc = collect(run, "rewound_coord");
        let ic = collect(read_file(normp), "coord");
        if fc.n != rc.n || fc.n != ic.n || len(seq) != fc.n || fc.n < 2 {
            print("coordinate_count_mismatch", fc.n, rc.n, ic.n, len(seq));
            print("result invalid");
            return 1;
        }
        var ok = 1;
        var i = 0;
        while i < ic.n {
            if rc.xs[i] != ic.xs[i] { ok = 0; }
            if rc.ys[i] != ic.ys[i] { ok = 0; }
            if rc.zs[i] != ic.zs[i] { ok = 0; }
            i += 1;
        }
        var moved = 0;
        i = 0;
        while i < ic.n {
            if fc.xs[i] != ic.xs[i] || fc.ys[i] != ic.ys[i] || fc.zs[i] != ic.zs[i] {
                moved += 1;
            }
            i += 1;
        }
        let ft = pdb_text_off("folded off-lattice conformation", seq, fc, e1, steps, cert_sha, source);
        let rt = pdb_text_off("rewound input structure", seq, rc, e0, steps, cert_sha, source);
        write_file(folded, ft);
        write_file(rewound, rt);
        print("folded " + folded);
        print("rewound " + rewound);
        print("atoms", fc.n);
        print("steps", steps);
        print("energy_start", e0);
        print("energy_end", e1);
        print("moved_atoms", moved);
        if ok == 1 {
            print("rewound_matches input_structure");
        } else {
            print("rewound_mismatch");
        }
        if moved > 0 {
            print("folded_moved from the input structure");
        } else {
            print("folded_static");
        }
        if ok == 1 && moved > 0 {
            print("result ok");
            return 0;
        }
        print("result invalid");
        return 1;
    }

    let seq = read_seq(fastap);

    let energy = num_after(run, "best_energy");
    let steps = num_after(run, "steps");
    let fc = collect(run, "best_coord");
    let rc = collect(run, "rewound_coord");

    if len(seq) != fc.n {
        print("sequence_length_mismatch", len(seq), fc.n);
        print("result invalid");
        return 1;
    }

    let ft = pdb_text("folded best conformation", seq, fc, energy, steps, cert_sha);
    let rt = pdb_text("rewound initial extended chain", seq, rc, 0, steps, cert_sha);
    write_file(folded, ft);
    write_file(rewound, rt);

    var ok = 1;
    if rc.n != fc.n { ok = 0; }
    var i = 0;
    while i < rc.n {
        if rc.xs[i] != i { ok = 0; }
        if rc.ys[i] != 0 { ok = 0; }
        if rc.zs[i] != 0 { ok = 0; }
        i += 1;
    }

    print("folded " + folded);
    print("rewound " + rewound);
    print("atoms", fc.n);
    print("energy", energy);
    print("steps", steps);
    if ok == 1 {
        print("rewound_matches initial_extended_chain");
        print("result ok");
        return 0;
    }
    print("rewound_mismatch");
    print("result invalid");
    return 1;
}
