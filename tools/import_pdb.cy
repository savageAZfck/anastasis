// tools/import_pdb.cy — Phase 10: experimental PDB ingestion.
//
//   bin/anastasis import-pdb examples/pdb/1L2Y.pdb --out src/offlattice.cy
//
// Pure Coyote. Reads the job file `import_pdb_job.txt`:
//
//   line 0: input PDB path
//   line 1: output normalized-coordinate path
//   line 2: chain id filter ("" = the first chain seen)
//   line 3: model index (0 = all records, 1 = first MODEL)
//   line 4: optional FASTA override ("" = residue names from the PDB)
//
// It extracts `ATOM ... CA` records from one model, validates the chain,
// quantizes each coordinate to exact milli-angstrom (1 A = 1000 units)
// integers, and writes a deterministic normalized coordinate file. The
// emitter `tools/gen_offlattice.cy` consumes that file and writes the
// reversible model. No float ever reaches the kernel: the parser divides
// the decimal field by hand and keeps three fractional digits.
//
// Rejections are fail-closed: unknown residues, non-increasing residue
// numbers, a missing chain, a missing model, or fewer than two residues
// all return non-zero with a named reason.

cap fs

// --- small string helpers ---------------------------------------------------

host fn trim(s: str) -> str {
    var a = 0;
    var b = len(s);
    while a < b && slice_str(s, a, a + 1) == " " { a += 1; }
    while b > a && slice_str(s, b - 1, b) == " " { b -= 1; }
    return slice_str(s, a, b);
}

host fn is_digit(c: str) -> i64 {
    if c == "0" { return 1; }
    if c == "1" { return 1; }
    if c == "2" { return 1; }
    if c == "3" { return 1; }
    if c == "4" { return 1; }
    if c == "5" { return 1; }
    if c == "6" { return 1; }
    if c == "7" { return 1; }
    if c == "8" { return 1; }
    if c == "9" { return 1; }
    return 0;
}

host fn dig(c: str) -> i64 {
    if c == "0" { return 0; }
    if c == "1" { return 1; }
    if c == "2" { return 2; }
    if c == "3" { return 3; }
    if c == "4" { return 4; }
    if c == "5" { return 5; }
    if c == "6" { return 6; }
    if c == "7" { return 7; }
    if c == "8" { return 8; }
    if c == "9" { return 9; }
    return 0;
}

// A coordinate field is valid only as [sign] digits [. digits] with
// at least one digit — garbage must reject, never silently read as 0.
host fn coord_ok(s: str, lo: i64, hi: i64) -> i64 {
    var a = lo;
    while a < hi && slice_str(s, a, a + 1) == " " { a += 1; }
    if a < hi {
        let c = slice_str(s, a, a + 1);
        if c == "-" || c == "+" { a += 1; }
    }
    var digits = 0;
    var dots = 0;
    while a < hi {
        let c = slice_str(s, a, a + 1);
        if c == "." {
            dots += 1;
            if dots > 1 { return 0; }
        } else {
            if is_digit(c) == 0 && c != " " { return 0; }
            if is_digit(c) == 1 { digits += 1; }
        }
        a += 1;
    }
    if digits == 0 { return 0; }
    return 1;
}

// "-8.608" in columns [lo,hi) -> -8608 milli-angstrom. Exactly three
// fractional digits are kept; extra digits are truncated, never rounded.
host fn parse_milli(s: str, lo: i64, hi: i64) -> i64 {
    var a = lo;
    while a < hi && slice_str(s, a, a + 1) == " " { a += 1; }
    var neg = 0;
    if a < hi {
        let c = slice_str(s, a, a + 1);
        if c == "-" { neg = 1; a += 1; }
        if c == "+" { a += 1; }
    }
    var ip = 0;
    var fp = 0;
    var fd = 0;
    var seen = 0;
    while a < hi {
        let c = slice_str(s, a, a + 1);
        if c == "." {
            seen = 1;
        } else {
            if is_digit(c) == 1 {
                let d = dig(c);
                if seen == 0 {
                    ip = ip * 10 + d;
                } else {
                    if fd < 3 {
                        fp = fp * 10 + d;
                        fd += 1;
                    }
                }
            }
        }
        a += 1;
    }
    while fd < 3 {
        fp = fp * 10;
        fd += 1;
    }
    var v = ip * 1000 + fp;
    if neg == 1 { v = 0 - v; }
    return v;
}

host fn leading_int(s: str) -> i64 {
    var a = 0;
    var neg = 0;
    while a < len(s) && slice_str(s, a, a + 1) == " " { a += 1; }
    if a < len(s) && slice_str(s, a, a + 1) == "-" { neg = 1; a += 1; }
    var v = 0;
    while a < len(s) {
        let c = slice_str(s, a, a + 1);
        if is_digit(c) == 1 {
            v = v * 10 + dig(c);
            a += 1;
        } else {
            a = len(s);
        }
    }
    if neg == 1 { v = 0 - v; }
    return v;
}

host fn ends_with(s: str, suf: str) -> i64 {
    let n = len(s);
    let m = len(suf);
    if m > n { return 0; }
    if slice_str(s, n - m, n) == suf { return 1; }
    return 0;
}

// --- residue alphabet -------------------------------------------------------

host fn res1(name: str) -> str {
    if name == "ALA" { return "A"; }
    if name == "CYS" { return "C"; }
    if name == "ASP" { return "D"; }
    if name == "GLU" { return "E"; }
    if name == "PHE" { return "F"; }
    if name == "GLY" { return "G"; }
    if name == "HIS" { return "H"; }
    if name == "ILE" { return "I"; }
    if name == "LYS" { return "K"; }
    if name == "LEU" { return "L"; }
    if name == "MET" { return "M"; }
    if name == "ASN" { return "N"; }
    if name == "PRO" { return "P"; }
    if name == "GLN" { return "Q"; }
    if name == "ARG" { return "R"; }
    if name == "SER" { return "S"; }
    if name == "THR" { return "T"; }
    if name == "VAL" { return "V"; }
    if name == "TRP" { return "W"; }
    if name == "TYR" { return "Y"; }
    return "X";
}

host fn is_aa(c: str) -> i64 {
    if c == "A" { return 1; }
    if c == "C" { return 1; }
    if c == "D" { return 1; }
    if c == "E" { return 1; }
    if c == "F" { return 1; }
    if c == "G" { return 1; }
    if c == "H" { return 1; }
    if c == "I" { return 1; }
    if c == "K" { return 1; }
    if c == "L" { return 1; }
    if c == "M" { return 1; }
    if c == "N" { return 1; }
    if c == "P" { return 1; }
    if c == "Q" { return 1; }
    if c == "R" { return 1; }
    if c == "S" { return 1; }
    if c == "T" { return 1; }
    if c == "V" { return 1; }
    if c == "W" { return 1; }
    if c == "Y" { return 1; }
    return 0;
}

// first FASTA record only; rejects anything that is not IUPAC
host fn read_fasta(path: str) -> str {
    let text = read_file(path);
    let lines = split(text, "\n");
    var seq = "";
    var nh = 0;
    var done = 0;
    var i = 0;
    while i < len(lines) {
        var ln = lines[i];
        if len(ln) > 0 && slice_str(ln, len(ln) - 1, len(ln)) == "\r" {
            ln = slice_str(ln, 0, len(ln) - 1);
        }
        if len(ln) > 0 {
            let c0 = slice_str(ln, 0, 1);
            if c0 == ">" {
                if nh == 1 { done = 1; }
                nh = 1;
            } else {
                if c0 != ";" && done == 0 {
                    var j = 0;
                    while j < len(ln) {
                        let ch = slice_str(ln, j, j + 1);
                        if is_aa(ch) == 1 {
                            seq = seq + ch;
                        } else {
                            if ch != " " && ch != "\t" { return "!"; }
                        }
                        j += 1;
                    }
                }
            }
        }
        i += 1;
    }
    return seq;
}

// --- normalized output ------------------------------------------------------

host fn main() -> i64 {
    let cfg = read_file("import_pdb_job.txt");
    let cl = split(cfg, "\n");
    var inp = "";
    var outp = "";
    var chain_filter = "";
    var want_model = 1;
    var fasta = "";
    if len(cl) > 0 { inp = trim(cl[0]); }
    if len(cl) > 1 { outp = trim(cl[1]); }
    if len(cl) > 2 { chain_filter = trim(cl[2]); }
    if len(cl) > 3 { want_model = leading_int(cl[3]); }
    if len(cl) > 4 { fasta = trim(cl[4]); }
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

    let text = read_file(inp);
    let ls = split(text, "\n");
    var xs: [i64] = [];
    var ys: [i64] = [];
    var zs: [i64] = [];
    var seq = "";
    var bad_res = 0;
    var bad_order = 0;
    var bad_coord = 0;
    var saw_model = 0;
    var model_no = 0;
    var in_model = 1;
    var chain = "";
    var last_res = -1000000;
    var atoms = 0;
    var i = 0;
    while i < len(ls) {
        var ln = ls[i];
        if len(ln) > 0 && slice_str(ln, len(ln) - 1, len(ln)) == "\r" {
            ln = slice_str(ln, 0, len(ln) - 1);
        }
        if len(ln) >= 5 && slice_str(ln, 0, 5) == "MODEL" {
            saw_model = 1;
            model_no += 1;
            in_model = 0;
            if want_model == 0 { in_model = 1; }
            if model_no == want_model { in_model = 1; }
        } else {
            if len(ln) >= 6 && slice_str(ln, 0, 6) == "ENDMDL" {
                in_model = 0;
            } else {
                if in_model == 1 && len(ln) >= 54 && slice_str(ln, 0, 4) == "ATOM" {
                    let atom = trim(slice_str(ln, 12, 16));
                    let alt = trim(slice_str(ln, 16, 17));
                    if atom == "CA" && (alt == "" || alt == "A") {
                        let rn = trim(slice_str(ln, 17, 20));
                        let ch = trim(slice_str(ln, 21, 22));
                        if chain_filter == "" || ch == chain_filter {
                            let rs = trim(slice_str(ln, 22, 26));
                            let rnum = leading_int(rs);
                            if rnum <= last_res { bad_order = 1; }
                            last_res = rnum;
                            let r1 = res1(rn);
                            if r1 == "X" { bad_res = 1; }
                            if chain == "" { chain = ch; }
                            if ch != chain { bad_order = 1; }
                            if coord_ok(ln, 30, 38) == 0 || coord_ok(ln, 38, 46) == 0 || coord_ok(ln, 46, 54) == 0 { bad_coord = 1; }
                            push(xs, parse_milli(ln, 30, 38));
                            push(ys, parse_milli(ln, 38, 46));
                            push(zs, parse_milli(ln, 46, 54));
                            seq = seq + r1;
                            atoms += 1;
                        }
                    }
                }
            }
        }
        i += 1;
    }

    let n = len(xs);
    print("input " + inp);
    print("model " + str(want_model));
    print("chain " + chain);
    print("residues", n);
    print("atoms", atoms);

    if saw_model == 1 && want_model != 0 && model_no < want_model {
        print("model_not_found");
        print("result invalid");
        return 1;
    }
    if n < 2 {
        print("too_few_residues");
        print("result invalid");
        return 1;
    }
    if bad_res == 1 {
        print("unknown_residue");
        print("result invalid");
        return 1;
    }
    if bad_order == 1 {
        print("nonmonotonic_residues");
        print("result invalid");
        return 1;
    }
    if bad_coord == 1 {
        print("bad_coordinate");
        print("result invalid");
        return 1;
    }
    if len(seq) != n {
        print("sequence_length_mismatch");
        print("result invalid");
        return 1;
    }

    if fasta != "" {
        let fs = read_fasta(fasta);
        if fs == "!" {
            print("invalid_fasta");
            print("result invalid");
            return 1;
        }
        if len(fs) != n {
            print("fasta_length_mismatch", len(fs), n);
            print("result invalid");
            return 1;
        }
        seq = fs;
    }

    print("sequence " + seq);
    print("scale_milli 1000");

    var grid = 0;
    i = 0;
    while i < n {
        if xs[i] % 3800 == 0 { grid += 1; }
        if ys[i] % 3800 == 0 { grid += 1; }
        if zs[i] % 3800 == 0 { grid += 1; }
        print("coord", i, xs[i], ys[i], zs[i]);
        i += 1;
    }
    print("lattice_coordinates", grid);

    var buf = "anastasis-offlattice-input/1\n";
    buf = buf + "source " + inp + "\n";
    buf = buf + "chain " + chain + "\n";
    buf = buf + "model " + str(want_model) + "\n";
    buf = buf + "residues " + str(n) + "\n";
    buf = buf + "scale_milli 1000\n";
    buf = buf + "seq " + seq + "\n";
    i = 0;
    while i < n {
        buf = buf + "coord " + str(i) + " " + str(xs[i]) + " " + str(ys[i]) + " " + str(zs[i]) + "\n";
        i += 1;
    }
    write_file(outp, buf);
    print("wrote " + outp);
    print("normalized_bytes", len(buf));
    print("result ok");
    return 0;
}
