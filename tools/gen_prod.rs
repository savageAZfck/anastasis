// gen_prod — generator for src/prod_md.cy (production reversible MD).
// Usage: gen_prod <input.pdb> > src/prod_md.cy
// Reads model-1 chain-A C-alpha coords + B-factors; emits a Coyote
// program whose forces are SEQUENCE-DERIVED ONLY (universal bonds,
// generic LJ contacts, screened Coulomb). Native coordinates appear
// only as scoring targets and the refinement decoy initial condition.

use std::fmt::Write as _;
use std::io::Write as _;

#[derive(Clone)]
struct Residue {
    name: String,
    x: i64,
    y: i64,
    z: i64,
    b: f64,
}

fn parse_pdb(path: &str) -> Vec<Residue> {
    let text = std::fs::read_to_string(path).expect("read pdb");
    let mut out = Vec::new();
    for line in text.lines() {
        if line.starts_with("ENDMDL") && !out.is_empty() {
            break;
        }
        if !line.starts_with("ATOM") {
            continue;
        }
        let atom_name = line.get(12..16).unwrap_or("").trim();
        if atom_name != "CA" {
            continue;
        }
        let chain = line.get(21..22).unwrap_or("");
        if !chain.is_empty() && chain != "A" {
            continue;
        }
        let res_name = line.get(17..20).unwrap_or("").trim().to_string();
        let pf = |a: usize, b: usize| -> f64 {
            line.get(a..b).unwrap_or("0").trim().parse().unwrap_or(0.0)
        };
        out.push(Residue {
            name: res_name,
            x: (pf(30, 38) * 1000.0).round() as i64,
            y: (pf(38, 46) * 1000.0).round() as i64,
            z: (pf(46, 54) * 1000.0).round() as i64,
            b: pf(60, 66),
        });
    }
    assert!(out.len() >= 8, "too few CA residues: {}", out.len());
    out
}

// Sequence-only input: residue identities from a FASTA file, coordinates
// zeroed. Generated engines then contain NO native structural data at all
// (scoring literals are zero; scoring is done externally against the
// held-out PDB). Forces are identical: they read residue names only.
fn parse_fasta(path: &str) -> Vec<Residue> {
    let text = std::fs::read_to_string(path).expect("read fasta");
    let mut out = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('>') { continue; }
        for ch in line.chars() {
            let name = match ch {
                'A' => "ALA", 'R' => "ARG", 'N' => "ASN", 'D' => "ASP",
                'C' => "CYS", 'Q' => "GLN", 'E' => "GLU", 'G' => "GLY",
                'H' => "HIS", 'I' => "ILE", 'L' => "LEU", 'K' => "LYS",
                'M' => "MET", 'F' => "PHE", 'P' => "PRO", 'S' => "SER",
                'T' => "THR", 'W' => "TRP", 'Y' => "TYR", 'V' => "VAL",
                _ => panic!("unsupported residue letter in FASTA: {}", ch),
            };
            out.push(Residue { name: name.to_string(), x: 0, y: 0, z: 0, b: 0.0 });
        }
    }
    assert!(out.len() >= 8, "too few residues in FASTA: {}", out.len());
    out
}

include!("ff.rs");

// Integration / protocol constants.
const STEPS_FOLD: i64 = 150000;
const STEPS_REFINE: i64 = 8000;
const STEPS_ENS: i64 = 8000;
const BURN: i64 = 2000;
const SIG_HOT: i64 = 7000;
const SIG_300: i64 = 0;
const SIG_REFINE: i64 = 300;
const SIG_ENS: i64 = 1800;

// ---- superposition-safe scoring helpers -------------------------------
// RMSD is ONLY meaningful after removing rigid-body translation (and, for
// publication, rotation). The program computes centroid-centered RMSD
// (translation-free) at every diagnostic point, and emits final
// coordinates so tools/score.rs can apply an exact Kabsch superposition.
fn sum_st(n: usize, comp: &[&str], c: usize) -> String {
    (0..n).map(|i| format!("st.{}{}", comp[c], i)).collect::<Vec<_>>().join(" + ")
}
fn sum_nat(n: usize, c: usize) -> String {
    (0..n).map(|i| format!("nat[{}]", i * 3 + c)).collect::<Vec<_>>().join(" + ")
}
fn centered_sum(n: usize, comp: &[&str], sm: &[&str], nm: &[&str]) -> String {
    let mut t = Vec::new();
    for i in 0..n {
        for c in 0..3 {
            let a = format!("st.{}{}", comp[c], i);
            let b = format!("nat[{}]", i * 3 + c);
            t.push(format!(
                "(({a} - {m}) - ({b} - {q})) * (({a} - {m}) - ({b} - {q}))",
                a = a, m = sm[c], b = b, q = nm[c]
            ));
        }
    }
    t.join(" + ")
}

// Emit one harmonic spring (in r^2) between atoms i and j.  The kick is
// applied to both velocities, then the workspace is restored so `wimp`
// and `wr2` return to exactly zero (Bennett-uncomputation discipline).
fn emit_spring(s: &mut String, comp: &[&str; 3], i: usize, j: usize, r0sq: i64, den: i64) {
    writeln!(s, "    wr2 += (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
    for c in 0..3 {
        let cn = comp[c];
        let vi = format!("v{}{}", cn, i);
        let vj = format!("v{}{}", cn, j);
        let dd = format!("{}{} - {}{}", cn, j, cn, i);
        writeln!(s, "    wimp += ((wr2 - {}) * ({})) / {};", r0sq, dd, den).unwrap();
        writeln!(s, "    if wimp > 4000 {{ {} += 4000; }} else {{ if wimp < 0 - 4000 {{ {} -= 4000; }} else {{ {} += wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vi, vi, vi).unwrap();
        writeln!(s, "    if wimp > 4000 {{ {} -= 4000; }} else {{ if wimp < 0 - 4000 {{ {} += 4000; }} else {{ {} -= wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vj, vj, vj).unwrap();
        writeln!(s, "    wimp -= ((wr2 - {}) * ({})) / {};", r0sq, dd, den).unwrap();
    }
    writeln!(s, "    wr2 -= (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
}


// Integer energy evaluator, same terms and constants as the force field.
// Used only to rank independent blind trajectories (energy selection);
// it never feeds back into the dynamics.
fn emit_energy(s: &mut String, res: &[Residue]) {
    let n = res.len();
    let names: Vec<&str> = res.iter().map(|r| r.name.as_str()).collect();
    let r2 = |i: usize, j: usize| {
        format!(
            "(s.x{j} - s.x{i}) * (s.x{j} - s.x{i}) + (s.y{j} - s.y{i}) * (s.y{j} - s.y{i}) + (s.z{j} - s.z{i}) * (s.z{j} - s.z{i})",
        )
    };
    let term = |a: String, b: i64, den: i64| {
        format!("((({}) - {}) * (({}) - {})) / {}", a, b, a, b, den)
    };
    writeln!(s, "host fn e_total(s: MD) -> i64 {{").unwrap();
    writeln!(s, "    var e = 0;").unwrap();
    for i in 0..n.saturating_sub(1) {
        let j = i + 1;
        writeln!(s, "    e += {};", term(r2(i, j), BOND_R0SQ, BOND_DEN)).unwrap();
    }
    for i in 0..n.saturating_sub(2) {
        let j = i + 2;
        let r0 = i2_rest3(&names[i], &names[i + 1], &names[i + 2]);
        writeln!(s, "    e += {};", term(r2(i, j), r0 * r0, I2_DEN)).unwrap();
    }
    for i in 0..n.saturating_sub(3) {
        let r0 = i3_rest(&names, i);
        if r0 > 0 {
            writeln!(s, "    e += {};", term(r2(i, i + 3), r0 * r0, I3_DEN)).unwrap();
        }
    }
    for i in 0..n.saturating_sub(4) {
        let r0 = i4_rest(&names, i);
        if r0 > 0 {
            writeln!(s, "    e += {};", term(r2(i, i + 4), r0 * r0, I4_DEN)).unwrap();
        }
    }
    for i in 0..n {
        for j in i + 4..n {
            let q = r2(i, j);
            writeln!(s, "    if {} < {} {{ e += {}; }} else {{ e += 0; }} fi ({} < {});", q, NL_CORE2, term(q.clone(), NL_CORE2, NL_CORE_DEN), q, NL_CORE2).unwrap();
            if j - i >= 5 {
                let w = contact_weight(&res[i].name, &res[j].name);
                if w > 0 {
                    writeln!(s, "    if {} > {} {{ if {} < {} {{ e += {}; }} else {{ e += 0; }} fi ({} < {}); }} else {{ e += 0; }} fi ({} > {});",
                        q, RC2, q, RC_MAX2, term(q.clone(), RC2, ATT_DEN / w), q, RC_MAX2, q, RC2).unwrap();
                }
                writeln!(s, "    if {} < {} {{ e += {}; }} else {{ e += 0; }} fi ({} < {});", q, RIN2, term(q.clone(), RIN2, RIN_DEN), q, RIN2).unwrap();
            }
        }
    }
    writeln!(s, "    return e;").unwrap();
    writeln!(s, "}}").unwrap();
    writeln!(s, "").unwrap();
}

// ---- docking model emitter ------------------------------------------------
//
// `gen_prod --dock <pdb>` emits src/dock.cy: a two-body receptor-ligand
// docking engine in the same fixed-point integer off-lattice style as
// the production engine.  The receptor pocket is the first three C-alpha
// atoms of the PDB; the flexible ligand is three C-alpha atoms from the
// middle of the chain.  Every force term is a linear spring (shifts and
// adds only), so `rev_emit` lowers `dock_step` with zero garbage and
// `enc_rev` can garble it.  `dock_score` uses the same terms as the
// force field, so the energy and the dynamics cannot drift apart.
fn emit_dock(pdb: &str) -> String {
    let res = parse_pdb(pdb);
    assert!(res.len() >= 13, "docking needs at least 13 residues, got {}", res.len());
    let rec_idx = [0usize, 1, 2];
    let lig_idx = [10usize, 11, 12];
    let rec: Vec<&Residue> = rec_idx.iter().map(|&i| &res[i]).collect();
    let lig: Vec<&Residue> = lig_idx.iter().map(|&i| &res[i]).collect();
    let rec_xyz: Vec<[i64; 3]> = rec.iter().map(|r| [r.x, r.y, r.z]).collect();
    let lig_xyz: Vec<[i64; 3]> = lig.iter().map(|r| [r.x, r.y, r.z]).collect();
    let target = dock_pose_target();
    let comp = ["x", "y", "z"];
    let mut s = String::new();

    writeln!(s, "// anastasis — two-body receptor-ligand docking (fixed-point integer).").unwrap();
    writeln!(s, "//").unwrap();
    writeln!(s, "// Receptor pocket: {} {} {} (semi-flexible, harmonic anchors).", rec[0].name, rec[1].name, rec[2].name).unwrap();
    writeln!(s, "// Flexible ligand: {} {} {} (internal bonds + pose translation/rotation/torsion).", lig[0].name, lig[1].name, lig[2].name).unwrap();
    writeln!(s, "// All forces are linear springs in milli-Angstrom fixed point; the").unwrap();
    writeln!(s, "// kernel is gate-lowerable ARX (shifts and adds only), zero garbage.").unwrap();
    writeln!(s, "// GENERATED by tools/gen_prod.rs --dock — edit the generator, not this file.").unwrap();
    writeln!(s, "").unwrap();
    writeln!(s, "// @budget garbage_bits 0").unwrap();
    writeln!(s, "// @budget landauer_joules 0").unwrap();
    writeln!(s, "// @enc rev dock_step").unwrap();
    writeln!(s, "// @dp budget epsilon=1.0 delta=1e-9").unwrap();
    writeln!(s, "// @dp release dp_release mechanism=randomized_response epsilon=0.5 sensitivity=1 flip=0.3775406687981454").unwrap();
    writeln!(s, "").unwrap();

    // struct fields
    let mut fields: Vec<String> = Vec::new();
    for i in 0..3 {
        for c in comp { fields.push(format!("r{c}{i}")); }
        for c in comp { fields.push(format!("vr{i}{c}")); }
    }
    for i in 0..3 {
        for c in comp { fields.push(format!("l{c}{i}")); }
        for c in comp { fields.push(format!("vl{i}{c}")); }
    }
    for f in ["tx", "ty", "tz", "qx", "qy", "qz", "t0", "t1"] { fields.push(f.to_string()); }
    for f in ["vtx", "vty", "vtz", "vqx", "vqy", "vqz", "vt0", "vt1"] { fields.push(f.to_string()); }
    writeln!(s, "struct Dock {{").unwrap();
    for f in &fields { writeln!(s, "    {f}: i64,").unwrap(); }
    writeln!(s, "}}").unwrap();
    writeln!(s, "").unwrap();

    // helper: emit a harmonic spring between two variables with rest vector.
    // force on a: +shl((b - a) - rest, gain); force on b: -shl(...)
    let mut vel_lines: Vec<String> = Vec::new();
    let mut energy_lines: Vec<String> = Vec::new();
    let add_spring = |prefix: &str, ai: usize, aj: usize, rest: [i64; 3], gain: i64, vel: &mut Vec<String>, en: &mut Vec<String>| {
        for (ci, c) in comp.iter().enumerate() {
            let d = format!("(({prefix}{c}{aj} - {prefix}{c}{ai}) - ({rest}))", rest = rest[ci]);
            let f = if gain == 0 { d.clone() } else { format!("shl({d}, {gain})") };
            vel.push(format!("    v{prefix}{ai}{c} += {f};"));
            vel.push(format!("    v{prefix}{aj}{c} -= {f};"));
            en.push(format!("    e += ({d} * {d}) / {DOCK_ENERGY_DEN};"));
        }
    };
    // receptor pocket anchors to fixed rest coordinates
    for i in 0..3 {
        for (ci, c) in comp.iter().enumerate() {
            let rest = rec_xyz[i][ci];
            let d = format!("(r{c}{i} - ({rest}))");
            let f = if DOCK_GAIN_POCKET == 0 { d.clone() } else { format!("shl({d}, {DOCK_GAIN_POCKET})") };
            vel_lines.push(format!("    vr{i}{c} -= {f};"));
            energy_lines.push(format!("    e += ({d} * {d}) / {DOCK_ENERGY_DEN};"));
        }
    }
    // receptor internal springs
    for (i, j) in [(0usize, 1usize), (1, 2)] {
        let rest = [rec_xyz[j][0] - rec_xyz[i][0], rec_xyz[j][1] - rec_xyz[i][1], rec_xyz[j][2] - rec_xyz[i][2]];
        add_spring("r", i, j, rest, DOCK_GAIN_INTERNAL, &mut vel_lines, &mut energy_lines);
    }
    // ligand internal springs
    for (i, j) in [(0usize, 1usize), (1, 2)] {
        let rest = [lig_xyz[j][0] - lig_xyz[i][0], lig_xyz[j][1] - lig_xyz[i][1], lig_xyz[j][2] - lig_xyz[i][2]];
        add_spring("l", i, j, rest, DOCK_GAIN_INTERNAL, &mut vel_lines, &mut energy_lines);
    }
    // receptor-ligand contacts: contracted rest vectors pull the ligand in
    for i in 0..3 {
        for j in 0..3 {
            let rest = dock_rest_vector(rec_xyz[j], lig_xyz[i]);
            // force on ligand i: +shl((rec - lig) - rest); on receptor j: -
            for (ci, c) in comp.iter().enumerate() {
                let d = format!("((r{c}{j} - l{c}{i}) - ({rest}))", rest = rest[ci]);
                let f = if DOCK_GAIN_CONTACT == 0 { d.clone() } else { format!("shl({d}, {DOCK_GAIN_CONTACT})") };
                vel_lines.push(format!("    vl{i}{c} += {f};"));
                vel_lines.push(format!("    vr{j}{c} -= {f};"));
                energy_lines.push(format!("    e += ({d} * {d}) / {DOCK_ENERGY_DEN};"));
            }
        }
    }
    // pose translation/rotation/torsion springs to target and coupling to ligand
    let pose_names = ["tx", "ty", "tz", "qx", "qy", "qz", "t0", "t1"];
    let pose_vel = ["vtx", "vty", "vtz", "vqx", "vqy", "vqz", "vt0", "vt1"];
    for k in 0..8 {
        let p = pose_names[k];
        let vp = pose_vel[k];
        let tgt = target[k];
        let d = format!("({p} - ({tgt}))");
        let f = if DOCK_GAIN_POSE == 0 { d.clone() } else { format!("shl({d}, {DOCK_GAIN_POSE})") };
        vel_lines.push(format!("    {vp} -= {f};"));
        energy_lines.push(format!("    e += ({d} * {d}) / {DOCK_ENERGY_DEN};"));
        // couple pose coordinate to one ligand coordinate (translation/rotation/torsion)
        let (li, ci) = match k {
            0 => (0usize, 0usize), 1 => (1, 1), 2 => (2, 2),
            3 => (0, 1), 4 => (1, 2), 5 => (2, 0),
            6 => (0, 0), _ => (2, 2),
        };
        let c = comp[ci];
        let rest = 0 - lig_xyz[li][ci]; // (pose - ligand) rest at pose=0, ligand=initial
        let d2 = format!("(({p} - l{c}{li}) - ({rest}))");
        let f2 = if DOCK_GAIN_POSE == 0 { d2.clone() } else { format!("shl({d2}, {DOCK_GAIN_POSE})") };
        vel_lines.push(format!("    {vp} -= {f2};"));
        vel_lines.push(format!("    vl{li}{c} += {f2};"));
        energy_lines.push(format!("    e += ({d2} * {d2}) / {DOCK_ENERGY_DEN};"));
    }

    // dock_step
    writeln!(s, "rev host fn dock_step(st: Dock) -> Dock {{").unwrap();
    for f in &fields { writeln!(s, "    var {f} = st.{f};").unwrap(); }
    for l in &vel_lines { writeln!(s, "{l}").unwrap(); }
    // drift all coordinates
    for i in 0..3 {
        for c in comp {
            writeln!(s, "    r{c}{i} += (shr(vr{i}{c}, {DOCK_DRIFT_SHIFT}) - shl(shr(vr{i}{c}, 63), {}));", 64 - DOCK_DRIFT_SHIFT).unwrap();
            writeln!(s, "    l{c}{i} += (shr(vl{i}{c}, {DOCK_DRIFT_SHIFT}) - shl(shr(vl{i}{c}, 63), {}));", 64 - DOCK_DRIFT_SHIFT).unwrap();
        }
    }
    for k in 0..8 {
        let p = pose_names[k];
        let vp = pose_vel[k];
        writeln!(s, "    {p} += (shr({vp}, {DOCK_DRIFT_SHIFT}) - shl(shr({vp}, 63), {}));", 64 - DOCK_DRIFT_SHIFT).unwrap();
    }
    writeln!(s, "    return Dock {{").unwrap();
    for f in &fields { writeln!(s, "        {f}: {f},").unwrap(); }
    writeln!(s, "    }};").unwrap();
    writeln!(s, "}}").unwrap();
    writeln!(s, "").unwrap();

    // dock_score: same terms as the force field
    writeln!(s, "host fn dock_score(st: Dock) -> i64 {{").unwrap();
    for f in &fields { writeln!(s, "    let {f} = st.{f};").unwrap(); }
    writeln!(s, "    var e = 0;").unwrap();
    for l in &energy_lines { writeln!(s, "{l}").unwrap(); }
    writeln!(s, "    return e;").unwrap();
    writeln!(s, "}}").unwrap();
    writeln!(s, "").unwrap();

    // DP release (randomized response)
    writeln!(s, "// Randomized-response release: epsilon=0.5, flip = 1/(e^0.5 + 1).").unwrap();
    writeln!(s, "host fn dp_release(q: i64) -> i64 {{").unwrap();
    writeln!(s, "    let u = rand();").unwrap();
    writeln!(s, "    if u < 0.3775406687981454 {{").unwrap();
    writeln!(s, "        if q == 1 {{ return 0; }}").unwrap();
    writeln!(s, "        return 1;").unwrap();
    writeln!(s, "    }}").unwrap();
    writeln!(s, "    return q;").unwrap();
    writeln!(s, "}}").unwrap();
    writeln!(s, "").unwrap();

    // main
    writeln!(s, "host fn main() -> i64 {{").unwrap();
    writeln!(s, "    var st = Dock {{").unwrap();
    for i in 0..3 {
        for (ci, c) in comp.iter().enumerate() {
            writeln!(s, "        r{c}{i}: {}, vr{i}{c}: 0,", rec_xyz[i][ci]).unwrap();
        }
    }
    for i in 0..3 {
        for (ci, c) in comp.iter().enumerate() {
            writeln!(s, "        l{c}{i}: {}, vl{i}{c}: 0,", lig_xyz[i][ci]).unwrap();
        }
    }
    for p in pose_names { writeln!(s, "        {p}: 0,").unwrap(); }
    for vp in pose_vel { writeln!(s, "        {vp}: 0,").unwrap(); }
    writeln!(s, "    }};").unwrap();
    writeln!(s, "    let e0 = dock_score(st);").unwrap();
    writeln!(s, "    print(\"anastasis dock\");").unwrap();
    writeln!(s, "    print(\"receptor_atoms\", 3);").unwrap();
    writeln!(s, "    print(\"ligand_atoms\", 3);").unwrap();
    writeln!(s, "    print(\"pose_dofs\", 8);").unwrap();
    writeln!(s, "    print(\"steps\", 64);").unwrap();
    writeln!(s, "    print(\"anastasis_begin\");").unwrap();
    writeln!(s, "    var t = 0;").unwrap();
    writeln!(s, "    while t < 64 {{").unwrap();
    writeln!(s, "        st = dock_step(st);").unwrap();
    writeln!(s, "        t += 1;").unwrap();
    writeln!(s, "    }}").unwrap();
    writeln!(s, "    let e1 = dock_score(st);").unwrap();
    writeln!(s, "    print(\"energy_start\", e0);").unwrap();
    writeln!(s, "    print(\"energy_end\", e1);").unwrap();
    writeln!(s, "    print(\"energy_delta\", e1 - e0);").unwrap();
    writeln!(s, "    print(\"final_pose\", st.tx, st.ty, st.tz, st.qx, st.qy, st.qz, st.t0, st.t1);").unwrap();
    writeln!(s, "    print(\"final_ligand\", st.lx0, st.ly0, st.lz0, st.lx1, st.ly1, st.lz1, st.lx2, st.ly2, st.lz2);").unwrap();
    writeln!(s, "    print(\"final_receptor\", st.rx0, st.ry0, st.rz0, st.rx1, st.ry1, st.rz1, st.rx2, st.ry2, st.rz2);").unwrap();
    writeln!(s, "    t = 0;").unwrap();
    writeln!(s, "    while t < 64 {{").unwrap();
    writeln!(s, "        st = uncall dock_step(st);").unwrap();
    writeln!(s, "        t += 1;").unwrap();
    writeln!(s, "    }}").unwrap();
    writeln!(s, "    var ok = 1;").unwrap();
    for i in 0..3 {
        for (ci, c) in comp.iter().enumerate() {
            writeln!(s, "    if st.r{c}{i} != {} {{ ok = 0; }}", rec_xyz[i][ci]).unwrap();
            writeln!(s, "    if st.vr{i}{c} != 0 {{ ok = 0; }}").unwrap();
        }
    }
    for i in 0..3 {
        for (ci, c) in comp.iter().enumerate() {
            writeln!(s, "    if st.l{c}{i} != {} {{ ok = 0; }}", lig_xyz[i][ci]).unwrap();
            writeln!(s, "    if st.vl{i}{c} != 0 {{ ok = 0; }}").unwrap();
        }
    }
    for p in pose_names { writeln!(s, "    if st.{p} != 0 {{ ok = 0; }}").unwrap(); }
    for vp in pose_vel { writeln!(s, "    if st.{vp} != 0 {{ ok = 0; }}").unwrap(); }
    writeln!(s, "    print(\"recovered\", ok);").unwrap();
    writeln!(s, "    let dp = dp_release(1);").unwrap();
    writeln!(s, "    print(\"dp_release_executed\", 1);").unwrap();
    writeln!(s, "    print(\"dp_release\", dp);").unwrap();
    writeln!(s, "    print(\"anastasis_end\");").unwrap();
    writeln!(s, "    if ok == 1 {{").unwrap();
    writeln!(s, "        print(\"result ok\");").unwrap();
    writeln!(s, "        return 0;").unwrap();
    writeln!(s, "    }}").unwrap();
    writeln!(s, "    print(\"result invalid\");").unwrap();
    writeln!(s, "    return 1;").unwrap();
    writeln!(s, "}}").unwrap();
    s
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.get(1).map(|s| s.as_str()) == Some("--dock") {
        let pdb = args.get(2).expect("usage: gen_prod --dock <pdb>");
        print!("{}", emit_dock(pdb));
        return;
    }
    let path = std::env::args().nth(1).expect("usage: gen_prod <input.pdb|.fasta> [rng_seed]");
    let rng_seed: i64 = std::env::args()
        .nth(2)
        .map(|v| v.parse().expect("rng seed must be an integer"))
        .unwrap_or(123456789);
    let res = if path.ends_with(".fasta") || path.ends_with(".fa") || path.ends_with(".faa") {
        parse_fasta(&path)
    } else {
        parse_pdb(&path)
    };
    let n = res.len();
    let nn = n as i64;
    let comp = ["x", "y", "z"];
    let mut s = String::new();

    let fields: Vec<String> = (0..3)
        .flat_map(|c| (0..n).map(move |i| format!("{}{}", comp[c], i)))
        .chain((0..3).flat_map(|c| (0..n).map(move |i| format!("v{}{}", comp[c], i))))
        .collect();
    let ws_fields = ["wr2", "wden", "ws2", "ws4", "ws6", "ws12", "wfs", "wimp"];
    let all_fields: Vec<String> = fields.iter().cloned().chain(ws_fields.iter().map(|x| x.to_string())).collect();

    writeln!(s, "// prod_md — production reversible MD engine (sequence-derived FF).").unwrap();
    writeln!(s, "//").unwrap();
    writeln!(s, "// Forces contain NO native-derived terms. Sequence-derived only:").unwrap();
    writeln!(s, "// universal C-alpha bonds (harmonic in r^2, rest 3.80 A); i,i+2").unwrap();
    writeln!(s, "// virtual-angle springs whose rest follows the central residue").unwrap();
    writeln!(s, "// (PRO 6.6 A polyproline-II, GLY 6.0 A, else 5.6 A); i,i+3 and").unwrap();
    writeln!(s, "// i,i+4 rests in Chou-Fasman helix windows (mean P_alpha >= 100)").unwrap();
    writeln!(s, "// or proline-rich PPII windows; excluded-volume core for every").unwrap();
    writeln!(s, "// non-local pair (|i-j| >= 4, 4.6 A); a soft inner wall and a").unwrap();
    writeln!(s, "// bounded shell attraction for favourable non-local pairs").unwrap();
    writeln!(s, "// (|i-j| >= 5).  Favourable weights follow the coarse-grained motif").unwrap();
    writeln!(s, "// set of Ding, Buldyrev & Dokholyan (Biophys J 88:147, 2005):").unwrap();
    writeln!(s, "// hydrophobic burial (Eisenberg consensus scale), aromatic-aromatic,").unwrap();
    writeln!(s, "// aromatic-proline and Asp/Glu-Lys/Arg salt bridges.").unwrap();
    writeln!(s, "// Native coordinates appear ONLY as scoring targets (RMSD/RMSF),").unwrap();
    writeln!(s, "// as the refinement decoy initial condition, and in the ensemble").unwrap();
    writeln!(s, "// RMSF reference. Thermodynamics: Andersen single-bead velocity").unwrap();
    writeln!(s, "// replacement with old velocities recorded on tape arrays, so").unwrap();
    writeln!(s, "// stochastic runs rewind exactly (uncall md_step + tape restore).").unwrap();
    writeln!(s, "// md_step is a rev host fn: revcheck-exact in the evaluator;").unwrap();
    writeln!(s, "// gate lowering is unsupported for the variable divisions").unwrap();
    writeln!(s, "// (reported honestly by rev_emit). Generated by tools/gen_prod.rs").unwrap();
    writeln!(s, "// from {} ({} residues).", path, n).unwrap();
    writeln!(s, "").unwrap();

    writeln!(s, "struct MD {{ {} }}", all_fields.iter().map(|f| format!("{}: i64", f)).collect::<Vec<_>>().join(", ")).unwrap();
    writeln!(s, "").unwrap();
    writeln!(s, "rev host fn md_step(st: MD) -> MD {{").unwrap();
    for f in &all_fields {
        writeln!(s, "    var {} = st.{};", f, f).unwrap();
    }

    let names: Vec<&str> = res.iter().map(|r| r.name.as_str()).collect();

    // emit one kick block (springs/pairs), indent 4
    let emit_kick = |s: &mut String| {
        // bonds
        for i in 0..n - 1 {
            let j = i + 1;
            writeln!(s, "    wr2 += (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
            for c in 0..3 {
                let cn = comp[c];
                let vi = format!("v{}{}", cn, i);
                let vj = format!("v{}{}", cn, j);
                let dd = format!("{} - {}", format!("{}{}", cn, j), format!("{}{}", cn, i));
                writeln!(s, "    wimp += ((wr2 - {}) * ({})) / {};", BOND_R0SQ, dd, BOND_DEN).unwrap();
                writeln!(s, "    if wimp > 4000 {{ {} += 4000; }} else {{ if wimp < 0 - 4000 {{ {} -= 4000; }} else {{ {} += wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vi, vi, vi).unwrap();
                writeln!(s, "    if wimp > 4000 {{ {} -= 4000; }} else {{ if wimp < 0 - 4000 {{ {} += 4000; }} else {{ {} -= wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vj, vj, vj).unwrap();
                writeln!(s, "    wimp -= ((wr2 - {}) * ({})) / {};", BOND_R0SQ, dd, BOND_DEN).unwrap();
            }
            writeln!(s, "    wr2 -= (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
        }
        // i,i+2 virtual-angle spring; rest from residue identity:
        // PRO extends (polyproline II), GLY flexes, others compact into
        // alpha/3_10-like local geometry. Sequence-only.
        for i in 0..n - 2 {
            let j = i + 2;
            let r0 = i2_rest3(&res[i].name, &res[i + 1].name, &res[i + 2].name);
            let r0sq = r0 * r0;
            writeln!(s, "    wr2 += (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
            for c in 0..3 {
                let cn = comp[c];
                let vi = format!("v{}{}", cn, i);
                let vj = format!("v{}{}", cn, j);
                let dd = format!("{} - {}", format!("{}{}", cn, j), format!("{}{}", cn, i));
                writeln!(s, "    wimp += ((wr2 - {}) * ({})) / {};", r0sq, dd, I2_DEN).unwrap();
                writeln!(s, "    if wimp > 4000 {{ {} += 4000; }} else {{ if wimp < 0 - 4000 {{ {} -= 4000; }} else {{ {} += wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vi, vi, vi).unwrap();
                writeln!(s, "    if wimp > 4000 {{ {} -= 4000; }} else {{ if wimp < 0 - 4000 {{ {} += 4000; }} else {{ {} -= wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vj, vj, vj).unwrap();
                writeln!(s, "    wimp -= ((wr2 - {}) * ({})) / {};", r0sq, dd, I2_DEN).unwrap();
            }
            writeln!(s, "    wr2 -= (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
        }
        // i,i+3 and i,i+4 springs, active only in Chou-Fasman helix
        // windows (sequence-only).  These lock the helical rise/turn so the
        // helix cannot be stretched into a non-native local geometry.
        for i in 0..n.saturating_sub(3) {
            let r0 = i3_rest(&names, i);
            if r0 > 0 { emit_spring(s, &comp, i, i + 3, r0 * r0, I3_DEN); }
        }
        for i in 0..n.saturating_sub(4) {
            let r0 = i4_rest(&names, i);
            if r0 > 0 { emit_spring(s, &comp, i, i + 4, r0 * r0, I4_DEN); }
        }
        // nonbonded pairs: excluded-volume core (all pairs) plus a
        // knowledge-based flat-bottom contact reward (favourable pairs).
        // Favourable pairs are drawn together only while farther than the
        // contact radius (10 A); inside it the potential is flat, so the
        // model rewards native-like packing without forcing one distance.
        for i in 0..n {
            for j in i + 4..n {
                let w = if j - i >= 5 {
                    contact_weight(&res[i].name, &res[j].name)
                } else {
                    0
                };
                writeln!(s, "    wr2 += (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
                writeln!(s, "    if wr2 < {} {{", NL_CORE2).unwrap();
                for c in 0..3 {
                    let cn = comp[c];
                    let vi = format!("v{}{}", cn, i);
                    let vj = format!("v{}{}", cn, j);
                    let dd = format!("{} - {}", format!("{}{}", cn, j), format!("{}{}", cn, i));
                    writeln!(s, "        wimp += ((wr2 - {}) * ({})) / {};", NL_CORE2, dd, NL_CORE_DEN).unwrap();
                    writeln!(s, "        if wimp > 4000 {{ {} += 4000; }} else {{ if wimp < 0 - 4000 {{ {} -= 4000; }} else {{ {} += wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vi, vi, vi).unwrap();
                    writeln!(s, "        if wimp > 4000 {{ {} -= 4000; }} else {{ if wimp < 0 - 4000 {{ {} += 4000; }} else {{ {} -= wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vj, vj, vj).unwrap();
                    writeln!(s, "        wimp -= ((wr2 - {}) * ({})) / {};", NL_CORE2, dd, NL_CORE_DEN).unwrap();
                }
                writeln!(s, "    }} else {{ wr2 += 0; }} fi (wr2 < {});", NL_CORE2).unwrap();
                if w > 0 {
                    writeln!(s, "    if wr2 > {} {{", RC2).unwrap();
                    writeln!(s, "    if wr2 < {} {{", RC_MAX2).unwrap();
                    for c in 0..3 {
                        let cn = comp[c];
                        let vi = format!("v{}{}", cn, i);
                        let vj = format!("v{}{}", cn, j);
                        let dd = format!("{} - {}", format!("{}{}", cn, j), format!("{}{}", cn, i));
                        writeln!(s, "        wimp += ((wr2 - {}) * ({})) / {};", RC2, dd, ATT_DEN / w).unwrap();
                        writeln!(s, "        if wimp > 4000 {{ {} += 4000; }} else {{ if wimp < 0 - 4000 {{ {} -= 4000; }} else {{ {} += wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vi, vi, vi).unwrap();
                        writeln!(s, "        if wimp > 4000 {{ {} -= 4000; }} else {{ if wimp < 0 - 4000 {{ {} += 4000; }} else {{ {} -= wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vj, vj, vj).unwrap();
                        writeln!(s, "        wimp -= ((wr2 - {}) * ({})) / {};", RC2, dd, ATT_DEN / w).unwrap();
                    }
                    writeln!(s, "    }} else {{ wr2 += 0; }} fi (wr2 < {});", RC_MAX2).unwrap();
                    writeln!(s, "    }} else {{ wr2 += 0; }} fi (wr2 > {});", RC2).unwrap();
                }
                if j - i >= 5 {
                    // Soft inner wall.  Without it non-local pairs collapse
                    // far below the contact shell and the chain interpenetrates.
                    writeln!(s, "    if wr2 < {} {{", RIN2).unwrap();
                    for c in 0..3 {
                        let cn = comp[c];
                        let vi = format!("v{}{}", cn, i);
                        let vj = format!("v{}{}", cn, j);
                        let dd = format!("{} - {}", format!("{}{}", cn, j), format!("{}{}", cn, i));
                        writeln!(s, "        wimp += ((wr2 - {}) * ({})) / {};", RIN2, dd, RIN_DEN).unwrap();
                        writeln!(s, "        if wimp > 4000 {{ {} += 4000; }} else {{ if wimp < 0 - 4000 {{ {} -= 4000; }} else {{ {} += wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vi, vi, vi).unwrap();
                        writeln!(s, "        if wimp > 4000 {{ {} -= 4000; }} else {{ if wimp < 0 - 4000 {{ {} += 4000; }} else {{ {} -= wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vj, vj, vj).unwrap();
                        writeln!(s, "        wimp -= ((wr2 - {}) * ({})) / {};", RIN2, dd, RIN_DEN).unwrap();
                    }
                    writeln!(s, "    }} else {{ wr2 += 0; }} fi (wr2 < {});", RIN2).unwrap();
                }
                writeln!(s, "    wr2 -= (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
            }
        }
    };

    emit_kick(&mut s);
    // drift
    for c in 0..3 {
        for i in 0..n {
            writeln!(s, "    {} += shr({}, 5) - shl(shr({}, 63), 59);", format!("{}{}", comp[c], i), format!("v{}{}", comp[c], i), format!("v{}{}", comp[c], i)).unwrap();
        }
    }
    emit_kick(&mut s);
    writeln!(s, "    return MD {{ {} }};", all_fields.iter().map(|f| format!("{0}: {0}", f)).collect::<Vec<_>>().join(", ")).unwrap();
    writeln!(s, "}}").unwrap();
    writeln!(s, "").unwrap();
    writeln!(s, "host fn ash(v: i64) -> i64 {{ return shr(v, 5) - shl(shr(v, 63), 59); }}").unwrap();
    writeln!(s, "host fn iabs(a: i64) -> i64 {{").unwrap();
    writeln!(s, "    if a < 0 {{ return 0 - a; }}").unwrap();
    writeln!(s, "    return a;").unwrap();
    writeln!(s, "}}").unwrap();
    writeln!(s, "host fn isqrt(n: i64) -> i64 {{").unwrap();
    writeln!(s, "    if n <= 0 {{ return 0; }}").unwrap();
    writeln!(s, "    var r = n;").unwrap();
    writeln!(s, "    var y = (r + 1) / 2;").unwrap();
    writeln!(s, "    while y < r {{ r = y; y = (r + n / r) / 2; }}").unwrap();
    writeln!(s, "    return r;").unwrap();
    writeln!(s, "}}").unwrap();
    writeln!(s, "").unwrap();

    // ---------- main ----------
    emit_energy(&mut s, &res);
    writeln!(s, "host fn main() -> i64 {{").unwrap();
    // nat + bfac arrays
    writeln!(s, "    var nat: [i64] = [];").unwrap();
    for r in &res {
        writeln!(s, "    push(nat, {}); push(nat, {}); push(nat, {});", r.x, r.y, r.z).unwrap();
    }
    writeln!(s, "    var bfac: [i64] = [];").unwrap();
    for r in &res {
        writeln!(s, "    push(bfac, {});", (r.b * 10.0).round() as i64).unwrap();
    }
    // extended init + perturbed native init (deterministic LCG in generator)
    let mut seed: u64 = 88172645463325252;
    let mut rnd = move || { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; seed };
    let pert: Vec<(i64, i64, i64)> = res.iter().map(|r| {
        let mut j = |_r: &Residue, v: i64| v + ((rnd() % 2401) as i64 - 1200);
        (j(r, r.x), j(r, r.y), j(r, r.z))
    }).collect();
    let md_lit = |coords: &[(i64, i64, i64)], vels: &[(i64, i64, i64)]| -> String {
        let mut parts: Vec<String> = Vec::new();
        for c in 0..3 { for i in 0..n { parts.push(format!("{}{}: {}", comp[c], i, coords[i].0.max(0) * 0 + [coords[i].0, coords[i].1, coords[i].2][c])); } }
        for c in 0..3 { for i in 0..n { parts.push(format!("v{}{}: {}", comp[c], i, vels[i].0.max(0) * 0 + [vels[i].0, vels[i].1, vels[i].2][c])); } }
        parts.push("wr2: 0".into()); parts.push("wden: 0".into()); parts.push("ws2: 0".into());
        parts.push("ws4: 0".into()); parts.push("ws6: 0".into()); parts.push("ws12: 0".into()); parts.push("wfs: 0".into()); parts.push("wimp: 0".into());
        format!("MD {{ {} }}", parts.join(", "))
    };
    let ext: Vec<(i64, i64, i64)> = (0..n).map(|i| (i as i64 * 3800, 0, 0)).collect();
    let zero3: Vec<(i64, i64, i64)> = vec![(0, 0, 0); n];
    let nat3: Vec<(i64, i64, i64)> = res.iter().map(|r| (r.x, r.y, r.z)).collect();

    writeln!(s, "    var rng = {};", rng_seed).unwrap();
    writeln!(s, "    var st = {}; ", md_lit(&ext, &zero3)).unwrap();

    // tape arrays (old velocities per step)
    for p in ["1", "2", "3"] {
        writeln!(s, "    var t{}x: [i64] = [];", p).unwrap();
        writeln!(s, "    var t{}y: [i64] = [];", p).unwrap();
        writeln!(s, "    var t{}z: [i64] = [];", p).unwrap();
    }
    writeln!(s, "").unwrap();

    // Rewind emitter: undo Andersen tape restore, then uncall md_step.
    // Invoked per phase immediately after that phase's forward run,
    // before the state is reset for the next phase.
    let emit_rewind = |s: &mut String, phase: &str, steps: i64| {
        writeln!(s, "    // rewind phase {}", phase).unwrap();
        writeln!(s, "    step = {}; ", steps).unwrap();
        writeln!(s, "    while step > 0 {{").unwrap();
        writeln!(s, "        step -= 1;").unwrap();
        writeln!(s, "        let bead = step % {}; ", nn).unwrap();
        for i in 0..n {
            writeln!(s, "        if bead == {} {{ st.vx{} = t{}x[step]; st.vy{} = t{}y[step]; st.vz{} = t{}z[step]; }}", i, i, phase, i, phase, i, phase).unwrap();
        }
        writeln!(s, "        st = uncall md_step(st);").unwrap();
        writeln!(s, "    }}").unwrap();
    };

    // PHASE A: blind fold with annealing
    writeln!(s, "    // ---- blind fold (extended chain, annealed) ----").unwrap();
    writeln!(s, "    var step = 0;").unwrap();
    writeln!(s, "    while step < {} {{", STEPS_FOLD).unwrap();
    writeln!(s, "        st = md_step(st);").unwrap();
    // Andersen kick for bead step%n, sigma interpolated HOT->300
    writeln!(s, "        let sig = {} + (({} - {}) * step) / {}; ", SIG_HOT, SIG_300, SIG_HOT, STEPS_FOLD).unwrap();
    // record old velocity + assign sample, via generated if-chain on bead id
    writeln!(s, "        let bead = step % {}; ", nn).unwrap();
    for i in 0..n {
        writeln!(s, "        if bead == {} {{", i).unwrap();
        writeln!(s, "            push(t1x, st.vx{}); push(t1y, st.vy{}); push(t1z, st.vz{});", i, i, i).unwrap();
        writeln!(s, "            rng = bitand(rng * 1103515245 + 12345, 2147483647); st.vx{} = (((rng % 2001) - 1000) * sig) / 1000;", i).unwrap();
        writeln!(s, "            rng = bitand(rng * 1103515245 + 12345, 2147483647); st.vy{} = (((rng % 2001) - 1000) * sig) / 1000;", i).unwrap();
        writeln!(s, "            rng = bitand(rng * 1103515245 + 12345, 2147483647); st.vz{} = (((rng % 2001) - 1000) * sig) / 1000;", i).unwrap();
        writeln!(s, "        }}").unwrap();
    }
    // progress print every 2500 steps: translation-free RMSD + max bond dev
    writeln!(s, "        if step % 2500 == 2499 {{").unwrap();
    writeln!(s, "            var bmx = ({}) / {};", sum_st(n, &comp, 0), nn).unwrap();
    writeln!(s, "            var bmy = ({}) / {};", sum_st(n, &comp, 1), nn).unwrap();
    writeln!(s, "            var bmz = ({}) / {};", sum_st(n, &comp, 2), nn).unwrap();
    writeln!(s, "            var bnx = ({}) / {};", sum_nat(n, 0), nn).unwrap();
    writeln!(s, "            var bny = ({}) / {};", sum_nat(n, 1), nn).unwrap();
    writeln!(s, "            var bnz = ({}) / {};", sum_nat(n, 2), nn).unwrap();
    writeln!(s, "            var rsum = {};", centered_sum(n, &comp, &["bmx", "bmy", "bmz"], &["bnx", "bny", "bnz"])).unwrap();
    writeln!(s, "            var rmsd = isqrt(rsum / {});", nn).unwrap();
    // max bond deviation
    writeln!(s, "            var maxdev = 0;").unwrap();
    for i in 0..n-1 {
        let j = i + 1;
        writeln!(s, "            let e0s{} = st.x{} - st.x{};", i, j, i).unwrap();
        writeln!(s, "            let e1s{} = st.y{} - st.y{};", i, j, i).unwrap();
        writeln!(s, "            let e2s{} = st.z{} - st.z{};", i, j, i).unwrap();
        writeln!(s, "            let bds{} = iabs(isqrt(e0s{} * e0s{} + e1s{} * e1s{} + e2s{} * e2s{}) - 3800);", i, i, i, i, i, i, i).unwrap();
        writeln!(s, "            if bds{} > maxdev {{ maxdev = bds{}; }}", i, i).unwrap();
    }
    {
        let mut rg_terms: Vec<String> = Vec::new();
        for i in 0..n {
            rg_terms.push(format!("(st.x{} - bmx) * (st.x{} - bmx)", i, i));
            rg_terms.push(format!("(st.y{} - bmy) * (st.y{} - bmy)", i, i));
            rg_terms.push(format!("(st.z{} - bmz) * (st.z{} - bmz)", i, i));
        }
        writeln!(s, "            var rg = isqrt(({}) / {});", rg_terms.join(" + "), nn).unwrap();
    }
    writeln!(s, "            print(\"FOLDPROG\", step + 1, rmsd, maxdev, rg, e_total(st));").unwrap();
    writeln!(s, "        }}").unwrap();
    writeln!(s, "        step += 1;").unwrap();
    writeln!(s, "    }}").unwrap();
    // final blind RMSD: centroid-centered (translation removed)
    writeln!(s, "    var fmx = ({}) / {};", sum_st(n, &comp, 0), nn).unwrap();
    writeln!(s, "    var fmy = ({}) / {};", sum_st(n, &comp, 1), nn).unwrap();
    writeln!(s, "    var fmz = ({}) / {};", sum_st(n, &comp, 2), nn).unwrap();
    writeln!(s, "    var fnx = ({}) / {};", sum_nat(n, 0), nn).unwrap();
    writeln!(s, "    var fny = ({}) / {};", sum_nat(n, 1), nn).unwrap();
    writeln!(s, "    var fnz = ({}) / {};", sum_nat(n, 2), nn).unwrap();
    writeln!(s, "    var frsum = {};", centered_sum(n, &comp, &["fmx", "fmy", "fmz"], &["fnx", "fny", "fnz"])).unwrap();
    writeln!(s, "    print(\"rmsd_blind_cen\", isqrt(frsum / {}));", nn).unwrap();
    writeln!(s, "    print(\"fold_energy\", e_total(st));").unwrap();
    for i in 0..n {
        writeln!(s, "    print(\"FOLD\", {}, st.x{}, st.y{}, st.z{});", i, i, i, i).unwrap();
    }
    // max bond deviation at the end of the blind fold (guards chain breakage)
    writeln!(s, "    var fmaxdev = 0;").unwrap();
    for i in 0..n-1 {
        let j = i + 1;
        writeln!(s, "    let fe0{} = st.x{} - st.x{}; let fe1{} = st.y{} - st.y{}; let fe2{} = st.z{} - st.z{};", i, j, i, i, j, i, i, j, i).unwrap();
        writeln!(s, "    let fbd{} = iabs(isqrt(fe0{} * fe0{} + fe1{} * fe1{} + fe2{} * fe2{}) - 3800); if fbd{} > fmaxdev {{ fmaxdev = fbd{}; }}", i, i, i, i, i, i, i, i, i).unwrap();
    }
    writeln!(s, "    print(\"fold_max_bond_dev\", fmaxdev);").unwrap();
    emit_rewind(&mut s, "1", STEPS_FOLD);
    writeln!(s, "    var ok_fold = 1;").unwrap();
    for i in 0..n {
        writeln!(s, "    if st.x{} != {} {{ ok_fold = 0; }}", i, i as i64 * 3800).unwrap();
        writeln!(s, "    if st.y{} != 0 {{ ok_fold = 0; }}", i).unwrap();
        writeln!(s, "    if st.z{} != 0 {{ ok_fold = 0; }}", i).unwrap();
        writeln!(s, "    if st.vx{} != 0 {{ ok_fold = 0; }}", i).unwrap();
        writeln!(s, "    if st.vy{} != 0 {{ ok_fold = 0; }}", i).unwrap();
        writeln!(s, "    if st.vz{} != 0 {{ ok_fold = 0; }}", i).unwrap();
    }
    writeln!(s, "    print(\"fold_rewound =\", ok_fold);").unwrap();
    writeln!(s, "").unwrap();

    // PHASE B: refinement from perturbed native
    writeln!(s, "    // ---- refinement (perturbed native decoy) ----").unwrap();
    writeln!(s, "    st = {}; ", md_lit(&pert, &zero3)).unwrap();
    writeln!(s, "    var p0x = ({}) / {};", sum_st(n, &comp, 0), nn).unwrap();
    writeln!(s, "    var p0y = ({}) / {};", sum_st(n, &comp, 1), nn).unwrap();
    writeln!(s, "    var p0z = ({}) / {};", sum_st(n, &comp, 2), nn).unwrap();
    writeln!(s, "    var pnx = ({}) / {};", sum_nat(n, 0), nn).unwrap();
    writeln!(s, "    var pny = ({}) / {};", sum_nat(n, 1), nn).unwrap();
    writeln!(s, "    var pnz = ({}) / {};", sum_nat(n, 2), nn).unwrap();
    writeln!(s, "    var prsum = {};", centered_sum(n, &comp, &["p0x", "p0y", "p0z"], &["pnx", "pny", "pnz"])).unwrap();
    writeln!(s, "    print(\"rmsd_refine_start_cen\", isqrt(prsum / {}));", nn).unwrap();
    writeln!(s, "    step = 0;").unwrap();
    writeln!(s, "    while step < {} {{", STEPS_REFINE).unwrap();
    writeln!(s, "        st = md_step(st);").unwrap();
    writeln!(s, "        let bead = step % {}; ", nn).unwrap();
    for i in 0..n {
        writeln!(s, "        if bead == {} {{", i).unwrap();
        writeln!(s, "            push(t2x, st.vx{}); push(t2y, st.vy{}); push(t2z, st.vz{});", i, i, i).unwrap();
        writeln!(s, "            rng = bitand(rng * 1103515245 + 12345, 2147483647); st.vx{} = (((rng % 2001) - 1000) * {}) / 1000;", i, SIG_REFINE).unwrap();
        writeln!(s, "            rng = bitand(rng * 1103515245 + 12345, 2147483647); st.vy{} = (((rng % 2001) - 1000) * {}) / 1000;", i, SIG_REFINE).unwrap();
        writeln!(s, "            rng = bitand(rng * 1103515245 + 12345, 2147483647); st.vz{} = (((rng % 2001) - 1000) * {}) / 1000;", i, SIG_REFINE).unwrap();
        writeln!(s, "        }}").unwrap();
    }
    writeln!(s, "        step += 1;").unwrap();
    writeln!(s, "    }}").unwrap();
    writeln!(s, "    var q0x = ({}) / {};", sum_st(n, &comp, 0), nn).unwrap();
    writeln!(s, "    var q0y = ({}) / {};", sum_st(n, &comp, 1), nn).unwrap();
    writeln!(s, "    var q0z = ({}) / {};", sum_st(n, &comp, 2), nn).unwrap();
    writeln!(s, "    var qnx = ({}) / {};", sum_nat(n, 0), nn).unwrap();
    writeln!(s, "    var qny = ({}) / {};", sum_nat(n, 1), nn).unwrap();
    writeln!(s, "    var qnz = ({}) / {};", sum_nat(n, 2), nn).unwrap();
    writeln!(s, "    var rrsum = {};", centered_sum(n, &comp, &["q0x", "q0y", "q0z"], &["qnx", "qny", "qnz"])).unwrap();
    writeln!(s, "    print(\"rmsd_refined_cen\", isqrt(rrsum / {}));", nn).unwrap();
    for i in 0..n {
        writeln!(s, "    print(\"REFINE\", {}, st.x{}, st.y{}, st.z{});", i, i, i, i).unwrap();
    }
    emit_rewind(&mut s, "2", STEPS_REFINE);
    writeln!(s, "    var ok_refine = 1;").unwrap();
    for i in 0..n {
        for c in 0..3 {
            writeln!(s, "    if st.{}{} != {} {{ ok_refine = 0; }}", comp[c], i, pert[i].0.max(0)*0 + [pert[i].0, pert[i].1, pert[i].2][c]).unwrap();
        }
    }
    writeln!(s, "    print(\"refine_rewound =\", ok_refine);").unwrap();
    writeln!(s, "").unwrap();

    // PHASE C: ensemble at 300K from native, RMSF vs B-factors
    writeln!(s, "    // ---- ensemble at 300K (RMSF vs B-factors) ----").unwrap();
    writeln!(s, "    st = {}; ", md_lit(&nat3, &zero3)).unwrap();
    writeln!(s, "    var msf: [i64] = [];").unwrap();
    writeln!(s, "    var ii = 0;").unwrap();
    writeln!(s, "    while ii < {} {{ push(msf, 0); ii += 1; }}", nn).unwrap();
    writeln!(s, "    var enx = ({}) / {};", sum_nat(n, 0), nn).unwrap();
    writeln!(s, "    var eny = ({}) / {};", sum_nat(n, 1), nn).unwrap();
    writeln!(s, "    var enz = ({}) / {};", sum_nat(n, 2), nn).unwrap();
    writeln!(s, "    step = 0;").unwrap();
    writeln!(s, "    while step < {} {{", STEPS_ENS).unwrap();
    writeln!(s, "        st = md_step(st);").unwrap();
    writeln!(s, "        if step >= {} {{", BURN).unwrap();
    writeln!(s, "            var emx = ({}) / {};", sum_st(n, &comp, 0), nn).unwrap();
    writeln!(s, "            var emy = ({}) / {};", sum_st(n, &comp, 1), nn).unwrap();
    writeln!(s, "            var emz = ({}) / {};", sum_st(n, &comp, 2), nn).unwrap();
    for i in 0..n {
        // translation-invariant per-bead fluctuation about the native frame
        writeln!(s, "            let edx{} = (st.x{} - emx) - (nat[{}] - enx);", i, i, i*3).unwrap();
        writeln!(s, "            let edy{} = (st.y{} - emy) - (nat[{}] - eny);", i, i, i*3+1).unwrap();
        writeln!(s, "            let edz{} = (st.z{} - emz) - (nat[{}] - enz);", i, i, i*3+2).unwrap();
        writeln!(s, "            msf[{}] = msf[{}] + edx{} * edx{} + edy{} * edy{} + edz{} * edz{};", i, i, i, i, i, i, i, i).unwrap();
    }
    writeln!(s, "        }}").unwrap();
    writeln!(s, "        let bead = step % {}; ", nn).unwrap();
    for i in 0..n {
        writeln!(s, "        if bead == {} {{", i).unwrap();
        writeln!(s, "            push(t3x, st.vx{}); push(t3y, st.vy{}); push(t3z, st.vz{});", i, i, i).unwrap();
        writeln!(s, "            rng = bitand(rng * 1103515245 + 12345, 2147483647); st.vx{} = (((rng % 2001) - 1000) * {}) / 1000;", i, SIG_ENS).unwrap();
        writeln!(s, "            rng = bitand(rng * 1103515245 + 12345, 2147483647); st.vy{} = (((rng % 2001) - 1000) * {}) / 1000;", i, SIG_ENS).unwrap();
        writeln!(s, "            rng = bitand(rng * 1103515245 + 12345, 2147483647); st.vz{} = (((rng % 2001) - 1000) * {}) / 1000;", i, SIG_ENS).unwrap();
        writeln!(s, "        }}").unwrap();
    }
    writeln!(s, "        step += 1;").unwrap();
    writeln!(s, "    }}").unwrap();
    // RMSF + Pearson vs B-factors (integer, milliunits)
    writeln!(s, "    var tm = {} - {}; ", STEPS_ENS, BURN).unwrap();
    writeln!(s, "    var mean_r = 0;").unwrap();
    writeln!(s, "    var mean_b = 0;").unwrap();
    writeln!(s, "    ii = 0;").unwrap();
    writeln!(s, "    while ii < {} {{ msf[ii] = isqrt(msf[ii] / tm); mean_r += msf[ii]; mean_b += bfac[ii]; ii += 1; }}", nn).unwrap();
    writeln!(s, "    mean_r = mean_r / {}; mean_b = mean_b / {}; ", nn, nn).unwrap();
    writeln!(s, "    var cov = 0;").unwrap();
    writeln!(s, "    var varr = 0;").unwrap();
    writeln!(s, "    var varb = 0;").unwrap();
    writeln!(s, "    ii = 0;").unwrap();
    writeln!(s, "    while ii < {} {{ let dr = msf[ii] - mean_r; let db = bfac[ii] - mean_b; cov += dr * db; varr += dr * dr; varb += db * db; ii += 1; }}", nn).unwrap();
    writeln!(s, "    var ssr = isqrt(varr);").unwrap();
    writeln!(s, "    var ssb = isqrt(varb);").unwrap();
    writeln!(s, "    var corr_milli = 0;").unwrap();
    writeln!(s, "    if varr > 0 {{ if varb > 0 {{ if iabs(cov) < 9000000000000000 {{ if varb <= 9223372036854775807 / varr {{ corr_milli = (cov * 1000) / isqrt(varr * varb); }} else {{ corr_milli = (cov * 1000) / (ssr * ssb); }} }} }} }}").unwrap();
    writeln!(s, "    print(\"rmsf_corr_milli\", corr_milli);").unwrap();
    // kinetic temperature estimate from current velocities (sigma_300 = 3000 milli-units rms per comp)
    let vsum_terms: Vec<String> = (0..3).flat_map(|c| (0..n).map(move |i| format!("st.v{}{} * st.v{}{}", comp[c], i, comp[c], i))).collect();
    writeln!(s, "    var vsum = {};", vsum_terms.join(" + ")).unwrap();
    writeln!(s, "    var ke_temp_milli = (vsum * 300000) / ({} * 3000000); ", nn*3).unwrap();
    writeln!(s, "    print(\"ke_temp_milli\", ke_temp_milli);").unwrap();
    emit_rewind(&mut s, "3", STEPS_ENS);
    writeln!(s, "    var ok_ens = 1;").unwrap();
    for i in 0..n {
        for c in 0..3 {
            writeln!(s, "    if st.{}{} != {} {{ ok_ens = 0; }}", comp[c], i, nat3[i].0.max(0)*0 + [nat3[i].0, nat3[i].1, nat3[i].2][c]).unwrap();
        }
    }
    writeln!(s, "    print(\"ens_rewound =\", ok_ens);").unwrap();
    writeln!(s, "    var ok = ok_fold * ok_refine * ok_ens;").unwrap();
    writeln!(s, "    print(\"recovered\", ok);").unwrap();
    writeln!(s, "    if ok == 1 {{ return 1; }}").unwrap();
    writeln!(s, "    return 0;").unwrap();
    writeln!(s, "").unwrap();

    writeln!(s, "}}").unwrap();
    print!("{}", s);
    let _ = std::io::stdout().flush();
}
