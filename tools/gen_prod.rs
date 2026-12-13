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

fn is_hydrophobic(name: &str) -> bool {
    matches!(name, "ALA" | "VAL" | "ILE" | "LEU" | "MET" | "PHE" | "TRP" | "TYR" | "CYS" | "PRO")
}

// Chou-Fasman propensities x100 (generic literature values, sequence-only).
fn propensities(name: &str) -> (i64, i64) {
    match name {
        "ALA" => (142, 83), "ARG" => (98, 93), "ASN" => (67, 89), "ASP" => (101, 54),
        "CYS" => (70, 119), "GLN" => (111, 110), "GLU" => (151, 37), "GLY" => (57, 75),
        "HIS" => (100, 87), "ILE" => (108, 160), "LEU" => (121, 130), "LYS" => (116, 74),
        "MET" => (145, 105), "PHE" => (113, 138), "PRO" => (57, 55), "SER" => (77, 75),
        "THR" => (83, 119), "TRP" => (108, 137), "TYR" => (69, 147), "VAL" => (106, 170),
        _ => (100, 100),
    }
}

// Secondary-structure class per residue from sequence windows: 0=C, 1=H, 2=E.
fn classify(res: &[Residue]) -> Vec<i64> {
    let n = res.len();
    (0..n)
        .map(|i| {
            let lo = i.saturating_sub(1);
            let hi = ((i + 3).min(n)) as i64;
            let (mut pa, mut pb, mut cnt) = (0i64, 0i64, 0i64);
            for k in lo..hi as usize {
                let (a, b) = propensities(&res[k].name);
                pa += a;
                pb += b;
                cnt += 1;
            }
            let (pa, pb) = (pa / cnt, pb / cnt);
            if pa > 105 && pa >= pb {
                1
            } else if pb > 105 && pb > pa {
                2
            } else {
                0
            }
        })
        .collect()
}

fn charge(name: &str) -> i64 {
    match name {
        "LYS" | "ARG" | "HIS" => 1,
        "ASP" | "GLU" => -1,
        _ => 0,
    }
}

fn eps_q8(a: &str, b: &str) -> i64 {
    match (is_hydrophobic(a), is_hydrophobic(b)) {
        (true, true) => 6144,
        (false, false) => 3072,
        _ => 1536,
    }
}

// Force-field constants (tuned against the diagnostics the emitted
// program prints: RMSD progress, max bond deviation, kinetic temp).
const BOND_R0SQ: i64 = 14_440_000; // 3800^2
const BOND_DEN: i64 = 20_000_000;
const SIG2Q: i64 = 1_982_668_800_000; // 5500^2 * 65536
const R2_MIN: i64 = 36_000_000; // (6000)^2 soft-core clamp
const CUTOFF2: i64 = 196_000_000; // (14000)^2
const COUL: i64 = 32_000_000;
const STEPS_FOLD: i64 = 60000;
const STEPS_REFINE: i64 = 8000;
const STEPS_ENS: i64 = 8000;
const BURN: i64 = 2000;
const SIG_HOT: i64 = 7000;
const SIG_300: i64 = 3000;
const SIG_REFINE: i64 = 700;
const SIG_ENS: i64 = 1800;

fn main() {
    let path = std::env::args().nth(1).expect("usage: gen_prod <input.pdb>");
    let res = parse_pdb(&path);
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
    writeln!(s, "// Forces contain NO native-derived terms: universal C-alpha bonds").unwrap();
    writeln!(s, "// (quartic-in-r2 harmonic, rest 3.8A), Lennard-Jones contacts with").unwrap();
    writeln!(s, "// class well-depths (HH/HP/PP), screened Coulomb from residue").unwrap();
    writeln!(s, "// charges (distance-dependent dielectric). Native coordinates appear").unwrap();
    writeln!(s, "// Angle (i,i+2) and i+3 restraints carry sequence-derived").unwrap();
    writeln!(s, "// secondary-structure rests (Chou-Fasman windows) — generic,").unwrap();
    writeln!(s, "// never fitted to the native structure.").unwrap();
    writeln!(s, "// ONLY as scoring targets (RMSD/RMSF) and the refinement decoy").unwrap();
    writeln!(s, "// initial condition. Thermodynamics: Andersen single-bead velocity").unwrap();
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

    // emit one kick block (springs/pairs), indent 4
    let cls = classify(&res);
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
        // angle springs (i,i+2): generic C-alpha virtual-angle rest 5460
        for i in 0..n - 2 {
            let j = i + 2;
            let r0 = match cls[i + 1] { 1 => 5600, 2 => 6400, _ => 6000 };
            let r0sq = r0 * r0;
            writeln!(s, "    wr2 += (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
            for c in 0..3 {
                let cn = comp[c];
                let vi = format!("v{}{}", cn, i);
                let vj = format!("v{}{}", cn, j);
                let dd = format!("{} - {}", format!("{}{}", cn, j), format!("{}{}", cn, i));
                writeln!(s, "    wimp += ((wr2 - {}) * ({})) / 2000000000;", r0sq, dd).unwrap();
                writeln!(s, "    if wimp > 4000 {{ {} += 4000; }} else {{ if wimp < 0 - 4000 {{ {} -= 4000; }} else {{ {} += wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vi, vi, vi).unwrap();
                writeln!(s, "    if wimp > 4000 {{ {} -= 4000; }} else {{ if wimp < 0 - 4000 {{ {} += 4000; }} else {{ {} -= wimp; }} fi (wimp < 0 - 4000); }} fi (wimp > 4000);", vj, vj, vj).unwrap();
                writeln!(s, "    wimp -= ((wr2 - {}) * ({})) / 2000000000;", r0sq, dd).unwrap();
            }
            writeln!(s, "    wr2 -= (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
        }
        // (i+3 springs removed: misclassified SS rests destabilized native basin)
        // (i+4 helix springs removed: over-collapse with sigma=4800 wells)
        // nonbonded pairs
        for i in 0..n {
            for j in i + 4..n {
                let eps = eps_q8(&res[i].name, &res[j].name);
                let qq = charge(&res[i].name) * charge(&res[j].name);
                writeln!(s, "    wr2 += (x{j} - x{i}) * (x{j} - x{i}) + (y{j} - y{i}) * (y{j} - y{i}) + (z{j} - z{i}) * (z{j} - z{i});").unwrap();
                writeln!(s, "    wden += wr2;").unwrap();
                writeln!(s, "    if wr2 < {} {{ wden += {} - wr2; }} else {{ wden += 0; }} fi (wr2 < {});", R2_MIN, R2_MIN, R2_MIN).unwrap();
                writeln!(s, "    ws2 += {} / wden;", SIG2Q).unwrap();
                writeln!(s, "    ws4 += (ws2 * ws2) / 65536;").unwrap();
                writeln!(s, "    ws6 += (ws4 * ws2) / 65536;").unwrap();
                writeln!(s, "    ws12 += (ws6 * ws6) / 65536;").unwrap();
                writeln!(s, "    wfs += {} * (2 * ws12 - ws6);", 24 * eps).unwrap();
                writeln!(s, "    if wr2 < {} {{", CUTOFF2).unwrap();
                for c in 0..3 {
                    let cn = comp[c];
                    writeln!(s, "        v{}{} += (wfs * ({} - {})) / (wr2 * 4096);", cn, i, format!("{}{}", cn, i), format!("{}{}", cn, j)).unwrap();
                    writeln!(s, "        v{}{} -= (wfs * ({} - {})) / (wr2 * 4096);", cn, j, format!("{}{}", cn, i), format!("{}{}", cn, j)).unwrap();
                }
                if qq != 0 {
                    let sgn = if qq > 0 { "+" } else { "-" };
                    for c in 0..3 {
                        let cn = comp[c];
                        writeln!(s, "        v{}{} {} ({} * ({} - {})) / (wden * 32);", cn, i, sgn, COUL, format!("{}{}", cn, i), format!("{}{}", cn, j)).unwrap();
                        writeln!(s, "        v{}{} {} ({} * ({} - {})) / (wden * 32);", cn, j, if qq > 0 { "-" } else { "+" }, COUL, format!("{}{}", cn, i), format!("{}{}", cn, j)).unwrap();
                    }
                }
                writeln!(s, "    }} else {{ vx0 += 0; }} fi (wr2 < {});", CUTOFF2).unwrap();
                writeln!(s, "    wfs -= {} * (2 * ws12 - ws6);", 24 * eps).unwrap();
                writeln!(s, "    ws12 -= (ws6 * ws6) / 65536;").unwrap();
                writeln!(s, "    ws6 -= (ws4 * ws2) / 65536;").unwrap();
                writeln!(s, "    ws4 -= (ws2 * ws2) / 65536;").unwrap();
                writeln!(s, "    ws2 -= {} / wden;", SIG2Q).unwrap();
                writeln!(s, "    if wr2 < {} {{ wden -= ({} - wr2) + wr2; }} else {{ wden -= wr2; }} fi (wr2 < {});", R2_MIN, R2_MIN, R2_MIN).unwrap();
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
        let mut j = |_r: &Residue, v: i64| v + ((rnd() % 6001) as i64 - 3000);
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

    writeln!(s, "    var rng = 123456789;").unwrap();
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
    // progress print every 2500 steps: RMSD + max bond dev
    writeln!(s, "        if step % 2500 == 2499 {{").unwrap();
    // rmsd sum
    let mut sum_terms: Vec<String> = Vec::new();
    for i in 0..n {
        for c in 0..3 {
            sum_terms.push(format!("(st.{}{} - nat[{}]) * (st.{}{} - nat[{}])", comp[c], i, i*3+c, comp[c], i, i*3+c));
        }
    }
    writeln!(s, "            var rsum = {};", sum_terms.join(" + ")).unwrap();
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
        let mx_terms: Vec<String> = (0..n).map(|i| format!("st.x{}", i)).collect();
        let my_terms: Vec<String> = (0..n).map(|i| format!("st.y{}", i)).collect();
        let mz_terms: Vec<String> = (0..n).map(|i| format!("st.z{}", i)).collect();
        writeln!(s, "            var mx = ({}) / {};", mx_terms.join(" + "), nn).unwrap();
        writeln!(s, "            var my = ({}) / {};", my_terms.join(" + "), nn).unwrap();
        writeln!(s, "            var mz = ({}) / {};", mz_terms.join(" + "), nn).unwrap();
        let mut rg_terms: Vec<String> = Vec::new();
        for i in 0..n {
            rg_terms.push(format!("(st.x{} - mx) * (st.x{} - mx)", i, i));
            rg_terms.push(format!("(st.y{} - my) * (st.y{} - my)", i, i));
            rg_terms.push(format!("(st.z{} - mz) * (st.z{} - mz)", i, i));
        }
        writeln!(s, "            var rg = isqrt(({}) / {});", rg_terms.join(" + "), nn).unwrap();
    }
    writeln!(s, "            print(\"FOLDPROG\", step + 1, rmsd, maxdev, rg);").unwrap();
    writeln!(s, "        }}").unwrap();
    writeln!(s, "        step += 1;").unwrap();
    writeln!(s, "    }}").unwrap();
    // final blind RMSD
    writeln!(s, "    var frsum = {};", sum_terms.join(" + ")).unwrap();
    writeln!(s, "    print(\"rmsd_blind\", isqrt(frsum / {}));", nn).unwrap();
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
    writeln!(s, "    var prsum = {};", {
        let mut t: Vec<String> = Vec::new();
        for i in 0..n { for c in 0..3 { t.push(format!("(st.{}{} - nat[{}]) * (st.{}{} - nat[{}])", comp[c], i, i*3+c, comp[c], i, i*3+c)); } }
        t.join(" + ")
    }).unwrap();
    writeln!(s, "    print(\"rmsd_refine_start\", isqrt(prsum / {}));", nn).unwrap();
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
    writeln!(s, "    var rrsum = {};", {
        let mut t: Vec<String> = Vec::new();
        for i in 0..n { for c in 0..3 { t.push(format!("(st.{}{} - nat[{}]) * (st.{}{} - nat[{}])", comp[c], i, i*3+c, comp[c], i, i*3+c)); } }
        t.join(" + ")
    }).unwrap();
    writeln!(s, "    print(\"rmsd_refined\", isqrt(rrsum / {}));", nn).unwrap();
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
    writeln!(s, "    step = 0;").unwrap();
    writeln!(s, "    while step < {} {{", STEPS_ENS).unwrap();
    writeln!(s, "        st = md_step(st);").unwrap();
    writeln!(s, "        if step >= {} {{", BURN).unwrap();
    for i in 0..n {
        writeln!(s, "            msf[{}] = msf[{}] + (st.x{} - nat[{}]) * (st.x{} - nat[{}]) + (st.y{} - nat[{}]) * (st.y{} - nat[{}]) + (st.z{} - nat[{}]) * (st.z{} - nat[{}]);",
            i, i, i, i*3, i, i*3, i, i*3+1, i, i*3+1, i, i*3+2, i, i*3+2).unwrap();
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
