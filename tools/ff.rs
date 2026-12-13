// ff.rs — single source of truth for the production force field.
//
// Shared (via include!) by tools/gen_prod.rs (which emits the Coyote
// engine) and tools/efield.rs (which evaluates energies / relaxes
// structures in native precision). One definition means the fold test
// and the dynamics can never drift apart.
//
// Design: sequence-derived only. Nothing is fitted to the target
// structure; the target is used solely as a scoring reference.
//
//   * backbone bond        universal C-alpha 3.80 A harmonic
//   * local i,i+2 spring   rest from the central residue identity:
//                          PRO 6.50 A (polyproline II extension is the
//                          proline-restricted Ramachandran basin),
//                          GLY 6.00 A (flexible), else 5.60 A
//                          (alpha / 3_10-like local geometry)
//   * local i,i+3 spring   5.20 A in Chou-Fasman helix windows only
//   * local i,i+4 spring   6.30 A in Chou-Fasman helix windows only
//   * excluded volume      non-local pairs (|i-j| >= 4) repel below
//                          5.20 A; the closest non-local C-alpha approach
//                          in folded proteins is ~5.2-5.5 A
//   * contact attraction   favourable non-local pairs (|i-j| >= 5) are
//                          drawn together while farther than 9.0 A, with
//                          a flat bottom between the hard core and 9.0 A.
//                          Flat-bottom potentials reward native-like
//                          packing without forcing one distance, which is
//                          what keeps the native basin frustration-free.
//
// Pair weights follow the literature coarse-grained motif set
// (Ding, Buldyrev & Dokholyan, Biophys J 88:147, 2005): hydrophobic
// burial, aromatic-aromatic packing, aromatic-proline stacking, and
// Asp/Glu-Lys/Arg salt bridges.  Burial uses the Eisenberg consensus
// hydrophobicity x10 (Eisenberg et al., J Mol Biol 179:125, 1984), which
// is the published additive approximation to the Miyazawa-Jernigan
// contact matrix (Bahar & Jernigan, J Mol Biol 281:607, 1998).

pub const BOND_R0SQ: i64 = 14_440_000; // 3800^2
pub const BOND_DEN: i64 = 20_000_000;
pub const I2_DEN: i64 = 3_000_000_000;
pub const I3_DEN: i64 = 4_000_000_000;
pub const I4_DEN: i64 = 6_000_000_000;
pub const NL_CORE2: i64 = 21_160_000; // 4600^2
pub const NL_CORE_DEN: i64 = 40_000_000;
pub const RIN2: i64 = 38_440_000; // 6200^2 — soft inner wall for non-local pairs
pub const RIN_DEN: i64 = 200_000_000;
// Shell attraction for favourable non-local pairs: pairs between RC2 and
// RC_MAX2 are drawn toward RC2.  Inside RC2 the potential is flat (the inner
// wall at RIN2 stops over-collapse), so the model rewards native-like packing
// without imposing a single distance.
pub const RC2: i64 = 72_250_000; // 8500^2 - attraction turns on here
pub const RC_MAX2: i64 = 110_250_000; // 10500^2 - and off here (bounded)
pub const ATT_DEN: i64 = 4_000_000_000;

// Eisenberg consensus hydrophobicity, x10 (positive = buried).
pub fn burial_tenths(name: &str) -> i64 {
    match name {
        "ILE" => 7,
        "PHE" => 6,
        "VAL" => 5,
        "LEU" => 5,
        "TRP" => 4,
        "MET" => 3,
        "ALA" => 3,
        "GLY" => 2,
        "CYS" => 0,
        "TYR" => 0,
        "PRO" => -1,
        "THR" => -2,
        "SER" => -3,
        "HIS" => -4,
        "GLU" => -6,
        "ASN" => -6,
        "GLN" => -7,
        "ASP" => -7,
        "LYS" => -11,
        "ARG" => -18,
        _ => 0,
    }
}

pub fn is_aromatic(name: &str) -> bool {
    matches!(name, "PHE" | "TYR" | "TRP")
}

pub fn charge(name: &str) -> i64 {
    match name {
        "LYS" | "ARG" => 1,
        "ASP" | "GLU" => -1,
        _ => 0,
    }
}

// Favourable-contact weight (0 = no attraction, only hard-core repulsion).
//
// The hydrophobic core term is mean-field and only applies between two
// hydrophobic residues.  The motif terms below are not: an aromatic-proline
// contact is favourable even though proline is hydrophilic on the Eisenberg
// scale, so the motif bonuses are added *before* any burial veto and are not
// suppressed by it.
pub fn contact_weight(a: &str, b: &str) -> i64 {
    let (ba, bb) = (burial_tenths(a), burial_tenths(b));
    let ha = ba >= 3;
    let hb = bb >= 3;
    let mut w = 0i64;
    // Hydrophobic burial term: only between two hydrophobic residues.
    if ha && hb {
        w += (ba + bb) / 2;
    }
    // Aromatic pairing (pi-stacking) and aromatic-proline stacking.
    if is_aromatic(a) && is_aromatic(b) {
        w += 4;
    }
    if (is_aromatic(a) && b == "PRO") || (is_aromatic(b) && a == "PRO") {
        w += 3;
    }
    // Salt bridge (Asp/Glu with Lys/Arg).
    if charge(a) * charge(b) < 0 {
        w += 5;
    }
    if w < 0 {
        w = 0;
    }
    w
}

// i,i+2 virtual-angle rest length (milli-Angstrom) from the three
// residues i, i+1, i+2.  Proline restricts the neighbouring backbone
// dihedrals, so any proline in the window selects the extended
// polyproline-II geometry (C-alpha i,i+2 ~ 6.6 A); a central glycine is
// floppy and sits between PPII and alpha; otherwise the window is
// alpha/3_10-like (~5.6 A).
pub fn i2_rest3(a: &str, mid: &str, c: &str) -> i64 {
    if a == "PRO" || mid == "PRO" || c == "PRO" {
        6600
    } else if mid == "GLY" {
        6000
    } else {
        5600
    }
}

// Chou-Fasman alpha-helix propensity x100.
pub fn pa(name: &str) -> i64 {
    match name {
        "ALA" => 142,
        "ARG" => 98,
        "ASN" => 67,
        "ASP" => 101,
        "CYS" => 70,
        "GLN" => 111,
        "GLU" => 151,
        "GLY" => 57,
        "HIS" => 100,
        "ILE" => 108,
        "LEU" => 121,
        "LYS" => 116,
        "MET" => 145,
        "PHE" => 113,
        "PRO" => 57,
        "SER" => 77,
        "THR" => 83,
        "TRP" => 108,
        "TYR" => 69,
        "VAL" => 106,
        _ => 100,
    }
}

// Helix window test at position i: mean P_alpha over residues i..i+3.
// Uses only residue identities from the sequence.
pub fn helix_window(names: &[&str], i: usize) -> bool {
    if i + 3 >= names.len() {
        return false;
    }
    let mut s = 0i64;
    for k in 0..4 {
        s += pa(names[i + k]);
    }
    s / 4 >= 100
}

// Polyproline-II window: any proline in the four-residue window, provided
// the window is not helical.  A single proline already restricts the
// backbone phi angle, so PPII is the proline-restricted extended helix
// (3 residues per turn, 3.1 A rise): C-alpha i,i+3 = 9.3 A, i,i+4 = 12.3 A.
pub fn ppii_window(names: &[&str], i: usize) -> bool {
    if i + 3 >= names.len() {
        return false;
    }
    let mut pro = 0;
    for k in 0..4 {
        if names[i + k] == "PRO" {
            pro += 1;
        }
    }
    pro >= 2
}

pub fn i3_rest(names: &[&str], i: usize) -> i64 {
    if helix_window(names, i) {
        5200
    } else if ppii_window(names, i) {
        9300
    } else {
        0
    }
}

pub fn i4_rest(names: &[&str], i: usize) -> i64 {
    if helix_window(names, i) {
        6300
    } else if ppii_window(names, i) {
        12300
    } else {
        0
    }
}
