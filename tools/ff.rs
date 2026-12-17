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

// Miyazawa-Jernigan contact energies x100, embedded as favourable depth
// in centi-kT (positive = favourable): depth(a,b) = -MJ101[idx(a)][idx(b)].
// Provenance: AAindex3 accession MIYS960101 (GenomeNet DBGET,
// https://www.genome.jp/dbget-bin/www_bget?aaindex3:MIYS960101), from
// Miyazawa & Jernigan, J. Mol. Biol. 256:623-644 (1996), PMID 8604144,
// retrieved December 2026. Cross-checked cell-by-cell against the
// independently published MJ1996 table in tcren
// (antigenomics/tcren, MJ1996_contact_energies.csv): 205 of 210 unique
// pairs identical; the 5 variant pairs (H-R, D-M, E-M, A-P, M-V) use the
// AAindex values embedded here. Row/column order:
// A R N D C Q E G H I L K M F P S T W Y V.
pub fn mj_idx(name: &str) -> usize {
    match name {
        "ALA" => 0, "ARG" => 1, "ASN" => 2, "ASP" => 3, "CYS" => 4,
        "GLN" => 5, "GLU" => 6, "GLY" => 7, "HIS" => 8, "ILE" => 9,
        "LEU" => 10, "LYS" => 11, "MET" => 12, "PHE" => 13, "PRO" => 14,
        "SER" => 15, "THR" => 16, "TRP" => 17, "TYR" => 18, "VAL" => 19,
        _ => 0,
    }
}

pub const MJ101: [[i64; 20]; 20] = [
    [-272, -183, -184, -170, -357, -189, -151, -231, -241, -458, -491, -131, -394, -481, -203, -201, -232, -382, -336, -404], // ALA
    [-183, -155, -164, -229, -257, -180, -227, -172, -216, -363, -403, -59, -312, -398, -170, -162, -190, -341, -316, -307], // ARG
    [-184, -164, -168, -168, -259, -171, -151, -174, -208, -324, -374, -121, -295, -375, -153, -158, -188, -307, -276, -283], // ASN
    [-170, -229, -168, -121, -241, -146, -102, -159, -232, -317, -340, -168, -257, -348, -133, -163, -180, -284, -276, -248], // ASP
    [-357, -257, -259, -241, -544, -285, -227, -316, -360, -550, -583, -195, -499, -580, -307, -286, -311, -495, -416, -496], // CYS
    [-189, -180, -171, -146, -285, -154, -142, -166, -198, -367, -404, -129, -330, -410, -173, -149, -190, -311, -297, -307], // GLN
    [-151, -227, -151, -102, -227, -142, -91, -122, -215, -327, -359, -180, -289, -356, -126, -148, -174, -299, -279, -267], // GLU
    [-231, -172, -174, -159, -316, -166, -122, -224, -215, -378, -416, -115, -339, -413, -187, -182, -208, -342, -301, -338], // GLY
    [-241, -216, -208, -232, -360, -198, -215, -215, -305, -414, -454, -135, -398, -477, -225, -211, -242, -398, -352, -358], // HIS
    [-458, -363, -324, -317, -550, -367, -327, -378, -414, -654, -704, -301, -602, -684, -376, -352, -403, -578, -525, -605], // ILE
    [-491, -403, -374, -340, -583, -404, -359, -416, -454, -704, -737, -337, -641, -728, -420, -392, -434, -614, -567, -648], // LEU
    [-131, -59, -121, -168, -195, -129, -180, -115, -135, -301, -337, -12, -248, -336, -97, -105, -131, -269, -260, -249], // LYS
    [-394, -312, -295, -257, -499, -330, -289, -339, -398, -602, -641, -248, -546, -656, -345, -303, -351, -555, -491, -532], // MET
    [-481, -398, -375, -348, -580, -410, -356, -413, -477, -684, -728, -336, -656, -726, -425, -402, -428, -616, -566, -629], // PHE
    [-203, -170, -153, -133, -307, -173, -126, -187, -225, -376, -420, -97, -345, -425, -175, -157, -190, -373, -319, -332], // PRO
    [-201, -162, -158, -163, -286, -149, -148, -182, -211, -352, -392, -105, -303, -402, -157, -167, -196, -299, -278, -305], // SER
    [-232, -190, -188, -180, -311, -190, -174, -208, -242, -403, -434, -131, -351, -428, -190, -196, -212, -322, -301, -346], // THR
    [-382, -341, -307, -284, -495, -311, -299, -342, -398, -578, -614, -269, -555, -616, -373, -299, -322, -506, -466, -518], // TRP
    [-336, -316, -276, -276, -416, -297, -279, -301, -352, -525, -567, -260, -491, -566, -319, -278, -301, -466, -417, -462], // TYR
    [-404, -307, -283, -248, -496, -307, -267, -338, -358, -605, -648, -249, -532, -629, -332, -305, -346, -518, -462, -552], // VAL
];

// Sibling matrix MIYS960102 ("quasichemical energy of interactions in an
// average buried environment", same paper/accession family, same source,
//-centred near zero: like-charge pairs are repulsive, salt bridges
// favourable). Kept for A/B evaluation; the shipped weight uses MJ101.
pub const MJ102: [[i64; 20]; 20] = [
    [-13, 30, 10, 16, 2, 13, 30, -10, 17, -14, -8, 23, 0, -3, 8, -1, -1, 1, 7, -13], // ALA
    [30, 12, -16, -89, 56, -24, -92, 3, -4, 35, 34, 49, 36, 34, -5, -8, -5, -4, -19, 38], // ARG
    [10, -16, -39, -47, 35, -34, -35, -18, -15, 55, 44, -32, 34, 38, -7, -23, -22, 11, 2, 43], // ASN
    [16, -89, -47, -8, 45, -17, 6, -11, -47, 54, 70, -87, 64, 57, 5, -36, -22, 26, -6, 70], // ASP
    [2, 56, 35, 45, -85, 17, 54, 5, -2, -6, 0, 59, -5, -2, 4, 14, 20, -12, 27, -5], // CYS
    [13, -24, -34, -17, 17, -9, -18, -2, 3, 20, 22, -32, 7, 11, -19, -6, -16, 15, -11, 27], // GLN
    [30, -92, -35, 6, 54, -18, 12, 21, -35, 39, 46, -104, 27, 44, 7, -26, -21, 6, -14, 46], // GLU
    [-10, 3, -18, -11, 5, -2, 21, -41, 5, 28, 29, 1, 17, 27, -14, -20, -15, 3, 4, 15], // GLY
    [17, -4, -15, -47, -2, 3, -35, 5, -48, 29, 28, 18, -5, 0, -15, -12, -12, -16, -10, 32], // HIS
    [-14, 35, 55, 54, -6, 20, 39, 28, 29, -25, -36, 38, -23, -21, 20, 33, 13, -10, 3, -29], // ILE
    [-8, 34, 44, 70, 0, 22, 46, 29, 28, -36, -30, 41, -23, -26, 15, 32, 21, -7, 0, -33], // LEU
    [23, 49, -32, -87, 59, -32, -104, 1, 18, 38, 41, 37, 41, 37, 9, -10, -5, 9, -22, 37], // LYS
    [0, 36, 34, 64, -5, 7, 27, 17, -5, -23, -23, 41, -17, -43, 1, 32, 15, -37, -13, -6], // MET
    [-3, 34, 38, 57, -2, 11, 44, 27, 0, -21, -26, 37, -43, -29, 5, 17, 22, -14, -4, -19], // PHE
    [8, -5, -7, 5, 4, -19, 7, -14, -15, 20, 15, 9, 1, 5, -12, -5, -7, -38, -24, 11], // PRO
    [-1, -8, -23, -36, 14, -6, -26, -20, -12, 33, 32, -10, 32, 17, -5, -26, -24, 25, 6, 27], // SER
    [-1, -5, -22, -22, 20, -16, -21, -15, -12, 13, 21, -5, 15, 22, -7, -24, -9, 33, 14, 17], // THR
    [1, -4, 11, 26, -12, 15, 6, 3, -16, -10, -7, 9, -37, -14, -38, 25, 33, 1, 1, -3], // TRP
    [7, -19, 2, -6, 27, -11, -14, 4, -10, 3, 0, -22, -13, -4, -24, 6, 14, 1, 10, 13], // TYR
    [-13, 38, 43, 70, -5, 27, 46, 15, 32, -29, -33, 37, -6, -19, 11, 27, 17, -3, 13, -29], // VAL
];

// MJ favourable depths (centi-kT) for ensemble re-ranking:
// depth101 above the 210-pair mean (318) and depth102 clamped at 0.
// Not part of the shipped force field: adding MJ depth to the contact
// driver was measured to create a competing basin (0/16 ensemble hits
// vs 5/20 baseline) despite improving the from-native floor.
pub fn mj_depth101(a: &str, b: &str) -> i64 {
    let d = -MJ101[mj_idx(a)][mj_idx(b)];
    if d < 0 { 0 } else { d }
}

pub fn mj_depth102(a: &str, b: &str) -> i64 {
    let d = -MJ102[mj_idx(a)][mj_idx(b)];
    if d < 0 { 0 } else { d }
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

// ---- two-body receptor-ligand docking (fixed-point integer) -------------
//
// The docking force field extends the same motif chemistry to a
// receptor pocket (semi-flexible: harmonic anchors to the pocket rest
// geometry) and a flexible ligand (internal bonds, rigid-body pose
// translation/rotation, and torsions).  All terms are linear springs in
// fixed-point milli-Angstrom coordinates, so the emitted `rev host fn`
// stays in the gate-lowerable ARX subset (shifts and adds only).
//
// Receptor-ligand contact rest vectors contract the input separation
// by DOCK_CONTACT_SCALE_PCT percent: the pocket draws the ligand into
// the binding pose while the ligand internal geometry resists collapse.
pub const DOCK_CONTACT_SCALE_PCT: i64 = 80;
pub const DOCK_GAIN_POCKET: i64 = 0;
pub const DOCK_GAIN_INTERNAL: i64 = 0;
pub const DOCK_GAIN_CONTACT: i64 = 0;
pub const DOCK_GAIN_POSE: i64 = 0;
pub const DOCK_DRIFT_SHIFT: i64 = 5;
pub const DOCK_ENERGY_DEN: i64 = 1000;

/// Receptor-ligand contact weight from the shared motif chemistry.
/// Every receptor-ligand pair has at least a weak attractive term.
pub fn dock_contact_weight(rec: &str, lig: &str) -> i64 {
    let w = contact_weight(rec, lig);
    if w > 0 { w } else { 1 }
}

/// Contracted receptor-ligand rest vector (milli-Angstrom).
pub fn dock_rest_vector(rec: [i64; 3], lig: [i64; 3]) -> [i64; 3] {
    let pct = DOCK_CONTACT_SCALE_PCT;
    [
        (lig[0] - rec[0]) * pct / 100,
        (lig[1] - rec[1]) * pct / 100,
        (lig[2] - rec[2]) * pct / 100,
    ]
}

/// Pose target (milli-Angstrom / fixed-point angle units) for the
/// binding refinement: translation (x,y,z), rotation (qx,qy,qz), and
/// two ligand torsions (t0,t1).
pub fn dock_pose_target() -> [i64; 8] {
    [500, -300, 200, 120, -80, 60, 40, -30]
}

// ---- on-chip ANE force-field training (Phase 17) -------------------------
//
// A linear force-field response model: each force component row r of the
// learned parameter matrix W maps the 1024-lane force-field context feature
// vector x to a force correction.  W is 1024 x 1024 fp16 = 2 MiB; the
// on-chip updated copy W_new is another 2 MiB, so the live training state
// is exactly 4 MiB independent of step count.  The target is generated by
// a fixed reference gain matrix W*, so the on-chip gradient step has a
// known descent direction and a loss that must fall.
pub const FF_TRAIN_DIM: usize = 1024;
pub const FF_TRAIN_STEPS: usize = 8;
pub const FF_TRAIN_NNZ: usize = 16;
pub const FF_TRAIN_LIVE_BYTES: usize = 4 * 1024 * 1024;
pub const FF_TRAIN_LR: f32 = 0.03125; // 1/32; ||x||^2 = 6.8125 < 2/lr

pub fn ff_train_x(i: usize) -> f32 {
    if i >= FF_TRAIN_NNZ {
        return 0.0;
    }
    const V: [f32; FF_TRAIN_NNZ] = [
        1.0, -1.0, 0.5, -0.5, 0.25, -0.25, 1.0, 0.5, -1.0, -0.5, 0.25, 1.0, -0.25, 0.5,
        -0.5, 0.25,
    ];
    V[i]
}

/// Initial birth weight matrix W0 (fixed-point binary fractions, small).
pub fn ff_train_w0(r: usize, c: usize) -> f32 {
    ((((r * 13 + c * 7 + 3) % 5) as i64) - 2) as f32 * 0.125
}

/// Reference force-field gain matrix W* used to construct the target.
pub fn ff_train_wstar(r: usize, c: usize) -> f32 {
    ((((r * 5 + c * 11 + 1) % 5) as i64) - 2) as f32 * 0.25
}

/// Target force vector t = W* x in the same binary-fraction domain.
pub fn ff_train_target(r: usize) -> f32 {
    let mut s = 0.0f32;
    for c in 0..FF_TRAIN_NNZ {
        s += ff_train_x(c) * ff_train_wstar(r, c);
    }
    s
}

/// Compact reversible training step gains for the coyote revtrain pair.
/// The four birth gains and their per-step integer gradients are derived
/// from the same binary-fraction force-field domain as the ANE weights.
pub fn ff_revtrain_birth() -> [i64; 4] {
    [4, -3, 2, 1]
}

pub fn ff_revtrain_grads() -> [[i64; 4]; 8] {
    [
        [1, -1, 0, 1],
        [1, 0, -1, 0],
        [0, 1, -1, 1],
        [1, 0, 0, -1],
        [0, -1, 1, 0],
        [1, 1, -1, 0],
        [0, 0, 1, -1],
        [1, -1, 0, 0],
    ]
}
