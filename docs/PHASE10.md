# Phase 10 — off-lattice protein MD

Status: **implemented.** Phase 9 folds real FASTA sequences on a cubic lattice
(3 bits per bond, six directions). Phase 10 removes the lattice: the input is a
real experimental PDB structure, quantized to exact integer coordinates, and
integrated with velocity Verlet in pure fixed point. There is no float, no
`sqrt`, no division, and no multiplier in the reversible kernel.

The public claim and the public code agree. The code is the claim.

## The hard constraint

Reversibility in Phase 9 is free because every kernel is an involution and every
decision is *recorded* (the Metropolis accept bit is packed into the move, not
consumed). Off-lattice MD does not get that for free: a force field contains
multiplication, division, and square roots, and none of those are bijections on
fixed-point integers.

Rule for the whole phase:

> Every operation either is a bijection, or records exactly what it destroys.

- add, sub, xor: free.
- multiply by `2^k` (`shl`): exact and invertible.
- arithmetic right shift (`shr` plus a sign-fill correction): the drift writes
  `x += v >> k` and leaves `v` untouched, so the inverse recomputes the same
  shift and subtracts it; the discarded low bits are never needed.
- variable multiply, variable divide, `sqrt`, table lookups: **not** invertible.
  They are excluded from the certified path.

A design that ignores this rule will "pass" on floats and fail on the first
bit-level check. That is the whole point of the phase.

## State

```coyote
struct Off {
    x0, y0, z0, vx0, vy0, vz0: i64,
    ...
    x19, y19, z19, vx19, vy19, vz19: i64,
}
```

| item | value |
|---|---|
| coordinates | milli-ångström integers (`scale_milli 1000`) |
| velocities | same units, integrated against a power-of-two `dt` |
| 20 residues | 120 words × 8 B = 960 B |
| topology | static, compile-time: 19 bonds, 18 angles, 17 dihedrals, 33 contacts |
| residue stream | none — the certified force field discards no bits |

Live state is `O(N)` and independent of step count, same as Phase 7.

The PDB importer parses model 1, chain A, C-alpha atoms only, and quantizes
each coordinate to its three decimal digits as milli-ångström. The PDB field is
already 0.001 Å, so the conversion is exact and the rewound structure reproduces
the input columns bit for bit.

## Integrator

Half-kick → drift → half-kick:

```
v  += F(x)          // half kick
x  += v >> drift_sh // drift
v  += F(x)          // half kick
```

`dt` is folded into the gain shifts of `F` and into `drift_sh`; there is no
separate time variable to round. The inverse is the same pass with every kick
and drift negated, which is exactly what the compiler's `uncall` emits. It is
exact **iff** `F(x)` is a deterministic integer function and nothing is clamped.
There are no position limits, no velocity caps, and no renormalisation in the
kernel. If a coordinate can run away, the model is wrong, not the integrator.

`drift_sh` is a compile-time constant (currently 5). The drift is a logical
right shift followed by a sign correction, so negative coordinates shift
arithmetically and the inverse recomputes the same shift.

## Force field

Every term is a harmonic spring with a fixed rest vector:

```
F_i = -k (r_ij - r0_ij)      F_j = +k (r_ij - r0_ij)
```

The rest vectors encode four physical interactions, all derived from the input
structure at generation time:

| term | pairs | rest vector |
|---|---|---|
| covalent bond | `i, i+1` | the input bond direction rescaled to exactly 3.8 Å |
| bond angle | `i, i+2` | the input 1-3 separation |
| dihedral | `i, i+3` | the input 1-4 separation |
| HP/MJ contact | `i, j` with `j-i ≥ 3` inside 8 Å | the input contact vector, 88% for hydrophobic pairs, 96% otherwise |

Each term is symmetric, so the net force is exactly zero; each term is linear in
the positions, so the kick inverts by subtraction. No multiplier, no division,
no branch, no clamp. Coefficient multiplication is emitted as repeated addition
(`gain`).

The contacts are repulsive inside their rest separation (the force pushes the
pair apart toward it), so they enforce excluded volume without a `min`/`max`.
The energy diagnostic is the sum of squared residual distances, weighted by the
same gains; it decreases over the certified run (7,675 → 5,564).

The linear form is what makes the phase work: `F(x)` contains no product of two
state variables, no variable divide, and no `sqrt`, so a single half kick lowers
to a fixed NOT/CNOT/Toffoli circuit and the compiler's inverse is exact.

## Gate budget — measured

| quantity | value |
|---|---|
| reversible functions | 1 (`step`) |
| gates lowered | **20,768,432** |
| garbage bits | **0** |
| Landauer floor at 300 K | **0 J** |
| `rev_emit` wall time | ≈ 30 s |
| transient netlist JSON | ≈ 1.5 GB (not committed) |
| `therm` wall time | ≈ 23 s |

For comparison, `src/chain.cy` lowers to 26,568,340 gates, so Phase 10 sits in
the same order of magnitude as the Phase 7 chain and the emitter already has the
headroom. The harness lowers the netlist to `/dev/null` (the full JSON would be
about 1.5 GB); `make emit10` writes `netlists/offlattice.net.json` on demand and
that file is gitignored. The committed artifacts are the certificate, the tape,
and the source.

## Certificate

`certs/offlattice.cert.json` carries the same fifteen claims as every other
model: `compiles`, `differential_privacy`, `encrypted_reversible`,
`gate_reversible`, `legacy_port`, `lineage_carrying`, `model_artifact`,
`noninterference`, `parity`, `replay_determinism`, `reversible`,
`reversible_training`, `session_types`, `thermodynamic_budget`,
`translation_validation`.

The model-specific properties are proven by `tests/prove10.sh`:

| property | proof |
|---|---|
| continuous state | no input coordinate lies on the 3.8 Å lattice |
| no clamping | the extracted `step` body contains no bound, cap, or `min`/`max` |
| zero residue stream | `thermodynamic_budget`: `garbage_bits 0` |
| energy descent | `energy_end < energy_start`, computed exactly |
| geometry | every covalent bond stays in 3.3–4.4 Å in the folded structure |

## Verification surface

`tests/prove10.sh` is fail-closed and covers:

1. every tool typechecks;
2. the CLI reports v0.10.0 and the off-lattice model;
3. the source PDB is 1L2Y model 1 with 20 C-alpha atoms, and no input
   coordinate lies on the 3.8 Å lattice;
4. a fresh import reproduces the normalized input **and** `src/offlattice.cy`
   byte for byte;
5. the importer rejects a missing file, an unknown residue, non-monotonic
   residues, a missing model, a one-residue chain, a missing chain, a
   length-mismatched FASTA, and an invalid FASTA;
6. the reversible kernel contains no `*`, `/`, `sqrt`, `float`, `ashr`, clamp,
   cap, or bound;
7. the simulation is deterministic, recovers bit-exactly, lowers the energy,
   moves all 20 atoms, and keeps every bond in 3.3–4.4 Å;
8. `revcheck` reports `max|Δ| 0.000000` and `inv∘f = id`;
9. `therm` reports `garbage 0 bits` and `Landauer 0.000e0 J`;
10. `rev_emit` produces a passing netlist with zero maximum garbage and a
    nonzero gate count;
11. `certify --check` holds and the certificate carries all fifteen claims;
12. the rewound PDB is coordinate-for-coordinate 1L2Y model 1, the folded PDB
    differs, and both bind the certificate by SHA-256;
13. the host tape verifies offline, replays the trajectory digest, and rejects
    tampering with the trajectory digest, the program hash, or the certificate
    hash;
14. the repository tracks no Python, no Python shebang, and no external
    scientific import.

## Non-goals

All-atom force fields, explicit hydrogens, solvent, PMF scoring, and structure
prediction. The contribution is the reversible pipeline; the force field is the
anisotropic elastic network above.

## Files

| path | role |
|---|---|
| `tools/import_pdb.cy` | PDB → exact milli-ångström normalized input |
| `tools/gen_offlattice.cy` | input → `src/offlattice.cy` (the model) |
| `src/offlattice.cy` | generated 20-residue reversible model |
| `tools/export_pdb.cy` | off-lattice branch: folded + rewound PDB |
| `tools/tape_offlattice.cy` | host tape writer |
| `certs/offlattice.cert.json` | 15 claims |
| `tapes/offlattice.tape` | program + certificate + trajectory digest |
| `tests/prove10.sh` | fail-closed proof harness |
