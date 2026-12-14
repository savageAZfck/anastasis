# Pre-registration: blind multi-target validation of protocol v2 (P12)

Registered **before** any fold of these targets was run. The force field,
protocol, seeds, selection rule, and success criteria below are frozen at
registration. Results will be reported as measured, pass or fail. Any
change to the protocol after this point requires a new registration
document; deviations discovered mid-run (e.g. a PDB that fails to parse)
are reported as deviations, not silently repaired.

## Rationale

The production fold (P11) is demonstrated on one target, 1L2Y
(Trp-cage, 20 residues), with the selection protocol fitted to that
target's ensemble after the fact. This validation tests the *frozen*
protocol — shipped force field, shipped selection rule, fixed seeds —
blind on three unrelated small folders the force field was never tuned
on. Success converts "works on Trp-cage" into "sequence-derived physics
in this engine folds proteins."

## Targets (deposited structures, model 1, chain A, C-α trace)

| id | protein | residues | fold class | source |
|---|---|---|---|---|
| 1VII | villin headpiece HP36 | 36 (41–76) | 3-helix bundle | RCSB `files.rcsb.org/download/1VII.pdb` |
| 1E0L | Pin1 WW domain | 37 (1–37) | 3-stranded β-sheet + loop | RCSB `files.rcsb.org/download/1E0L.pdb` (model 1 of NMR ensemble) |
| 1PGB | protein G B1 domain (GB1) | 56 (1–56) | 4 β-strands + α-helix | RCSB `files.rcsb.org/download/1PGB.pdb` (X-ray, measured B-factors present) |

Files are vendored at `examples/pdb/blind/<id>.pdb` at registration.

## Frozen protocol (identical to the shipped 1L2Y protocol)

- Force field: `tools/ff.rs` exactly as shipped at commit `6ff58df`
  (motif contact weights, ATT_DEN = 4×10⁹; MJ matrices present in the
  file are used **only** by the selection score below, not the force).
- Integrator: engine/`efield` kick–drift–kick with Andersen single-bead
  replacement, σ annealed 7000 → 0 mÅ/s over the fold.
- Seeds: 20 trajectories, LCG seeds `123456789 + k·7919`, k = 0..19,
  extended-chain init (x = 3.80·i Å), 150,000 steps each. Identical
  seed set for every target.
- Selection (blind; uses sequence + trajectory only, never the native):
  rank the 20 folds by total energy; shortlist the top 5; ship the
  shortlist member with maximal MIYS960102 contact score
  (Σ MJ102 depth over non-local pairs |i−j| ≥ 5 with C-α ≤ 8.0 Å).
- Scoring (after selection, for reporting only): Kabsch RMSD to the
  deposited model-1 C-α trace; native-contact F1 at |i−j| ≥ 3,
  C-α ≤ 8.0 Å; R_g vs native; basin hits = folds ≤ 3.05 Å Kabsch.
- Context metric (not a success criterion): per-target ground-state
  floor = Kabsch distance of a 15,000-step σ=0 quench from the deposited
  model, same protocol as the 1L2Y floor (2.43 Å).
- Execution: reference laboratory (`tools/efield.rs` mode `proto`,
  verified trajectory-identical to the engine at matched seed/protocol
  in P11), with engine confirmation runs of each target's selected seed
  via `tools/gen_prod.rs` + `coyote-apple`.

## Pre-declared success criteria

A target **succeeds** iff the protocol-v2 pick (selected blind, above)
achieves **Kabsch ≤ 3.0 Å AND contact F1 ≥ 0.60** against its deposited
structure.

The validation **supports the generality claim** iff **≥ 2 of 3** targets
succeed. All 20 trajectories per target are reported (energies, MJ102
scores, Kabsch, F1), plus: energy-ranking pick, oracle-best fold, hit
rate, and ground floor — pass or fail, no cherry-picking, no re-runs
with new seeds, no parameter changes.

## Known risks, declared in advance

1E0L is an all-β WW domain; the force field has no explicit β-sheet
propensity term (helix and PPII windows only), so 1E0L is the likeliest
failure and the most informative one. 1PGB at 56 residues stresses the
150k-step anneal budget. These risks are part of the test, not excuses
registered after the fact.
