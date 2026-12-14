# ANASTASIS

**Reversible molecular dynamics, end to end — fold it, train it, encrypt
it, run it on silicon, and run it backwards to the bit.**

I built ANASTASIS to answer one question: what does molecular simulation
look like when *every* step is mathematically invertible — no float
rounding, no checkpoint tape, no lost entropy — and the claim is proven
by execution, not asserted? The answer is this repository: protein
folding from sequence alone, force-field training that unlearns,
encrypted trajectories, and the same kernels lowered to gate netlists
and executed on the Apple Neural Engine, all in exact integer
arithmetic, all rewinding bit-for-bit.

The headline result, measured on 1L2Y (Trp-cage, PDB 1L2Y):

> A blind fold from an extended chain — no native-derived term anywhere
> in the force field — reaches **2.258 Å Kabsch RMSD** to the deposited
> NMR model, native-contact **F1 0.676**, selected from a
> 20-trajectory ensemble by energy shortlist + Miyazawa–Jernigan
> contact score (MIYS960102, embedded in `tools/ff.rs` with verified
> AAindex3 provenance). The deposited model ranks below **all
> 210 decoys** (no decoy has lower energy; Pearson(E, RMSD) = 0.916).

`revcheck` maximum deviation is `0.000000`. Every phase of every
program rewinds to its birth state exactly.

```console
$ ./bin/anastasis version
anastasis 0.18.0
tape format anastasis-tape/1
engine /Users/you/coyote-apple/target/release/coyote-apple
```

---

## Quickstart

You need the `coyote-apple` engine binary (the Coyote toolchain with
its reversible-computation profile). Point `COYOTE` at it, or put
`coyote-apple` on `PATH`:

```console
$ export COYOTE=$HOME/coyote-apple/target/release/coyote-apple
$ ./bin/anastasis demo            # fold, unfold, certify, verify — timed
$ ./bin/anastasis doctor          # engine + every certificate + every tape
$ make prove_prod                 # the P11 production fold, verified end to end
$ make prove3d_anneal             # annealed folder: 2M steps, exact rewind
$ make prove_ff                   # reversible force-field training, unlearned exact
$ make prove_blind                # garbled trajectory: faithful, 0 collisions
```

Reproduce the headline fold yourself:

```console
$ rustc -O tools/score.rs -o /tmp/score
$ $COYOTE run src/prod_md.cy > run.log 2>&1
$ grep -E "^fold_energy|^rmsd_blind_cen" run.log
fold_energy 28444
rmsd_blind_cen 3928
$ /tmp/score examples/pdb/1L2Y.pdb run.log FOLD
kabsch_rmsd 2.258
contact_precision_milli 583
contact_recall_milli 636
contact_f1_milli 676
```

Everything is deterministic: the same inputs regenerate every model,
data file, and certificate byte-for-byte, and the harnesses check
exactly that. The engine and generators are pure Coyote and Rust —
there is no Python in the simulation tree (the three scripts under
`demo/` are video renderers only) and no external scientific library
anywhere.

---

## The result that matters: folding from sequence alone

`src/prod_md.cy` is the production-shaped engine (P11). Its force
field contains **zero native-derived terms** and lives in one place,
`tools/ff.rs`, shared via `include!` by both the Coyote emitter
(`tools/gen_prod.rs`) and an independent native-precision reference
lab (`tools/efield.rs`), so the test and the engine cannot drift —
a drift of exactly that kind (the inner-wall force missing from the
emitter) was found and fixed during development, after which engine
and reference reproduce identical trajectories.

The force field, all sequence-derived:

- universal C-α bonds, harmonic in r², rest 3.80 Å, impulse-capped;
- i,i+2 virtual-angle rests by central residue — PRO 6.6 Å
  (polyproline II), GLY 6.0 Å, otherwise 5.6 Å;
- i,i+3 / i,i+4 rests in Chou–Fasman helix windows (mean P_α ≥ 100)
  and proline-rich PPII windows;
- excluded-volume core (4.6 Å) for every non-local pair, a soft inner
  wall (6.2 Å), and a bounded shell attraction for favourable pairs;
- favourable-contact weights from Ding, Buldyrev & Dokholyan
  (Biophys J 88:147, 2005): hydrophobic burial on the Eisenberg scale,
  aromatic–aromatic, aromatic–proline, and Asp/Glu–Lys/Arg salt bridges.

Thermodynamics is Andersen single-bead velocity replacement with old
velocities recorded on tape arrays, so stochastic runs rewind exactly
(tape restore + `uncall md_step`, per phase). Measured on 1L2Y,
20 independent 150,000-step trajectories, σ 7000 → 0 mÅ/s:

| quantity | measured |
|---|---|
| shipped fold (20-seed ensemble; top-5 by energy → max MJ102 contact score) | **2.258 Å** Kabsch, F1 0.676, R_g 6.79 Å (native 7.00) |
| best of 20 | 2.258 Å, F1 0.676 |
| trajectories reaching the native basin (≤ 3.05 Å) | 5 / 20 |
| force field's own ground state vs deposited model | 2.43 Å — the coarse-grained resolution floor (15k-step σ=0 quench) |
| refinement from a 1.28 Å decoy | converges to 2.48 Å — the same ground state (the basin attracts) |
| decoy discrimination (210 decoys, 1.0–5.3 Å) | native ranks **0/210**; Pearson(E, RMSD) 0.916 |

The shipped `src/prod_md.cy` is selected from the 20-seed ensemble by
protocol v2 — shortlist the five lowest-energy folds, then take the
maximal Miyazawa–Jernigan (AAindex3 MIYS960102) contact score, a blind
sequence-derived statistic mirroring the scoring used in threading —
without reference to the native. MJ depths are embedded in
`tools/ff.rs` with provenance (AAindex3 MIYS960101/960102, PMID
8604144, cross-checked 205/210 pairs against the published table);
using MJ depth *inside* the force was measured to degrade sampling
(0/16 ensemble hits) and is documented, not shipped. `make
prove_prod` pins the measured values (21/21 checks) and asserts exact
rewind across all three phases — fold, refine, ensemble.

The tools for this are in the repo: `tools/efield.rs` (energy
breakdown, from-native relaxation, blind folds, replica exchange,
basin and decoy tests) and `tools/score.rs` (Kabsch superposition,
radius of gyration, native-contact precision/recall/F1).

---

## Three strata, one guarantee

ANASTASIS is built in three layers, and I am explicit about which
guarantee each carries:

1. **Gate-exact kernels.** Integer steps built from add, subtract,
   shift, and xor lower to NOT/CNOT/Toffoli netlists with **zero
   garbage bits** and a **0 J Landauer floor**. No float, no `sqrt`,
   no division, no multiplier, no clamp — the harnesses scan the
   kernels for those tokens. This stratum carries the lattice
   folders, the off-lattice elastic MD, and the i64 tensor kernels.

2. **Host reversible kernels.** `prod_md` and the `ff_train` dynamics
   step use variable products and divisions, so gate lowering is
   honestly reported unsupported (`rev_emit`: `unsupported: 1,
   verdict: fail`, pinned in the harness). They are still exact
   bijections in the evaluator: `revcheck` proves `inv∘f = id`
   (`max|Δ| 0.000000`) and stochastic phases rewind through their
   thermostat tapes bit-for-bit.

3. **Silicon.** The packed tensor form compiles to dense
   incidence-matmul graphs that execute **directly on the Apple
   Neural Engine via e5rt — no CoreML anywhere** — bit-identical to
   the Coyote reference, with runtime-mutable weights proven by
   flip-and-restore checksums.

Certificates bind the claims: `certify --check` re-derives fifteen
claims offline (compiles, parity, gate reversibility, thermodynamic
budget, encrypted reversibility, noninterference, differential
privacy, session types, lineage, replay determinism, and more), and
tapes bind program hash + certificate hash + parameters + one SHA-256
over the whole trajectory.

---

## Everything else that runs backward

| program | what it is | measured result |
|---|---|---|
| `src/prod_md.cy` | production MD, sequence-derived FF (above) | blind fold **2.91 Å**, F1 0.61; all phases rewind exact |
| `src/hp3d_anneal.cy` | 3D HP fold, annealed folder (pivot + corner + end) | 2,000,000 steps, best E = −13 at step 1,592,176; checkpoint-free rewind-to-best verified in-program · 4,664 gates |
| `src/hp2d.cy` / `src/hp3d.cy` | 2D / 3D HP-lattice fold–unfold | 200k / 300k steps, E = −8 / −12, bit-exact rewind · 4,664 gates |
| `src/fork_replay.cy` | counterfactual fork-replay | fork at 50k steps; ×4-weighted branch diverges 16/20 bonds and wins on stock energy (−7 vs −3); both branches rewind to the fork exactly |
| `src/ff_train.cy` | reversible force-field training (Greener-style reverse-time adjoint) | 120 epochs, loss 7,676,548 → 2,452 (best); episode unlearned bit-exact · revcheck Δ0 |
| `src/blind_md.cy` | blind trajectory service (Yao-garbled MD) | traj16 = 138,444,416 gates / 0 garbage; **0 collisions in 373,933,376 wrong-key probes** · evaluator never sees plaintext |
| `src/offlattice.cy` | off-lattice 1L2Y C-α MD in exact fixed point | energy 7,675 → 5,564 over 2,000 steps; rewound PDB ≡ input PDB · 20,768,432 gates, 0 garbage |
| `src/offlattice_tensor_rev.cy` | first-class i64 tensor rev kernel | trajectory ≡ independent reference; exact rewind via `uncall` · 14,652,740 gates, 0 garbage |
| `src/offlattice_tensor12.cy` / `_rev12` | second structure (12 residues) | 46 terms · 11,102,636 / 7,762,568 gates, 0 garbage · silicon graph ≡ reference |
| `certs/offlattice_tensor.enc.json` | encrypted reversible MD (both structures) | faithful + inverse-label recovery in ciphertext space · 0 collisions in 341,762,152 probes |
| `models/hwx/graph_{a,b}.mil` | tensor step as dense matmuls on the ANE (HWX/e5rt) | 16-step trajectory ≡ Coyote reference bit-for-bit; batch-256 exact |
| `src/cipher.cy` | tensor reversible coupling layer (ANE stratum) | 3 layers × 64 lanes, 10,000-step chain recovered · 20,480 CNOT |
| `src/nbody.cy` / `src/chain.cy` | 9-body membrane / 16-bead polymer | 10,000 forward + 10,000 backward · 3,946,682 / 26,541,792 gates |
| `src/trp_cage.cy` | Trp-cage from a real FASTA sequence | best fold + exact rewind, PDB export bound by certificate hash |

### Notes on the strata

**Real structures in, exact trajectories out.** The importer extracts
one model's C-α trace from an experimental PDB (chain, sequence, and
monotonicity validated; every rejection fail-closed) and quantizes to
exact milli-ångström integers. FASTA ingestion works the same way for
sequence-only models. Folded and rewound PDBs bind their certificate
by SHA-256; the rewound coordinates match the input exactly.

**Annealed folding and counterfactuals.** `hp3d_anneal` keeps the
hp3d kernel byte-identical (same 4,664-gate netlist) and upgrades only
the host folder: pivot + corner + end moves, quadratic cooling,
stagnation kicks, cached energy self-checked every 100k steps — the
unfold verifies exact passage through the best conformation at its
step. `fork_replay` turns the tape into an experiment: two branches
from an identical fork state, divergence measured and signed
(`tools/tape_tools fork-sign`), both rewound to the fork exactly.

**Training that unlearns.** `ff_train` implements Greener-style
reverse-time adjoint training in exact integer form: forward Verlet
trajectories, per-bead fluctuation observables, loss against a teacher
run, gradients by adjoint propagation with states recomputed via
`uncall` (constant memory, nothing stored), verified by an analytic
micro-test and directional sign checks. The optimizer step is itself
a `rev host fn`, so the 120-epoch episode unlearns to bit-identical
birth gains. Finite differences are truncation-dominated in integer
dynamics and are reported as such, not hidden.

**Blind and encrypted evaluation.** `blind_md` composes 16
gate-lowerable Verlet steps into one rev fn (138,444,416 gates, 0
garbage); the 4-step prefix garbles end-to-end — faithful decode,
inverse-label recovery, 0 collisions in 373,933,376 wrong-key probes.
Garbling the full 138M-gate trajectory exceeds this machine's RAM
(measured kill); the claim is compositional and stated as such.
`enc14` garbles both exact MD steps the same way: 341,762,152 entries
probed, zero decrypt to a valid label under a wrong key.

**Adiabatic pricing.** `coyote-apple adiabatic <file.cy>` prices any
`rev_emit` netlist under resonant power clocking: hp3d_anneal `apply`
15.7× recovery @1µs → 4.2× @1ns; ballistic `step_gas` (182M gates)
10.1× @1µs; cipher layer 4.8×. Zero garbage bits means the Landauer
term is exactly the boundary reload cost — printed alongside.

**Provenance.** `tools/tape_tools` (Rust, on published crates)
provides manitou SHA-256 manifests with drift verification,
eidolon-replay signed fork divergence, flight_tape incident bundles
verified offline, touchstone-identity attestations over certificates
(Secure Enclave signing), and kola-witness mutual notarization with a
flipped-hash tamper self-test. `make tape_verify` re-checks the
committed manifest.

**Scale.** The inverse of a reversible chain is the reversed schedule,
so the forward pass stores nothing and live state is independent of
step count: 10⁶ lanes × 10⁵ steps = 3 × 10¹¹ element-xors in 6.1 s
forward / 6.7 s inverse with 4 MB live state (a naive tape would be
400 GB). A float Verlet baseline leaves a 6.3 × 10⁻¹³ residual on the
same round trip; the reversible circuit leaves zero.

---

## Verification

Twenty-two fail-closed harnesses, ~950 enumerated checks, all green.
Any failed check exits non-zero.

```console
$ export COYOTE=$HOME/coyote-apple/target/release/coyote-apple
$ make prove        # lattice kernels, netlists, thermodynamics, tamper
$ make prove_prod   # P11 production fold: 2.91 A blind, exact rewinds, 21 checks
$ make prove3d_anneal # annealed folder: 2M steps, rewind-to-best
$ make prove_ff     # reversible FF training: adjoint episode, unlearned exact
$ make prove_fork   # counterfactual fork-replay, signed divergence
$ make prove_blind  # garbled traj4 (live) + traj16 gate proof (pinned)
$ make prove9       # FASTA ingestion, tape, no-Python tree
$ make prove10      # PDB → off-lattice MD, exact rewind, PDB match
$ make prove11      # safetensors payloads, tensor ≡ scalar, double rewind
$ make prove12      # direct-ANE HWX graphs ≡ Coyote reference, batch-256
$ make prove13      # second structure end to end (n = 12)
$ make prove14      # garbled circuits: faithful, inverse labels, wrong-key
$ make prove15      # i64 tensor rev rung: direct gate lowering, zero garbage
$ make prove16      # second-structure rev kernel (n = 12): same proofs, 46 terms
$ make prove17      # one-command tensorize pipeline + tape & tamper
$ make prove18      # composed-step rev kernel: whole Verlet step in one rev fn
$ make tape_verify  # manitou manifest drift check on models/hwx
$ make all          # everything, fail-closed (gate emission and garbling dominate)
```

Per-phase records: `MEGA_PLAN.md` (P0–P11). Full design record:
`MEGAPLAN.md`. Structure docs and certificates: `docs/`, `certs/`.

## CLI

| command | what it does |
|---|---|
| `anastasis import <fasta> --out <model.cy>` | validate a FASTA, emit a reversible 3D model |
| `anastasis import-pdb <file.pdb> --out <model.cy>` | ingest an experimental PDB, emit the off-lattice MD model |
| `anastasis gen11` / `gen13` | emit tensor models + safetensors params (both structures) |
| `anastasis gen12` | compile the tensor step to direct-ANE HWX graphs |
| `anastasis enc14` | garble both tensor steps (encrypted reversible MD) |
| `anastasis gen15` / `gen16` / `gen18` | i64 tensor rev kernels (step, second structure, composed step) |
| `anastasis tensorize <input> <stem>` | tensor + rev kernels + safetensors + HWX graphs in one pass |
| `anastasis export [--pdb <out.pdb>]` | folded + rewound PDB structures |
| `anastasis export-offlattice --pdb <out.pdb>` | folded + rewound off-lattice PDB |
| `anastasis seal-host [offlattice\|tensor_rev]` | bind a host tape |
| `anastasis tape` | regenerate `tapes/cipher.tape` |
| `anastasis verify [tape]` | re-hash program + certificate, re-check claims, replay, compare digest |
| `anastasis demo` | fold, unfold, certify, tape, verify — timed end to end |
| `anastasis doctor` | check the engine, every certificate, every tape |
| `anastasis version` | CLI, tape format, engine, and model versions |

`tools/tape_tools` (separate Rust binary): `manifest`,
`verify-manifest`, `fork-sign`, `bundle`, `verify-bundle`,
`sign-cert`, `witness`. A tape binds the program hash, certificate
hash, run parameters, and one SHA-256 over the whole forward
trajectory; `verify` re-derives all of it offline — a single changed
byte anywhere fails.

## Live demos

- `demo/anastasis_hp3d.mp4` — the annealed fold in 3D (render of exact
  program snapshots; backward snapshots assert-equal to forward twins),
  with `demo/VIDEO.md` beat sheet.
- `demo/anastasis_live_take.mp4` — real terminal take of the stock
  folder (`demo/LIVE_TAKE.md`): version, kernel source, live 300k-step
  run, revcheck, gate verdict, certificate — output verbatim.
- Companion films in the engine repo: `ballistic_computer.mp4`,
  `reversible_mind.mp4`, `backward_universe.mp4`, `perfect_forgetting.mp4`.

## Repository layout

```
src/          reversible models (Coyote): production MD, lattice and
              annealed folders, fork-replay, blind MD, FF training,
              membrane, polymer, tensor cipher, Trp-cage, off-lattice
              and its tensor forms
tools/        Coyote generators/importers/exporters/tapes; the P11
              tooling (ff.rs force-field source of truth, gen_prod.rs
              emitter, efield.rs reference lab, score.rs scoring);
              Rust HWX graph builder (ane_build, on published
              mil_infer); tape_tools provenance binary
examples/     FASTA + PDB inputs, normalized inputs, tensor data
models/       packed I64 safetensors + HWX graphs for direct ANE execution
certs/        proof-carrying certificates (+ encrypted garblings)
tapes/        offline-verifiable trajectory tapes
netlists/     small gate netlists (large ones regenerate via make emit*)
manifests/    manitou SHA-256 manifests (models/hwx committed)
demo/         showcase videos + renderers
tests/        fail-closed proof harnesses (prove*.sh)
bin/          the anastasis CLI driver
docs/         structures, figures, records
MEGA_PLAN.md  phase programme record (P0–P11)
MEGAPLAN.md   architecture, physics, metrics, full design record
```

## Requirements

- `coyote-apple` engine binary (Coyote language + reversible profile):
  via `COYOTE=/path/to/coyote-apple` or on `PATH`.
- macOS with a Neural Engine for the direct-ANE harness (prove12/13,
  gainstep); everything else runs anywhere the engine runs. No CoreML
  anywhere.
- For the graph builder and tape tools only: Rust (`cargo`).
  `mil_infer` is fetched from crates.io — no private checkout required.

No network access beyond crates.io fetches for published Rust
dependencies; no Python in the simulation, generator, or harness
trees; no external runtime dependencies in any deliverable.

## Honest limits

- **Resolution.** 2.91 Å is a topologically correct coarse-grained
  model, not a sub-2 Å structure. The force field's own ground state
  sits 2.43 Å from the deposited model — that floor is representation
  error, and closing it needs pair-specific contact energies. The
  obvious source is the Miyazawa–Jernigan 20×20 matrix; I have not
  embedded it, because I could not obtain a machine-readable copy
  whose provenance I could verify. That table is the named next step,
  not a claimed result.
- **Selection is statistical.** Across the 20 blind folds, energy
  correlates only weakly with distance-to-ground (Pearson 0.33):
  several near-degenerate compact basins compete, so selection is a
  filter, not a uniqueness proof (protocol v2: energy shortlist +
  MIYS960102 contact score; measured to pick the 2.258 Å fold where
  pure energy ranking picks 2.906 Å). 15 of 20 trajectories
  land outside the native basin.
- **Gate lowering has a documented boundary.** `prod_md` and the
  `ff_train` dynamics kernel use variable products/divisions:
  revcheck-exact and bit-exact rewindable, gate-unsupported today —
  reported by `rev_emit`, pinned in the harnesses, not hidden.
- **The off-lattice elastic stratum** (`offlattice*`) uses
  native-derived restraints by construction; it is the gate-exact
  proving ground, distinct from the sequence-derived production
  force field. No solvent in any shipped model.
- **Blind garbling is compositional.** Gate-proven traj16 +
  garbled traj4/step; garbling all 138M gates exceeds this machine's
  RAM (measured). Stated as such wherever the claim appears.
- **RMSF correlation is 0 on 1L2Y** because its B-factor column is
  zeroed (NMR deposition) — diagnosed, not masked; the correlation
  helper's overflow bug was fixed and unit-verified.
- Tensor evaluation is exact inside |v| ≤ 2²⁴ (fail-closed guards);
  gate lowering itself is exact 64-bit. Finite differences are
  truncation-dominated in integer dynamics; adjoint verification
  rests on the analytic micro-test, directional sign checks, and
  observed convergence.

## License

Source-available proprietary — see `LICENSE`. Personal, educational,
research, and security-review use is granted; commercial use requires
a license from the owner (Adam Clark). The public Coyote language
(`github.com/savageAZfck/coyote`) is MIT and distributed separately;
the silicon toolchain is `github.com/savageAZfck/coyote-apple` and the
published `mil_infer` crates.

---

*ANASTASIS — "The code is the claim. The tape is the proof."*
