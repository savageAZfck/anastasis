# ANASTASIS

**Molecular dynamics that runs backward exactly — and proves it.**

ANASTASIS simulates protein folding and molecular dynamics in exact
integer arithmetic. Every step is a compiler-derived bijection: run a
trajectory forward ten thousand — or two million — steps, run the
inverse, and you are back at the starting conformation bit-for-bit
(`max|Δ| 0.000000`). The kernels lower to NOT/CNOT/Toffoli gate
netlists with **zero garbage bits** and a **0 J Landauer floor**. There
is no float, no `sqrt`, no division, no multiplier, and no clamp in
any reversible kernel — and no stored trajectory, checkpoint, or
inverse anywhere. The inverse is the reversed gate list.

Every claim ships as a command that re-derives it offline:
fail-closed proof harnesses (~934 enumerated checks), proof-carrying
certificates (`certify --check`, fifteen claims), and tamper-evident
tapes whose digests reproduce only from the exact program and
certificate.

```console
$ ./bin/anastasis version
anastasis 0.18.0
tape format anastasis-tape/1
engine /Users/you/coyote-apple/target/release/coyote-apple
model src/cipher.cy
protein src/trp_cage.cy
offlattice src/offlattice.cy
tensor src/offlattice_tensor.cy
tensor12 src/offlattice_tensor12.cy
tensor_rev src/offlattice_tensor_rev.cy
tensor_rev12 src/offlattice_tensor_rev12.cy
tensor_step src/offlattice_tensor_step.cy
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
$ make prove3d_anneal             # annealed folder: 2M steps, exact rewind
$ make prove_ff                   # reversible force-field training, unlearned exact
$ make prove_blind                # garbled trajectory: faithful, 0 collisions
```

Everything is deterministic: the same inputs regenerate every model,
data file, and certificate byte-for-byte, and the harnesses check
exactly that. There is no Python and no external scientific library
anywhere in the tree — the generator and models are pure Coyote
(safetensors are emitted by a native engine builtin), and the silicon
graph builder is Rust on the published `mil_infer` crate. The
harnesses grep for all of these properties on every run.

## Measured results

| program | capability | measured result |
|---|---|---|
| `src/hp2d.cy` | 2D HP-lattice fold / unfold, 20 residues | 200,000 steps, E = −8, bit-exact rewind · 4,664 gates |
| `src/hp3d.cy` | 3D HP-lattice fold / unfold, 21 residues | 300,000 steps, best E = −12, bit-exact rewind · 4,664 gates |
| `src/hp3d_anneal.cy` | 3D HP fold, annealed folder (pivot + corner + end moves) | 2,000,000 steps, best E = −13 at step 1,592,176, checkpoint-free rewind-to-best verified in-program · 4,664 gates |
| `src/fork_replay.cy` | Counterfactual fork-replay | Fork at 50k steps; ×4-weighted contact branch diverges 16/20 bonds and wins on stock energy (−7 vs −3); both branches rewind to the fork exactly |
| `src/ff_train.cy` | Reversible force-field training (Greener-style reverse-time adjoint) | 120 epochs over an 8-bead elastic network (26 springs): loss 7,676,548 → 2,452 (best), gains converge toward teacher, episode unlearned bit-exact · revcheck Δ0 both kernels |
| `src/blind_md.cy` | Blind trajectory service (Yao-garbled MD) | traj16 = 138,444,416 gates / 0 garbage; traj4 garbled: faithful + inverse-label recovery, **0 collisions in 373,933,376 wrong-key probes** · evaluator never sees plaintext |
| `src/prod_md.cy` (`tools/gen_prod.rs`) | Production MD engine: sequence-derived FF (bonds, i,i+2/i,i+3/i,i+4 sequence rests, excluded-volume core, inner wall, bounded contact attraction), Andersen tape thermostat | Blind fold from an extended chain: **Kabsch 2.91 Å** to the deposited NMR model, native-contact **F1 0.61**, lowest energy of 20 independent trajectories; refinement converges to the force field's ground state (2.38 Å); the deposited model ranks below **all 210 decoys** (Pearson(E, RMSD) 0.92); **all phases rewind bit-exact** · revcheck Δ0; md_step gate-unsupported (documented) |
| `src/trp_cage.cy` | Trp-cage folded from a real FASTA sequence | best fold + exact rewind, PDB export bound by certificate hash |
| `src/nbody.cy` | 9-body mass-spring membrane | 10,000 forward + 10,000 backward · 3,946,682 gates |
| `src/chain.cy` | 16-bead coarse-grained polymer | 10,000 forward + 10,000 backward · 26,541,792 gates |
| `src/cipher.cy` | tensor reversible coupling layer (ANE stratum) | 3 layers × 64 lanes, 10,000-step chain recovered · 20,480 CNOT |
| `src/offlattice.cy` | off-lattice 1L2Y C-α MD in exact fixed point | energy 7,675 → 5,564 over 2,000 steps; rewound PDB ≡ input PDB · 20,768,432 gates, 0 garbage |
| `src/offlattice_tensor.cy` | the same MD as packed tensors | safetensors params + flat tensor kernel ≡ scalar core bit-for-bit; both rewind exact |
| `models/hwx/graph_{a,b}.mil` | tensor step as dense incidence matmuls, executed directly on the ANE (HWX/e5rt — no CoreML anywhere) | 16-step trajectory ≡ Coyote reference bit-for-bit; batch-256 exact |
| `src/offlattice_tensor12.cy` | second structure (12 residues) through the identical pipeline | 46 packed terms · 11,102,636 gates, 0 garbage · silicon graph ≡ reference |
| `certs/offlattice_tensor.enc.json` | encrypted reversible MD (both structures) | faithful + inverse-label recovery in ciphertext space · 0 wrong-key collisions in 341,762,152 probes |
| `src/offlattice_tensor_rev.cy` | first-class i64 tensor rev kernel (`rev fn` kick/drift over static `i64[20,3]` tensors) | trajectory ≡ independent reference; exact rewind via `uncall` · 14,652,740 gates, 0 garbage |
| `src/offlattice_tensor_rev12.cy` | the i64 rev kernel on the second structure (12 residues, `gen16`) | 46 terms · trajectory ≡ reference12 · 7,762,568 gates, 0 garbage |
| `tools/tape_tools` | provenance tooling on published crates (manitou, eidolon-replay, flight_tape, touchstone-identity, kola-witness) | HWX manifest verified no-drift; fork divergence signed (16/20 bonds); flight-tape bundle verified offline; cert attestation signed+verified; mutual witness exchange with tamper detection |
| `tools/ane_build gainstep` | mutable-weight proof on the ANE | flip one incidence entry in the resident blob: 16-step lane checksum diverges (13092→13093); restore reproduces baseline bit-for-bit |

### Real structures in, exact trajectories out

The input can be a real experimental PDB structure. The importer
extracts one model's C-α trace (chain, sequence, monotonicity all
validated, every rejection fail-closed) and quantizes coordinates to
exact milli-ångström integers. The force field is a harmonic elastic
network — 19 covalent bonds (rest 3.8 Å), 18 bond-angle restraints,
17 dihedral restraints, 33 HP/MJ-weighted contacts — every term
linear in the positions, so a half kick `v += F(x)` inverts by
subtraction and drift is an arithmetic shift. Folded and rewound PDB
files bind the certificate by SHA-256; the rewound coordinates match
the input structure exactly.

FASTA ingestion works the same way for sequence-only models: a real
FASTA is the only input, validated residue-by-residue, and the
emitted reversible model is byte-reproducible from it.

### Annealed folding and counterfactuals

`hp3d_anneal` keeps the hp3d kernel byte-identical (same 4,664-gate
netlist, same SHA) and upgrades only the host folder: pivot + corner
flip + end moves, quadratic cooling acceptance, stagnation kicks
(first 80% only), cached current energy self-checked every 100k
steps. The unfold verifies exact passage through the best
conformation at its step — checkpoint-free trajectory navigation.

`fork_replay` turns the tape into an experiment: fork at 50,000
steps, continue baseline and a ×4-weighted-contact branch from
identical state, measure divergence (16/20 bonds; counterfactual
wins on stock energy), and rewind both branches to the fork exactly
before the baseline continues to birth. Divergence is pinned by
harness digest and signed under eidolon-replay (`tools/tape_tools
fork-sign`).

### Force-field training that unlearns

`ff_train` implements Greener-style reverse-time adjoint training in
exact integer form: forward Verlet trajectories of an 8-bead elastic
network, per-bead mean-squared-fluctuation observables, loss against
a teacher run, gradients by adjoint propagation with states
recomputed via `uncall` (constant memory, nothing stored), verified
by directional-derivative sign checks every epoch and an analytic
micro-test (adjoint −56,640 vs analytic −56,646 Q16 on a 1-bead
case). Per-parameter finite differences are truncation-dominated in
integer dynamics and are reported as such in the program output, not
hidden. The optimizer step is itself a `rev host fn`, so the
120-epoch episode unlearns to bit-identical birth gains.

### Blind evaluation

`blind_md` composes 16 gate-lowerable Verlet steps (power-of-two
gains) into one rev fn: 138,444,416 gates, 0 garbage. Its 4-step
prefix garbles end-to-end (`enc_rev`): faithful forward decode,
inverse-label recovery, 0 collisions in 373,933,376 wrong-key
probes. Garbling the full 138M-gate trajectory exceeds this machine's
RAM (measured kill); the claim is compositional and stated as such —
gate-proven composition (traj16) + garbled evaluation at the feasible
prefix (traj4) + garbled step (93,501,776 probes, 0 collisions).

### One force field, packed tensors, silicon

`anastasis gen13` re-emits any structure's force field in tensor
layout: term tensors `rest [87×3]`, `pairs [87×2]`, `types [87]`,
`gains [4]` packed as I64 safetensors — the interchange format of the
ANE stratum — with payloads decoded and summed back against the
source data in the harness (shapes alone are never trusted). The
tensor kernel integrates the flat state `[pos | vel]` term by term;
the scalar reversible core remains the gate-lowerable form. The model
itself proves the two layouts bitwise identical and rewinds both
exactly — the tensor inverse recomputes each force from the positions
it acts on (Bennett reconputation), storing nothing. The tensor form
also exists as pure `rev fn`s over static `i64[20, 3]` tensors
(`src/offlattice_tensor_rev.cy`): dense incidence matmul by frozen
params, elementwise updates, floor-division drift — lowered directly
to 14,652,740 zero-garbage gates with no scalar fallback.

The packed tensors compile to dense incidence-matmul graphs
(`models/hwx/`, built by `tools/ane_build` on the published
`mil_infer` crate) that execute **directly on the Apple Neural
Engine via e5rt — no CoreML anywhere in the loop**, with exactness
structural by fp16 chunk splitting (operands below fp16's exact
ceiling of 2048, recombined host-side in exact i64). Artifacts
rebuild byte-identically from crates.io dependencies — no private
checkout required. `ane_build gainstep` proves the weight surfaces
are mutable at runtime: flip one incidence entry, the lane diverges;
restore it, the baseline checksum returns bit-for-bit.

### Adiabatic pricing

`coyote-apple adiabatic <file.cy>` prices any `rev_emit` netlist
under resonant power clocking: gate-level simulation counts
transitions, conventional heat (½CV²/event) is compared against
adiabatic dissipation ((π²/8)(RC/Tr)CV², capped) plus resonator
circulation loss ((2π/Q)·Σ½CV²). Measured recovery factors:
hp3d_anneal `apply` 15.7× @1µs → 4.2× @1ns; revmind `train_step`
6.9× → 2.1×; cipher tensor layer 4.8×; ballistic `step_gas`
(182M gates) 10.1× @1µs. Zero garbage bits means the Landauer term is
exactly the boundary reload cost — printed by the verb alongside.

### Encrypted evaluation

`anastasis enc14` garbles both exact MD steps with Yao's protocol:
two 128-bit labels per wire version (1,577,984 wires for the
20-residue step, 843,520 for the 12-residue step), one-time-pad
entries per gate (222,760,632 + 119,001,520). The evaluator computes
with labels only; forward evaluation decodes to the plaintext result
and the backward tables recover every initial label — the inverse,
in ciphertext space, with no plaintext exposed in either direction.
All 341,762,152 entries are probed with a wrong key: zero decrypt to
a valid label. Garbling keys derive deterministically from the
netlists; commitments are committed in `certs/` and re-derived by
the harness.

### Provenance tooling

`tools/tape_tools` (Rust, on the published crates) provides:
manitou SHA-256 manifests with drift verification (`manifests/`
committed for `models/hwx`); eidolon-replay signed fork divergence,
anchored to the fork output's SHA-256 and re-verified with
`verify_replay`; flight_tape incident bundles frozen from run output
and verified offline; touchstone-identity attestations over
certificates (signed + verified); kola-witness mutual notarization —
two identities exchange chain-head attestations over the fork tape,
audit confirms against history, and a flipped-hash tamper self-test
is detected. `make tape_verify` re-checks the committed manifest.

### Scale

The inverse of a reversible chain is the reversed schedule, so the
forward pass stores nothing and live state is independent of step
count. The tensor runner consumes the emitted CNOT schedule, splits
lanes across threads, and streams one SHA-256 over the whole
trajectory: 10⁶ lanes × 10⁵ steps = 3 × 10¹¹ element-xors in 6.1 s
forward / 6.7 s inverse (1.09×) on eight threads with 4 MB live
state (a naive tape would be 400 GB), 2.8 s for the one-dispatch
Metal forward — checked bit-for-bit against CPU before inverting.
A float Verlet baseline leaves a 6.3 × 10⁻¹³ residual on the same
round trip; the reversible circuit leaves zero.

---

## How reversibility is enforced

Conventional MD is reversible in theory and lossy in practice:
floating point is not a bijection, thermostats consume unrecorded
entropy, checkpoints store state. ANASTASIS makes irreversible steps
unrepresentable instead of discouraged:

- **Integer-only kernels.** The reversible step contains add,
  subtract, shift, and xor — nothing else. The harness scans the
  extracted kernel for `*`, `/`, `sqrt`, float, and clamp tokens.
- **Compiler-derived inverses.** `revcheck` proves `inv∘f = id` by
  execution (`max|Δ| 0.000000`); `rev_emit` lowers to gates and
  proves the reversed gate list restores every wire.
- **Zero garbage.** Uncomputation is free and erasure is priced:
  `therm` accounts garbage bits and the Landauer floor (0 bits,
  0 J at 300 K on every model).
- **Certificates.** `certify` emits proof-carrying certificates
  (compiles, parity, gate reversibility, thermodynamic budget,
  encrypted reversibility, noninterference, differential privacy,
  session types, lineage, replay determinism, and more);
  `certify --check` re-derives every claim offline.
- **Fail-closed harnesses.** Regeneration byte-identity, tamper
  rejection, importer rejection paths, payload decoding — any failed
  check exits non-zero.

---

## Live demos

- `demo/anastasis_hp3d.mp4` — the annealed fold in 3D (ball-and-stick
  render of exact program snapshots; backward snapshots assert-equal
  to forward twins), with `demo/VIDEO.md` beat sheet.
- `demo/anastasis_live_take.mp4` — no-frills real terminal take of
  the stock folder (`demo/LIVE_TAKE.md`): version, kernel source,
  live 300k-step run (timelapse-badged), revcheck, gate verdict,
  certificate — output verbatim. Re-recordable via
  `demo/record_anastasis_take.py` + `demo/render_live_take.py`.
- Companion films in the engine repo: `ballistic_computer.mp4`
  (Fredkin–Toffoli lattice gas), `reversible_mind.mp4` (capstone
  mind unlearning its episode), `backward_universe.mp4`,
  `perfect_forgetting.mp4`.

## CLI

| command | what it does |
|---|---|
| `anastasis import <fasta> --out <model.cy>` | validate a FASTA and emit a reversible 3D model |
| `anastasis import-pdb <file.pdb> --out <model.cy>` | ingest an experimental PDB and emit the off-lattice MD model |
| `anastasis gen11` | emit tensor model + safetensors params |
| `anastasis gen12` | compile the tensor step to direct-ANE HWX graphs from the packed data |
| `anastasis gen13` | emit the 12-residue tensor model and its safetensors |
| `anastasis enc14` | garble both tensor steps (encrypted reversible MD) |
| `anastasis gen15` | emit the i64 tensor rev kernel + its params |
| `anastasis gen16` | emit the 12-residue i64 tensor rev kernel |
| `anastasis gen18` | emit the composed-step i64 tensor rev kernel |
| `anastasis tensorize <input> <stem>` | tensor + rev kernels + safetensors + HWX graphs |
| `anastasis export --pdb <out.pdb>` | folded + rewound PDB structures |
| `anastasis export-offlattice --pdb <out.pdb>` | folded + rewound off-lattice PDB |
| `anastasis seal-host [offlattice\|tensor_rev]` | bind a host tape |
| `anastasis tape` | regenerate tapes/cipher.tape |
| `anastasis verify [tape]` | re-hash program + certificate, re-check claims, replay, compare digest |
| `anastasis demo` | fold, unfold, certify, tape, verify — timed end to end |
| `anastasis doctor` | check the engine, every certificate, and every tape |
| `anastasis version` | CLI, tape format, engine, and model versions |

`tools/tape_tools` (separate Rust binary): `manifest`,
`verify-manifest`, `fork-sign`, `bundle`, `verify-bundle`,
`sign-cert`, `witness` — see §Provenance tooling above.

A tape binds the program hash, certificate hash, run parameters,
and one SHA-256 over the whole forward trajectory. `verify`
re-derives all of it offline; a single changed byte anywhere fails.

---

## Verification

```console
$ export COYOTE=$HOME/coyote-apple/target/release/coyote-apple
$ make prove        # lattice kernels, netlists, thermodynamics, tamper
$ make prove3d_anneal # annealed folder: 2M steps, rewind-to-best, 28 checks
$ make prove_ff     # reversible FF training: adjoint episode, unlearned exact, 29 checks
$ make prove_fork   # counterfactual fork-replay + pinned divergence, 29 checks
$ make prove_blind  # garbled traj4 (live) + traj16 gate proof (pinned), 18 checks
$ make prove9       # FASTA ingestion, tape, no-Python
$ make prove10      # PDB → off-lattice MD, exact rewind, PDB match
$ make prove11      # safetensors payloads, tensor≡scalar, double rewind
$ make prove12      # direct-ANE HWX graphs ≡ Coyote reference, batch-256
$ make prove13      # second structure end to end (n = 12)
$ make prove14      # garbled circuits: faithful, inverse labels, wrong-key
$ make prove15      # i64 tensor rev rung: direct gate lowering, zero garbage
$ make prove16      # second-structure rev kernel (n = 12): same proofs, 46 terms
$ make prove17      # one-command tensorize pipeline + tensor_rev tape & tamper
$ make tape_verify  # manitou manifest drift check on models/hwx
$ make all          # everything, fail-closed (gate emission and garbling dominate)
```

**~934 enumerated checks, all green:** lattice (25 + 20 + 24), tensor
lowering (25), scale (23), CLI/tape (21), FASTA (86), off-lattice
PDB (108), tensor form (91), silicon graph (37), second structure
(94), encrypted MD (51), i64 tensor rung (90), second-structure rev
kernel (90), pipeline+tape (45), annealed folder (28), FF training
(29), fork-replay (29), blind trajectory (18).

---

## Repository layout

```
src/          reversible models (Coyote): lattice, annealed folder,
              fork-replay, blind MD, FF training, membrane, polymer,
              tensor cipher, Trp-cage, off-lattice, tensor forms
tools/        Coyote generators/importers/exporters/tapes; Rust HWX
              graph builder (ane_build, on published mil_infer);
              tape_tools (manitou/eidolon/flight_tape/touchstone/kola)
examples/     FASTA + PDB inputs, normalized inputs, tensor data
models/       packed I64 safetensors + HWX graphs for direct ANE execution
certs/        proof-carrying certificates (+ encrypted garblings)
tapes/        offline-verifiable trajectory tapes
netlists/     small gate netlists (large ones regenerate via make emit*)
manifests/    manitou SHA-256 manifests (models/hwx committed)
demo/         showcase videos (3D fold render, live terminal take)
tests/        fail-closed proof harnesses (prove*.sh)
bin/          the anastasis CLI driver
docs/         structures, figures, phase records
MEGA_PLAN.md  phase programme record (P0–P10)
MEGAPLAN.md   architecture, physics, metrics, full design record
```

## Requirements

- `coyote-apple` engine binary (Coyote language + reversible
  profile): via `COYOTE=/path/to/coyote-apple` or on `PATH`.
- macOS with a Neural Engine for the direct-ANE harness (prove12/13,
  gainstep); everything else runs anywhere the engine runs. (No
  CoreML anywhere.)
- For the graph builder and tape tools only: Rust (`cargo`).
  `mil_infer` is fetched from crates.io — no mil_spec checkout
  required.

No network access (beyond crates.io fetches for published Rust
dependencies), no Python, no external runtime dependencies.

## Honest limits

- Shipped force fields are harmonic elastic networks / HP lattices:
  native-derived restraints for off-lattice MD, no solvent,
  electrostatics, or Lennard-Jones terms. Predictive folding/binding
  is future work — `ff_train`'s learned-gain loop is the path.
- Tensor evaluation is exact inside |v| ≤ 2²⁴ (fail-closed guards);
  gate lowering itself is exact 64-bit.
- Full-trajectory garbling at 138M gates exceeds this machine's RAM
  (measured); the blind claim is compositional (gate-proven traj16 +
  garbled traj4/step) and stated as such wherever it appears.
- `ff_train`'s dynamics kernel multiplies by variable gains:
  revcheck-exact, gate-unsupported today (reported honestly by
  `rev_emit`); its optimizer step lowers and garbles.
- Finite differences are truncation-dominated in integer dynamics;
  adjoint verification rests on the analytic micro-test, directional
  sign checks, and observed convergence.

---

*ANASTASIS — "The code is the claim. The tape is the proof."*
Full design record: `MEGAPLAN.md`. Phase programme: `MEGA_PLAN.md`.
Engine: `github.com/savageAZfck/coyote-apple` · Silicon toolchain:
`github.com/savageAZfck/mil_spec` (crates.io: `mil_infer` et al.)
