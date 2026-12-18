# ANASTASIS

**Run molecular simulation backward, and prove every bit of the energy.**

Structure predictors tell you where a protein folds. ANASTASIS is the other
half: it **moves** the structure — folds it blind from sequence, refines it,
docks ligands, samples it, trains its force field, screens without revealing
the pose, and proves the result — using exact integer programs whose inverse
is derived by the compiler.

Run 150,000 steps forward. Run the derived inverse. Return to the starting
state **bit-for-bit** (`revcheck` max|Δ| = 0.000000). No checkpoints. No saved
trajectory. No floating point in any reversible kernel.

The production force field has **zero native-derived terms**: universal C-α
bonds, residue-identity local rests, sequence-window secondary-structure rests,
an excluded-volume core, a soft inner wall, and a bounded contact attraction
using Ding–Buldyrev–Dokholyan motif weights on the Eisenberg scale, with
Miyazawa–Jernigan matrices embedded from AAindex3 for blind selection scoring.
It folds Trp-cage (1L2Y) blind from an extended chain to **2.258 Å Kabsch /
contact F1 0.676**. The deposited model ranks below **all 210 decoys** tested.

```console
$ ./bin/anastasis version
anastasis 0.18.0
tape format anastasis-tape/1
engine /path/to/coyote-apple/target/release/coyote-apple
```

---

## What it does

| pillar | what it proves |
|---|---|
| **Fold and unfold** | `prod_md` folds blind, refines, and runs an ensemble. Every protocol rewinds bit-exactly through its Andersen thermostat tape. |
| **Train and unlearn** | Force-field gains train by reverse-time adjoint with constant memory. The training episode unlearns to bit-identical birth gains by inversion, not retraining. |
| **Dock and screen** | Reversible receptor–ligand docking on an 8-DOF pose space. Blind garbled evaluation plus a differential-privacy budget and release proof. |
| **Scale and shard** | Spatial-hash neighbor search turns 5-billion brute-force pair checks into 505,070 hashed pairs. Two mesh shards run the same reversible steps and exchange signed witnesses. |
| **Run on silicon** | Scalar kernel, packed tensors, direct Apple Neural Engine graphs (HWX/e5rt, no CoreML, batch-256 bit-exact), on-chip ANE force-field training, i64 tensor kernels, and garbled circuits agree bit-for-bit. |
| **Price the physics** | Every netlist carries its thermodynamics: garbage bits, Landauer floor at 300 K, and adiabatic power-clock recovery. Structural Verilog compares bit-exact with the VM and ANE. |
| **Prove provenance** | Tapes bind program, certificate, parameters, and a SHA-256 over the trajectory. Certificates re-derive offline. Manifests, signed divergence, attestations, and mutual witnessing ship in `tools/tape_tools`. |

### Roadmap capabilities

**Reversible docking and blind screening.** `src/dock.cy` places a 3-atom
ligand in a 3-atom pocket with 8 pose DOFs. The run lowers energy from
5,966,852 to 4,256,632 and rewinds bit-exact. `enc_rev` garbles the step with
13,448,832 labels and 0 collisions. A differential-privacy budget is checked
before the release succeeds.

**Spatial hash and mesh shards.** `src/spatial_hash.cy` hashes 100,001 atoms
into 505,070 candidate pairs and probes 6,664,361 neighbors, with 0 mismatches
on 12 sampled atoms. `src/mesh_shard.cy` runs the same step on two shards;
their states are identical, boundary sensitivity is 1, and a signed manifest
verifies the mutual witness while rejecting a tampered copy.

**On-chip ANE training and `revtrain`.** `tools/ane_build train` runs an
8-step HWX/e5rt response-matrix update with a constant 4,194,304 B live state.
Loss drops from 0.17579049 to 0.00615733. A checksum restore returns the
birth state exactly, and a 16-step `revtrain` episode recovers bit-exact with
0 garbage bits.

**Reversible integer MHD and UDP hook.** `src/mhd_rev.cy` runs an 8-cell 3D
MHD lattice with 56 lanes using frozen integer Laplacian and rotation
matrices. Both `step` and `apply_coil` pass `revcheck` with Δ0, sensitivity 1,
and a 4 MiB live state. `tools/mhd_udp.rs` mirrors the state over a 148-byte
SYNAPSE UDP frame (`0x53594E41`) with a 64-entry ring, evicting 8 of 72
accepted frames and rejecting hostile frames.

**Verilog export and energy certificates.** `tools/verilog_tools` emits
structural Verilog with one `assign` per gate, runs a bit-level simulator,
and merges netlist erasure and adiabatic data into an energy certificate.
hp3d `apply` has 4,664 gates and matches the VM on 8/8 vectors. MHD `step`
has 301,816 gates and matches both the VM and HWX ANE on all 56 lanes.

---

## Quickstart

Needs the `coyote-apple` engine binary. Point `COYOTE` at it or put it on
`PATH`:

```console
$ export COYOTE=$HOME/coyote-apple/target/release/coyote-apple
$ ./bin/anastasis demo            # fold, unfold, certify, verify — timed
$ ./bin/anastasis doctor          # engine + every certificate + every tape
$ make prove_prod                 # production fold verified end to end — 21 checks
$ make prove_prereg               # blind-validation harness — 39 checks
$ make prove_docking              # reversible docking + DP release — 59 checks
$ make prove_scale_mesh           # spatial hash + two meshnodes — 66 checks
$ make prove_ane_revtrain         # on-chip ANE training + revtrain — 41 checks
$ make prove_mhd                  # reversible MHD + UDP + ANE — 71 checks
$ make prove_verilog              # Verilog parity + energy certs — 58 checks
```

Reproduce the shipped fold:

```console
$ rustc -O tools/score.rs -o /tmp/score
$ $COYOTE run src/prod_md.cy > run.log 2>&1
$ grep -E "^fold_energy|^rmsd_blind_cen" run.log
fold_energy 28444
rmsd_blind_cen 3928
$ /tmp/score examples/pdb/1L2Y.pdb run.log FOLD | grep -E "^(kabsch_rmsd|contact_precision_milli|contact_recall_milli|contact_f1_milli) "
kabsch_rmsd_milli 2258
kabsch_rmsd 2.258
contact_precision_milli 610
contact_recall_milli 758
contact_f1_milli 676
```

Generate an engine for any PDB (forces read sequence only; native coordinates
are scoring targets only) or from FASTA alone (zero native coordinates in the
generated program at all):

```console
$ rustc -O tools/gen_prod.rs -o /tmp/gen_prod
$ /tmp/gen_prod examples/pdb/1L2Y.pdb 123551817 > my_engine.cy
$ /tmp/gen_prod examples/fasta/1UAO.fasta 123551817 > blind_engine.cy
```

Everything is deterministic: the same inputs regenerate every model and
artifact byte-for-byte, and the harnesses check it. Pure Coyote + Rust — no
Python in simulation trees, no external scientific libraries.

---

## Measured results

### Production fold

1L2Y, 20-seed ensemble, selection = top-5 energy → max MIYS960102 contact
score:

| quantity | measured |
|---|---|
| shipped fold | **2.258 Å** Kabsch, F1 0.676 (P 0.610 / R 0.758), R_g 6.79 Å vs 7.00 native |
| basin hit rate (≤3.05 Å) | 5/20 (pure energy ranking picks 2.906 Å) |
| ground-state floor (σ=0 quench of deposited) | 2.43 Å — coarse-grained resolution limit |
| refinement (1.28 Å decoy → ground state) | 2.48 Å (basin attracts) |
| decoy discrimination | native ranks **0/210**; Pearson(E, RMSD) 0.916 |

### Blind validation

Three unseen targets, hash-locked protocol frozen before fetching them;
selection was blind and scoring was held out:

| target | pick Kabsch | F1 | basin hits (≤3.5 Å) | floor | decoy rank |
|---|---|---|---|---|---|
| chignolin 1UAO (10aa) | **2.803 Å** | 0.476 | 13/20 | 1.374 Å | 0/210 |
| BBA5 1T8J (22aa CA)* | 5.626 Å | 0.540 | 0/20 | 3.436 Å | 0/210 |
| villin HP36 1VII (36aa) | 5.850 Å | 0.457 | 0/20 | 4.463 Å | 0/210 |

\*1T8J's deposited trace lacks the D-Pro Cα (6.33 Å gap) — recorded as a data
deviation. Verdict against pre-declared criteria: **not supported** at ≥2/3
targets. Discrimination held everywhere (0/210); floor and hit-rate degrade
with chain length — the documented scaling frontier. Full record:
`docs/BLIND_VALIDATION.md`, `manifests/prereg_p12.json`,
`tests/prove_prereg.sh`. Post-lock roadmap extensions to `tools/ff.rs` and
`tools/gen_prod.rs` are additive only; the manifest preserves the original
lock-112d9dc hashes and the harness re-proves byte-identical regeneration of
all three P12 engines and every measured pin.

### Capability estate

Each row is pinned by a fail-closed harness:

| capability | measured |
|---|---|
| annealed 3D lattice folder | 2M steps, E = −13, rewind-to-best in-program · 4,664 gates |
| counterfactual fork-replay | branch divergence 16/20 bonds; both branches rewound to the fork exactly |
| reversible FF training | loss 7,676,548 → 2,452; episode unlearned bit-exact |
| blind trajectories | 138,444,416-gate composition, 0 garbage; 373,933,376 probes, 0 collisions |
| off-lattice MD (real PDB) | energy 7,675 → 5,564; rewound PDB ≡ input · 20,768,432 gates |
| tensor ≡ scalar ≡ ANE ≡ garbled | bit-identical across all four executions |
| scale | 3×10¹¹ xors in 6.1 s forward / 6.7 s inverse, 4 MB state (float control: 6.3×10⁻¹³ residual; here 0) |
| reversible docking + blind screening | 3-atom pocket + 3-atom ligand, 8 pose DOFs; E 5,966,852 → 4,256,632 (−1,710,220); recovered bit-exact; 1,247,461 gates, 0 garbage; `enc_rev` 13,448,832 labels, 0 collisions; DP budget + release held |
| spatial hash + mesh shards | 100,001 atoms; 505,070 hashed pairs vs 5,000,050,000 brute ops; 6,664,361 probes; 0 mismatches on 12 sampled atoms; two meshnodes identical, boundary sensitivity 1; mutual witness + signed manifest verified / tamper rejected |
| ANE on-chip FF training + revtrain | 8 HWX/e5rt steps, loss 0.17579049 → 0.00615733 (ratio 0.035027); constant 4,194,304 B live state; restore checksum `cf94905e570f7ed5` == birth, trained checksum `cd2ab658a5c4ef99`; revtrain 16 steps recovered bit-exact, 0 garbage bits, 8,668 gates |
| reversible integer MHD + UDP hook | 8-cell 3D lattice, 56 lanes; `revcheck` Δ0 on `step` + `apply_coil`; recovered 1, control sensitivity 1, 4,194,304 B live state; 301,816 gates `step` / 13,706 `apply_coil`, 0 garbage; adiabatic recovery ≈11.87× / ≈4.73×; SYNAPSE UDP 148 B frame, token `0x53594E41`, ring cap 64 (72 accepted, 8 evicted), hostile frames rejected |
| Verilog export + energy certificates | hp3d `apply` 4,664 gates: Verilog sim ≡ VM on 8/8 vectors; MHD `step` 301,816 gates: Verilog sim ≡ VM ≡ HWX ANE on all 56 lanes; certificates certify 15.68465360583594× (hp3d, saves 8.685766e-12 J) and 11.8677× (MHD, saves 5.084972e-10 J) |

---

## How it works

Three strata, one guarantee — and the boundary is printed, not smoothed:

1. **Gate-exact kernels** (add/subtract/xor/shift only) lower to
   NOT/CNOT/Toffoli netlists with zero garbage, verified by simulating the
   reversed gate list. Harnesses scan kernels for `*`, `/`, `sqrt`, float,
   and clamp tokens.
2. **Host reversible kernels** (`prod_md`, training dynamics) use variable
   products and divisions: exact bijections in the evaluator (`revcheck` Δ0,
   tape-exact stochastic rewind). Gate lowering reports them unsupported by
   `rev_emit`, and the harnesses pin that boundary.
3. **Tensor, silicon, and encrypted executions** of the same steps are exact
   by construction: fp16 chunk-splitting below the exact-integer ceiling with
   i64 recombination, and label-space inverses for garbled circuits.

Force field, engine, and reference lab share one source of truth
(`tools/ff.rs`): the emitter (`tools/gen_prod.rs`), the native-precision
laboratory (`tools/efield.rs` — energies, relaxation, folds, replica
exchange, basin/decoy/MJ analysis), and the scorer (`tools/score.rs` — Kabsch,
R_g, contact F1) cannot drift apart. That cross-check caught two real bugs in
development — a force term present in energy but missing in the kick, and a
contact veto suppressing the motif bonuses — both recorded with the blind
validation record and pinned by digests in the harnesses.

---

## CLI

```console
anastasis import <fasta> --out <model.cy>          FASTA → reversible model
anastasis import-pdb <file.pdb> --out <model.cy>   PDB → off-lattice MD model
anastasis gen11|gen13                              tensor models + safetensors
anastasis gen12                                    tensor step → HWX ANE graphs
anastasis enc14                                    garble both tensor steps
anastasis gen15|gen16|gen18                        i64 tensor rev kernels
anastasis tensorize <input> <stem>                 full tensor pipeline, one pass
anastasis export [--pdb out]                       folded + rewound PDBs
anastasis export-offlattice --pdb <out.pdb>        folded + rewound off-lattice PDB
anastasis dock                                     reversible docking trajectory
anastasis enc_dock                                 garble docking step + DP budget
anastasis seal-host [trp|offlattice|tensor_rev]    bind a host tape
anastasis tape | verify [tape]                     regenerate / re-derive tapes
anastasis demo | doctor | version                  end-to-end demo / full check / versions
```

Engine verbs: `run revcheck rev_emit revtrain therm adiabatic enc_rev certify
referee flow dp sessions model xlate lineage caps conform shardize oracle
fleet serve ranknode ask meshnode pccnode peernode fmt pkg lsp`.

`tools/tape_tools`: `manifest verify-manifest fork-sign bundle verify-bundle
sign-cert witness`. `tools/mhd_udp`: live SYNAPSE UDP state mirror.
`tools/verilog_tools`: `emit`, `sim`, `cert`.

## Verification

Twenty-eight fail-closed harnesses (~1,285 checks including production,
blind-validation, and roadmap suites). Any failure exits non-zero.

```console
$ make prove_prod         # shipped fold: pins, rewinds, revcheck Δ0 — 21 checks
$ make prove_prereg       # hash lock + blind-validation pins — 39 checks
$ make prove3d_anneal     # 2M-step annealed folder, rewind-to-best
$ make prove_ff           # reversible training, unlearned exact
$ make prove_fork         # counterfactual fork-replay, signed divergence
$ make prove_blind        # garbled traj4 live + traj16 gate proof
$ make prove10            # PDB → off-lattice MD, exact rewind — 108 checks
$ make prove12            # direct-ANE HWX ≡ reference, batch-256 — 37 checks
$ make prove14            # garbled circuits: faithful, inverse, wrong-key — 51 checks
$ make prove_docking      # reversible docking + DP release — 59 checks
$ make prove_scale_mesh   # spatial hash + two meshnodes + signed manifest — 66 checks
$ make prove_ane_revtrain # on-chip ANE training + revtrain unlearning — 41 checks
$ make prove_mhd          # reversible MHD + SYNAPSE UDP + ANE — 71 checks
$ make prove_verilog      # synthesizable Verilog parity + energy certs — 58 checks
$ make tape_verify        # manitou drift check on models/hwx
$ make all                # the whole estate (garbling dominates runtime)
```

Design record: `MEGAPLAN.md`. Structures and certificates: `docs/`, `certs/`.

## Repository layout

```text
src/          reversible Coyote models: production MD, lattice + annealed
              folders, fork-replay, blind MD, FF training, docking, spatial
              hash, mesh shard, MHD, membrane, polymer, tensor cipher,
              Trp-cage, off-lattice + tensor forms
examples/     PDB/FASTA inputs (1L2Y, 1L2Y_12, blind targets), tensor/MHD data
examples/p12/ selected engines + completed 1VII run log (hash-pinned)
tools/        generators/importers/exporters; ff.rs (force field + MJ96
              matrices), gen_prod.rs, efield.rs, score.rs, gen_spatial.rs,
              gen_fftrain.rs, gen_mhd.rs, mhd_udp.rs; ane_build (Rust,
              mil_infer); verilog_tools (emit/sim/cert); tape_tools
models/       I64 safetensors + HWX graphs for direct ANE execution
certs/        energy, erasure, docking, and blind-validation certificates
tapes/        provenance tapes and signed manifests
netlists/     emitted gate netlists
manifests/    hash locks and P12 pre-registration
tests/        28 fail-closed harnesses (prove*.sh)
bin/          anastasis CLI driver
docs/         structures, figures, records, validation registration
demo/         showcase videos + renderers
```

## 4K60 proof film

`demo/anastasis_showcase_4k60.mp4` is the 40 s 4K60 cinematic cut (`make demo_hq`): 3840x2160 H.264 High CRF 15, 60 fps, 40 s, AAC 48 kHz stereo procedural soundtrack, CoreText typography, analytically antialiased graphics, and up to 9 worker threads. Chapters: intro, blind protein fold, exact reverse-time rewind, blind docking and screening, gates/silicon/energy, and outro. Font atlases live in `demo/fonts/` and are regenerated with `swift demo/gen_font_atlas.swift demo/fonts` when missing. Rendering needs `rustc` and `ffmpeg` (set `FFMPEG` if it is not auto-detected).

## Requirements

- `coyote-apple` engine binary: `COYOTE=/path/to/coyote-apple` or on `PATH`.
- macOS + Neural Engine for direct-ANE harnesses. Everything else runs
  anywhere the engine runs. No CoreML anywhere.
- Rust (`cargo`) for the graph builder, Verilog tools, and tape tools;
  `mil_infer` from crates.io — no private checkout required.
- No network beyond crates.io fetches for published dependencies. No Python
  in simulation, generator, or harness trees.

## Honest limits

- **Resolution floor 2.43 Å** on the production target (ground-state quench).
  2.258 Å is topologically correct C-α, not sub-2 Å. Measured floor levers
  (local-rest and bond-rest tightening, MJ depth in force) each traded
  sampling hit-rate for floor and were rejected on ensemble evidence. MJ96 is
  embedded with verified provenance and used where it measurably helps —
  selection.
- **Generality is bounded.** Blind validation passes at 10 residues and fails
  at 22–36: floor and hit-rate degrade with chain length. The pinned ensemble
  is 1L2Y; the generator is general over PDB/FASTA inputs, measured end to
  end on a second structure.
- **Selection is statistical.** Energy correlates weakly with
  distance-to-ground (Pearson 0.33). Protocol-v2 selection (energy shortlist +
  MJ102 score) measurably improves the pick — a filter, not a uniqueness
  proof.
- **Gate-lowering boundary.** Host kernels with variable products or divisions
  are `revcheck`-exact but gate-unsupported today. `rev_emit` reports them and
  the harnesses pin that result.
- **Blind garbling is compositional.** Gate-proven 138M-gate composition plus
  garbled prefixes at feasible sizes; full-trajectory garbling exceeds 16 GB
  RAM (measured).
- **No solvent, no side chains.** C-α coarse-graining throughout. Off-lattice
  elastic models use native-derived restraints by construction (a distinct
  stratum from the sequence-derived production field). RMSF-vs-B-factor
  correlation needs measured B-factors; 1L2Y's are zeroed (helper overflow bug
  fixed and unit-verified).
- **Verilog verification is simulation, not silicon.** `verilog_tools` emits
  structural Verilog and checks it with a bit-level Rust simulator. It has not
  been run through an external synthesis or place-and-route tool.

## License

Source-available proprietary — see `LICENSE`. Personal, educational, research,
and security-review use granted; commercial use requires a license from the
owner (Adam Clark). The public Coyote language
(`github.com/savageAZfck/coyote`) is MIT, distributed separately. Engine:
`github.com/savageAZfck/coyote-apple`; silicon graphs build on published
`mil_infer` crates.

---

*ANASTASIS — "The code is the claim. The tape is the proof."*
