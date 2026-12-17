# ANASTASIS

**Exact-reversible molecular dynamics for Apple silicon.**

Structure predictors tell you where a protein folds. ANASTASIS is the
complementary half: it *moves* the structure — folds it blind from sequence,
samples it, refines it, trains its force field, evaluates trajectories
without revealing them — in exact integer arithmetic where every step is a
compiler-derived bijection. Run 150,000 steps forward, run the derived
inverse, and you're back at the starting conformation bit-for-bit
(`revcheck` max|Δ| = 0.000000). No checkpoints. No stored trajectory.
No floating point in any reversible kernel.

The production engine's force field contains **zero native-derived terms** —
universal C-α bonds, residue-identity local rests, sequence-window
secondary-structure rests, an excluded-volume core, a soft inner wall, and a
bounded contact attraction (Ding–Buldyrev–Dokholyan motif weights on the
Eisenberg scale; Miyazawa–Jernigan matrices embedded from AAindex3 with
verified provenance for blind selection scoring). It folds Trp-cage (1L2Y)
blind from an extended chain to **2.258 Å Kabsch / contact F1 0.676**, and
the deposited model ranks below **all 210 decoys** tested.

```console
$ ./bin/anastasis version
anastasis 0.18.0
tape format anastasis-tape/1
engine /path/to/coyote-apple/target/release/coyote-apple
```

---

## Quickstart

Needs the `coyote-apple` engine binary. Point `COYOTE` at it or put it on
`PATH`:

```console
$ export COYOTE=$HOME/coyote-apple/target/release/coyote-apple
$ ./bin/anastasis demo            # fold, unfold, certify, verify — timed
$ ./bin/anastasis doctor          # engine + every certificate + every tape
$ make prove_prod                 # production fold verified end to end (21 checks)
$ make prove_prereg               # blind-validation harness (39 checks)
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

Generate an engine for any PDB (forces read sequence only; native
coordinates are scoring targets only) or from FASTA alone (zero native
coordinates in the generated program at all):

```console
$ rustc -O tools/gen_prod.rs -o /tmp/gen_prod
$ /tmp/gen_prod examples/pdb/1L2Y.pdb 123551817 > my_engine.cy
$ /tmp/gen_prod examples/fasta/1UAO.fasta 123551817 > blind_engine.cy
```

Everything deterministic: same inputs regenerate every model and artifact
byte-for-byte; harnesses check it. Pure Coyote + Rust — no Python in the
simulation trees (three `demo/*.py` video renderers aside), no external
scientific libraries.

---

## What it does

**Fold, refine, sample — exactly reversible.** `prod_md` runs three
protocols per engine, each rewinding bit-exactly through its Andersen
thermostat tape: blind fold from an extended chain (150k steps, σ 7000→0),
refinement from a perturbed decoy, and a native-start ensemble with
KE-temperature and RMSF instrumentation. Gate-exact kernels (lattice
folders, elastic MD, tensor kernels) lower to NOT/CNOT/Toffoli netlists
with **zero garbage bits**; host kernels are revcheck-proven bijections
with gate lowering honestly reported where unsupported.

**Train and unlearn.** Force-field gains train by reverse-time adjoint
(states recomputed via `uncall`, constant memory) — and the whole training
episode unlearns to bit-identical birth gains. Exact unlearning by
inversion, not retraining.

**Evaluate blind.** Trajectories garble end-to-end (Yao): labels-only
forward evaluation, inverse-label recovery in ciphertext space,
exhaustive wrong-key probing (467M probes across shipped garblings, 0
collisions). The evaluator never sees plaintext in either direction.

**Run on silicon.** The same step executes as scalar kernel, packed
tensors, direct Apple Neural Engine graphs (HWX/e5rt, no CoreML, batch-256
bit-exact, weights mutable at runtime with checksum proof), i64 tensor rev
kernels, and garbled circuits — cross-verified bit-for-bit.

**Price the physics.** Every emitted netlist carries its thermodynamics:
garbage bits, Landauer floor at 300 K (0 J on the shipped corpus), and
adiabatic power-clock recovery simulation (up to ~15.7× at 1 µs on shipped
circuits).

**Prove provenance.** Tapes bind program + certificate + parameters + a
SHA-256 over the trajectory; certificates re-derive offline; manifests,
signed divergence, attestations, and mutual witnessing ship in
`tools/tape_tools`.

---

## Measured results

Production fold (1L2Y, 20-seed ensemble, selection = top-5 energy →
max MIYS960102 contact score):

| quantity | measured |
|---|---|
| shipped fold | **2.258 Å** Kabsch, F1 0.676 (P 0.610 / R 0.758), R_g 6.79 Å vs 7.00 native |
| basin hit rate (≤3.05 Å) | 5/20 (pure energy ranking picks 2.906 Å) |
| ground-state floor (σ=0 quench of deposited) | 2.43 Å — coarse-grained resolution limit |
| refinement (1.28 Å decoy → ground state) | 2.48 Å (basin attracts) |
| decoy discrimination | native ranks **0/210**; Pearson(E, RMSD) 0.916 |

Blind validation on three unseen targets (hash-locked protocol frozen
before fetching them; selection blind, scoring held-out):

| target | pick Kabsch | F1 | basin hits (≤3.5 Å) | floor | decoy rank |
|---|---|---|---|---|---|
| chignolin 1UAO (10aa) | **2.803 Å** | 0.476 | 13/20 | 1.374 Å | 0/210 |
| BBA5 1T8J (22aa CA)* | 5.626 Å | 0.540 | 0/20 | 3.436 Å | 0/210 |
| villin HP36 1VII (36aa) | 5.850 Å | 0.457 | 0/20 | 4.463 Å | 0/210 |

\*1T8J's deposited trace lacks the D-Pro Cα (6.33 Å gap) — recorded as a
data deviation. Verdict, pre-declared criteria: **not supported** at
≥2/3 targets. Discrimination held everywhere (0/210); floor and hit-rate
degrade with chain length — the documented scaling frontier. Full record:
`docs/BLIND_VALIDATION.md`, `manifests/prereg_p12.json`,
`tests/prove_prereg.sh`. Post-lock roadmap extensions to `tools/ff.rs` and
`tools/gen_prod.rs` are additive only; the manifest preserves the original
lock-112d9dc hashes and the harness re-proves byte-identical regeneration of
all three P12 engines and every measured pin.

Capability estate (each pinned by a fail-closed harness):

| capability | measured |
|---|---|
| annealed 3D lattice folder | 2M steps, E = −13, rewind-to-best in-program · 4,664 gates |
| counterfactual fork-replay | branch divergence 16/20 bonds, both rewound to fork exactly |
| reversible FF training | loss 7,676,548 → 2,452; episode unlearned bit-exact |
| blind trajectories | 138,444,416-gate composition, 0 garbage; 373,933,376 probes, 0 collisions |
| off-lattice MD (real PDB) | energy 7,675 → 5,564; rewound PDB ≡ input · 20,768,432 gates |
| tensor ≡ scalar ≡ ANE ≡ garbled | bit-identical across all four executions |
| scale | 3×10¹¹ xors in 6.1 s fwd / 6.7 s inv, 4 MB state (float control: 6.3×10⁻¹³ residual; here 0) |
| reversible docking + blind screening | 3-atom pocket + 3-atom ligand, 8 pose DOFs; E 5,966,852 → 4,256,632 (−1,710,220); recovered bit-exact; 1,247,461 gates, 0 garbage; enc_rev 13,448,832 labels, 0 collisions; DP budget + release held |
| spatial hash + mesh shards | 100,001 atoms, 505,070 hash pairs vs 5,000,050,000 brute ops; 6,664,361 probes; 0 mismatches on 12 sampled atoms; two meshnodes bit-identical, boundary sensitivity 1; mutual witness + signed manifest verified / tamper rejected |
| ANE on-chip FF training + revtrain | 8 HWX/e5rt steps, loss 0.17579049 → 0.00615733 (ratio 0.035027); constant 4,194,304 B live state; restore checksum cf94905e570f7ed5 == birth, trained checksum cd2ab658a5c4ef99; revtrain 16 steps recovered bit-exact, 0 garbage bits, 8,668 gates |
| reversible integer MHD + UDP hook | 8-cell 3D lattice, 56 lanes; revcheck Δ0 on step + apply_coil; recovered 1, control sensitivity 1, 4,194,304 B live state; 301,816 gates step / 13,706 apply_coil, 0 garbage; adiabatic recovery 11.867742960944547× / 4.7280083237221096×; SYNAPSE UDP 148 B frame, token 0x53594E41, ring cap 64 (72 accepted, 8 evicted), hostile frames rejected |
| Verilog export + energy certificates | hp3d apply 4,664 gates: Verilog sim ≡ VM on 8/8 vectors; MHD step 301,816 gates: Verilog sim ≡ VM ≡ HWX ANE on all 56 lanes; certificates certify 15.68465360583594× (hp3d, saves 8.685766e-12 J) and 11.867742960944547× (MHD, saves 5.084972e-10 J) |

---

## How it works

Three strata, one guarantee — and the boundary is printed, not smoothed:

1. **Gate-exact kernels** (add/subtract/xor/shift only) lower to
   NOT/CNOT/Toffoli netlists, zero garbage, verified by simulating the
   reversed gate list. Harnesses scan kernels for `*`, `/`, `sqrt`, float,
   clamp tokens.
2. **Host reversible kernels** (`prod_md`, training dynamics) use variable
   products/divisions: exact bijections in the evaluator (`revcheck` Δ0,
   tape-exact stochastic rewind), gate lowering reported unsupported by
   `rev_emit` and pinned as such.
3. **Tensor / silicon / encrypted executions** of the same steps, exact by
   construction (fp16 chunk-splitting below the exact-integer ceiling,
   i64 recombination; label-space inverses for garbled circuits).

Force field, engine, and reference lab share one source of truth
(`tools/ff.rs`): the emitter (`tools/gen_prod.rs`), the native-precision
laboratory (`tools/efield.rs` — energies, relaxation, folds, replica
exchange, basin/decoy/MJ analysis), and the scorer (`tools/score.rs` —
Kabsch, R_g, contact F1) cannot drift apart. That cross-check is what
caught the two real bugs in development (a force term present in energy
but missing in the kick; a contact veto suppressing the motif bonuses) —
both recorded in `docs/BLIND_VALIDATION.md`'s companion record and pinned
by digests in the harnesses.

---

## CLI

```
anastasis import <fasta> --out <model.cy>          FASTA → reversible model
anastasis import-pdb <file.pdb> --out <model.cy>   PDB → off-lattice MD model
anastasis gen11|gen13                              tensor models + safetensors
anastasis gen12                                    tensor step → HWX ANE graphs
anastasis enc14                                    garble both tensor steps
anastasis gen15|gen16|gen18                        i64 tensor rev kernels
anastasis tensorize <input> <stem>                 full tensor pipeline, one pass
anastasis export [--pdb out]                       folded + rewound PDBs
anastasis export-offlattice --pdb <out.pdb>        folded + rewound off-lattice PDB
anastasis seal-host [trp|offlattice|tensor_rev]    bind a host tape
anastasis tape | verify [tape]                     regenerate / re-derive tapes
anastasis demo | doctor | version                  end-to-end demo / full check / versions
```

Engine verbs: `run revcheck rev_emit revtrain therm adiabatic enc_rev
certify referee flow dp sessions model xlate lineage caps conform shardize
oracle fleet serve ranknode ask meshnode pccnode peernode fmt pkg lsp`.
`tools/tape_tools`: `manifest verify-manifest fork-sign bundle
verify-bundle sign-cert witness`.

## Verification

Twenty-eight fail-closed harnesses (~1,285 checks incl. production,
blind-validation and roadmap suites). Any failure exits non-zero.

```console
$ make prove_prod     # shipped fold: pins, rewinds, revcheck Δ0 — 21 checks
$ make prove_prereg   # hash lock + blind-validation pins — 39 checks
$ make prove3d_anneal # 2M-step annealed folder, rewind-to-best
$ make prove_ff       # reversible training, unlearned exact
$ make prove_fork     # counterfactual fork-replay, signed divergence
$ make prove_blind    # garbled traj4 live + traj16 gate proof
$ make prove10        # PDB → off-lattice MD, exact rewind
$ make prove12        # direct-ANE HWX ≡ reference, batch-256
$ make prove14        # garbled circuits: faithful, inverse, wrong-key
$ make prove_docking  # reversible receptor-ligand docking + DP release — 59 checks
$ make prove_scale_mesh # spatial hash + two meshnodes + signed manifest — 66 checks
$ make prove_ane_revtrain # on-chip ANE training + revtrain unlearning — 41 checks
$ make prove_mhd      # reversible MHD + SYNAPSE UDP + ANE — 71 checks
$ make prove_verilog  # synthesizable Verilog parity + energy certs — 58 checks
$ make tape_verify    # manitou drift check on models/hwx
$ make all            # the whole estate (garbling dominates runtime)
```

Design record: `MEGAPLAN.md`. Structures/certificates: `docs/`, `certs/`.

## Repository layout

```
src/          reversible Coyote models: production MD, lattice + annealed
              folders, fork-replay, blind MD, FF training, membrane,
              polymer, tensor cipher, Trp-cage, off-lattice + tensor forms
examples/     PDB/FASTA inputs (1L2Y, 1L2Y_12, blind targets), tensor data
examples/p12/ selected engines + completed 1VII run log (hash-pinned)
tools/        generators/importers/exporters; ff.rs (force field + MJ96
              matrices), gen_prod.rs, efield.rs, score.rs, gen_spatial.rs,
              gen_fftrain.rs, gen_mhd.rs, mhd_udp.rs; ane_build (Rust,
              mil_infer); verilog_tools (emit/sim/cert); tape_tools provenance binary
models/       I64 safetensors + HWX graphs for direct ANE execution
certs/ tapes/ netlists/ manifests/   certificates, tapes, netlists, digests
tests/        28 fail-closed harnesses (prove*.sh)
bin/          anastasis CLI driver
docs/         structures, figures, records (incl. validation registration)
demo/         showcase videos + renderers
```

## Requirements

- `coyote-apple` engine binary: `COYOTE=/path/to/coyote-apple` or on `PATH`.
- macOS + Neural Engine for the direct-ANE harnesses; everything else runs
  anywhere the engine runs. No CoreML anywhere.
- Rust (`cargo`) for the graph builder and tape tools only; `mil_infer`
  from crates.io — no private checkout required.

No network beyond crates.io fetches for published deps. No Python in
simulation/generator/harness trees. No external runtime dependencies.

## Honest limits

- **Resolution floor 2.43 Å** on the production target (ground-state
  quench). 2.258 Å is topologically correct C-α, not sub-2 Å. Measured
  floor levers (local-rest and bond-rest tightening, MJ depth in-force)
  each traded sampling hit-rate for floor and were rejected on ensemble
  evidence; MJ96 is embedded with verified provenance and used where it
  measurably helps — selection.
- **Generality is bounded.** Blind validation (above) passes at 10
  residues, fails at 22–36: floor and hit-rate degrade with chain length.
  The pinned ensemble is 1L2Y; the generator is general over PDB/FASTA
  inputs (measured end-to-end on a second structure).
- **Selection is statistical.** Energy correlates weakly with
  distance-to-ground (Pearson 0.33); protocol-v2 selection (energy
  shortlist + MJ102 score) measurably improves the pick — a filter, not
  a uniqueness proof.
- **Gate-lowering boundary.** Host kernels with variable
  products/divisions are revcheck-exact but gate-unsupported today —
  reported by `rev_emit`, pinned in harnesses.
- **Blind garbling is compositional.** Gate-proven 138M-gate composition
  plus garbled prefixes at feasible sizes; full-trajectory garbling
  exceeds 16 GB RAM (measured).
- **No solvent, no side chains.** C-α coarse-graining throughout;
  off-lattice elastic models use native-derived restraints by
  construction (distinct stratum from the sequence-derived production
  field). RMSF-vs-B-factor correlation needs measured B-factors
  (1L2Y's are zeroed; helper overflow bug fixed and unit-verified).

## License

Source-available proprietary — see `LICENSE`. Personal, educational,
research, and security-review use granted; commercial use requires a
license from the owner (Adam Clark). The public Coyote language
(`github.com/savageAZfck/coyote`) is MIT, distributed separately. Engine:
`github.com/savageAZfck/coyote-apple`; silicon graphs build on published
`mil_infer` crates.

---

*ANASTASIS — "The code is the claim. The tape is the proof."*
