# ANASTASIS — Mega-Plan

**Run a molecule backward, and prove every bit of energy.**

Status: Phase 0–9 landed · 2026-12-10
Built with: `coyote-apple` only. No prior model, no prior app.
License: source-available (same terms as `coyote-apple`).

---

## 0. Executive summary

**ANASTASIS is the first molecular simulator whose entire trajectory is a
compiler-derived bijection, lowered to a zero-garbage reversible netlist,
and certified offline.**

Fold a lattice protein. Then run the simulation **backward** and recover the
exact starting conformation, bit-for-bit. Not "approximately reversible" in
the physics sense — *reversible by construction*, because the compiler
derived the inverse of every step and the runtime proved
`inv^N ∘ f^N = id` over the whole trajectory.

Then the toolchain lowers the kernel to `NOT`/`CNOT`/`Toffoli` gates and
issues a certificate:

- the netlist is equivalent to the reference interpreter,
- the netlist produces **zero garbage bits**,
- the Landauer floor is **0 J**,
- a third party can re-derive every claim offline.

Conventional molecular dynamics is time-reversible *in theory* and lossy in
practice: floating point, stochastic thermostats, and stored checkpoints
break the symmetry. ANASTASIS makes reversibility a **compile-time property
of the program**, not a property of the hardware or a hope about the
integrator.

The first result is deliberately small and exact: a 20-residue
hydrophobic-polar (HP) lattice protein, folded by reversible Monte Carlo,
un-folded to the exact initial walk, with a full thermodynamic receipt.
Everything above it — 3D lattices, N-body, coarse-grained MD, encrypted
initial conditions — is the same primitive at larger scale.

---

## 1. The claim

> **The model you ran backward is exactly the model you ran forward.**

Formally, for a trajectory of `N` steps `f` with compiler-derived inverse
`f⁻¹`:

```
f⁻¹^N ∘ f^N = id
```

and for the gate lowering `L(f)`:

```
L(f⁻¹) = reverse(L(f))          (gate list reversal, no extra gates)
garbage_bits(L(f)) = 0
Landauer_floor(L(f)) = 0 J
```

The certificate binds:

1. the source hash,
2. the model root (sequence, seed, step count),
3. the forward trajectory commitment,
4. the recovered initial state,
5. the netlist hash and gate count,
6. the garbage/Landauer accounting,
7. the `revcheck`, `revtrain`, `rev_emit`, `therm` results,
8. an offline re-derivation recipe.

---

## 2. Why this is impossible elsewhere

| Today | ANASTASIS |
|---|---|
| MD is reversible only in exact arithmetic | reversible in the *language*, checked at compile time |
| Floats lose the trajectory | fixed-point integers, exact |
| Checkpoints store the state | the inverse *is* the checkpoint |
| "Thermodynamically reversible" is a paper claim | gate-level netlist + `garbage_bits = 0` |
| Reproducibility means "same seed, same library" | `certify --check` re-derives offline |
| Encrypted computation is a separate stack | the same simulation runs on ciphertext |

No other language can:

- derive the inverse of a simulation from its source,
- prove the inverse over a multi-step trajectory,
- lower it to a reversible gate netlist,
- account for erased bits,
- run the same program in garbled circuits,
- and bind all of it into one offline-verifiable certificate.

That combination is the product.

---

## 3. The physics

### 3.1 The HP lattice model

The hydrophobic-polar model is a standard, published model of protein
folding (Dill, 1985). A chain of `n` residues lives on a lattice.
Each residue is `H` (hydrophobic) or `P` (polar). A conformation is a
self-avoiding walk; the energy is the number of non-bonded `H–H` contacts:

```
E = - Σ_{i<j, j-i>1, dist(i,j)=1} [s_i = H][s_j = H]
```

Lower energy = more compact hydrophobic core. Folding is the search for
low-energy self-avoiding walks.

### 3.2 Reversible Monte Carlo

A move changes one bond direction (a pivot of the tail) and carries a
Metropolis decision bit. Both are packed into one integer `mv`:

```
mv = (delta << 1) | accept
```

The reversible kernel is one XOR:

```
apply(pos, mv) = pos ^ (accept ? delta : 0)
```

`apply` is an involution: `apply(apply(pos, mv), mv) = pos`. The decision
lives in the *context*, so the trajectory — decisions included — is a
bijection. The Metropolis filter runs outside the kernel and writes its
verdict into `mv`. This is the key move: **randomness is recorded, not
consumed**.

### 3.3 Why fixed-point

Floats are not invertible: `x + y - y ≠ x` in general. ANASTASIS uses
exact integers everywhere in the reversible core. The current phase uses
integer lattice coordinates and integer energies; later phases use Q-format
fixed point for continuous dynamics.

---

## 4. The product

A CLI + certificate format + verifier.

```
anastasis fold    <model.cy> --seed 1 --steps 200000
anastasis unfold  <model.cy> --tape run.tape
anastasis prove   <model.cy> -o run.cert.json
anastasis verify  run.cert.json            # offline, no trust
anastasis emit    <model.cy> -o run.net.json
```

The customer is anyone who must defend a simulation:

- computational chemistry / structural biology,
- reversible and adiabatic computing research,
- AI safety (exact unlearning is the same primitive),
- regulated simulation (finance, materials, climate),
- anyone who has to answer "can you reproduce this exactly?"

---

## 5. Architecture

```
┌──────────────────────────────────────────────────────────────┐
│  model.cy          sequence · seed · step count · kernel      │
├──────────────────────────────────────────────────────────────┤
│  coyote-apple                                                │
│   rev host fn      compiler-derived inverse                   │
│   revcheck         inv∘f = id on the kernel                   │
│   revtrain         inv^N ∘ f^N = id on the trajectory         │
│   rev_emit         NOT/CNOT/Toffoli netlist                   │
│   therm            garbage bits · Landauer floor              │
│   enc_rev          the same run on ciphertext                 │
│   certify          one certificate · offline re-derivation    │
├──────────────────────────────────────────────────────────────┤
│  anastasis         CLI · tape format · verifier · renderer    │
└──────────────────────────────────────────────────────────────┘
```

---

## 6. The proof stack

Every phase must pass all of:

| Verb | Claim |
|---|---|
| `check` | the program typechecks |
| `run --cpu` | the model executes deterministically |
| `revcheck` | `inv ∘ f = id` on every reversible kernel |
| `revtrain` | `inv^N ∘ f^N = id` over the whole trajectory |
| `rev_emit` | the kernel lowers to a reversible gate netlist |
| `therm` | `garbage_bits = 0`, Landauer floor `0 J` |
| `xlate` | the netlist refines the interpreter on boundary vectors |
| `certify` | all claims hold |
| `certify --check` | the certificate re-derives offline |

A phase is not "done" until all nine pass on the phase's model.

---

## 7. Mega-plan phases

Timeline assumes one engineer. Every phase ends with a demo, a certificate,
and a tagged release.

### Phase 0 — Foundations (landed)

- Repo, license, README, this plan.
- Pinned `coyote-apple` commit.
- `tests/prove.sh` fail-closed proof harness.
- Precision and thermodynamics docs.
- The fail-closed proof harness, run locally with `make prove`.

**Accept:** a fresh clone runs the harness and fails on a tampered byte.

### Phase 1 — 2D HP lattice protein (landed)

- 20-residue HP sequence, reversible Monte Carlo.
- Exact un-fold: recover the initial walk bit-for-bit.
- `revcheck`, `revtrain`, `rev_emit`, `therm`, `certify` all pass.
- Committed certificate and netlist.

**Accept:** `inv^N ∘ f^N = id` over 200,000 steps; `garbage_bits = 0`;
`certify --check` passes offline.

### Phase 2 — 3D HP lattice (landed)

- 3D self-avoiding walk, 6 directions per bond, Manhattan-1 contacts.
- 21 residues packed into one `i64` (60 bits), same XOR kernel.
- 300,000-step reversible Monte Carlo, exact un-fold.
- 3D isometric renderer (depth-shaded SVG + ASCII).
- Certificate and netlist committed.

**Accept:** the initial 3D walk is recovered bit-exactly; 4,664 gates,
0 garbage bits, 0 J; `certify --check` passes offline.

### Phase 3 — Encrypted simulation (landed)

- The same kernel evaluated on 128-bit labels via `enc_rev`.
- 1,026 wires, 4,664 gates, 50,936 table entries, 128 labels.
- Forward decodes to the plaintext result; the backward tables recover
  every input label.
- Wrong-key probes: 50,936. Collisions: 0.
- Claims committed for the 2D and 3D models.

**Accept:** `faithful=true`, `inverse_labels=true`, `collisions=0`; the
simulator never sees the plaintext conformation. ✅

### Phase 4 — Reversible N-body (landed)

- 3×3 mass-spring membrane, 9 bodies, open boundaries.
- Velocity Verlet in exact fixed point: half kick · drift · half kick.
- Graph-Laplacian force law in add/sub/shift only.
- 10,000 steps forward, 10,000 steps backward, exact recovery.
- 3,946,682-gate netlist, 0 garbage bits, 0 J.
- Two-panel membrane renderer (initial vs final).

**Accept:** bit-exact recovery of the membrane over 10,000 steps; netlist
zero-garbage. ✅

### Phase 5 — Coarse-grained MD (landed)

- 16-bead bead-spring polymer in 3D, open boundaries.
- Harmonic bonds, fourth-difference bending stiffness, harmonic trap.
- Velocity Verlet in exact Q-format fixed point: half kick · drift · half kick.
- 10,000 steps forward, 10,000 backward, all 96 fields recovered exactly.
- 26,541,792-gate netlist, 0 garbage bits, 0 J.
- `src/chain.cy` is emitted by `tools/gen_chain.cy`, a Coyote generator.
- Two-panel 3D projection: initial chain vs final chain.

**Accept:** bit-exact recovery of the polymer over 10,000 steps; netlist
zero-garbage. ✅

### Phase 6 — The tensor rung (landed)

- ✅ Tensor-stratum `rev fn` gate lowering in `coyote-apple`
  (`rev_emit --tensor`): one `CNOT` column per lane per `v ^= F(ctx)`,
  0 ancillas, 0 garbage.
- ✅ Vectorised residues: 64 lanes per program.
- ✅ Recompute-from-inverse training tape (no stored activations).

**Accept:** a tensor `rev fn` lowers to gates with `garbage_bits = 0`;
`revtrain` proves a 10,000-step tensor chain; the inverse recomputes the
activations.

**Landed:** `src/cipher.cy` — three xor-coupling layers over 64 lanes,
20,480 `CNOT` and zero `Toffoli`, garbage 0, Landauer 0 J. `revtrain
--steps 10000` recovers all three chains bit-exactly. `rev_emit --tensor`
proves each netlist against the reference evaluator *and* that the
reversed gate list restores every wire. `tests/prove6.sh`, certificate
`certs/cipher.cert.json`, figure `docs/tensor.svg`.

### Phase 7 — Scale and performance (landed)

- ✅ GPU forward pass (`revscale --gpu`, Metal compute, one thread per
  lane); CPU inverse.
- ✅ Parallel independent tapes (`--tapes`) and lane-split threads
  (`--threads`).
- ✅ Streaming certificates for long runs (`--stream`, one SHA-256 over
  the whole trajectory).
- ✅ Benchmark against a float MD baseline: memory, time, exactness
  (`--baseline`, velocity Verlet f64).

**Accept:** 10⁶ residues × 10⁵ steps with bounded memory; inverse within
2× forward time. ✅

**Landed:** `revscale` consumes the exact CNOT schedule `rev_emit
--tensor` emits, re-expands it at the model width, and rejects any gate
that differs. 10⁶ lanes × 10⁵ steps: 3 × 10¹¹ element-xors, 4 MB live
state against a 400 GB naive tape, forward 6.1 s / inverse 6.7 s on eight
threads (ratio 1.09×), 2 × 10¹⁰ element-xors/s. Metal forward runs 2.8 s
and is checked bit-for-bit against the CPU before the inverse. The float
baseline leaves a `6.3 × 10⁻¹³` residual; the reversible run leaves zero.
`tests/prove7.sh`, figure `docs/scale.svg`.

### Phase 8 — Product surface (landed)

- ✅ `anastasis` CLI: `tape`, `verify`, `demo`, `doctor`, `version`.
- ✅ Tape format (`anastasis-tape/1`) with a Coyote-native writer
  (`tools/tape.cy`) and an offline verifier that re-hashes the program
  and certificate, re-checks every claim, and replays the trajectory.
- ✅ Reproducible demo: fold, unfold, certify, tape, verify, render in
  5 min 15 s (`anastasis demo`).
- ✅ Paper draft (`docs/ANASTASIS.md`) and tape specification
  (`docs/TAPE.md`).

**Accept:** a new user reproduces the Phase 1 certificate offline from the
README alone. ✅

**Landed:** `bin/anastasis`, `tapes/cipher.tape`, `tests/prove8.sh`
(21 checks: byte-identical tape regeneration, verifier acceptance, three
tamper rejections, doctor, demo under 10 minutes).

---

### Phase 9 — Real proteins (landed)

- ✅ FASTA ingestion in pure Coyote (`tools/import_fasta.cy`): headers,
  multi-line sequences, CRLF, case folding, and the full 20-letter IUPAC
  alphabet. Anything else — a gap, a stop, a digit, an empty file — is
  rejected fail-closed with a non-zero exit.
- ✅ HP mapping (A V I L M F Y W → hydrophobic; the rest → polar) and a
  printed length, residue composition, and HP bitmask.
- ✅ Parameterized reversible 3D model emitter, built on the packed
  3-bit-per-bond primitive from `src/hp3d.cy`, generalized to **21 bonds
  per i64 word** so any length fits. Trp-cage (20 residues, 1 word) is
  committed as `src/trp_cage.cy`; amyloid-β 1-42 (42 residues, 2 words)
  exercises the multi-word path.
- ✅ PDB export (`tools/export_pdb.cy`): decodes the walk to C-alpha
  coordinates at 3.8 Å spacing, writes `HEADER`, `REMARK` records bound
  to the certificate SHA-256, `ATOM` lines with real residue names,
  sequential `CONECT`, and `END`. Writes `docs/trp_cage_folded.pdb` and
  `docs/trp_cage_rewound.pdb`.
- ✅ Host-stratum tape (`tools/tape_host.cy`) and a host-mode verifier
  branch: the digest commits to the model's own trajectory between
  explicit `anastasis_begin` / `anastasis_end` markers, so engine chatter
  cannot enter the commitment. `tapes/trp_cage.tape` verifies offline.
- ✅ CLI `import` and `export` subcommands; `certify --check` holds all
  fifteen claims on `src/trp_cage.cy`; `revcheck` reports `max|Δ| 0.000000`;
  `therm` reports 0 garbage bits and 0 J at 300 K.

**Accept:** `anastasis import examples/trp_cage_1l2y.fasta --out
src/trp_cage.cy` reproduces the committed model byte-for-byte, its fold
recovers bit-exactly, and the exported rewound PDB is exactly the
extended `(i·3.8, 0, 0)` chain. ✅

**Landed:** `examples/trp_cage_1l2y.fasta`,
`examples/amyloid_beta_42.fasta`, `tools/import_fasta.cy`,
`tools/export_pdb.cy`, `tools/tape_host.cy`, `src/trp_cage.cy`,
`certs/trp_cage.cert.json`, `certs/trp_cage.enc.json`,
`tapes/trp_cage.tape`, `docs/trp_cage_{folded,rewound}.pdb`,
`tests/prove9.sh` (86 checks).

### Phase 10 — Off-lattice protein MD (landed)

- ✅ Experimental PDB ingestion (`tools/import_pdb.cy`): model 1, chain A,
  C-alpha trace, exact milli-ångström quantization. Rejects a missing file,
  an unknown residue, non-monotonic residues, a missing model, a short chain,
  a missing chain, and invalid or mismatched FASTA, each non-zero.
- ✅ Continuous force field (`tools/gen_offlattice.cy`): a harmonic elastic
  network with 19 bonds, 18 1-3 restraints, 17 1-4 restraints, and 33
  HP/MJ-weighted contacts. Every force is linear in the positions, so the
  half kick inverts by subtraction.
- ✅ Exact velocity Verlet in integer fixed point: half kick → drift → half
  kick, `dt` folded into the shifts. No float, `sqrt`, division, multiplier,
  clamp, or checkpoint in `rev host fn step`.
- ✅ The rewound structure is the input PDB coordinate-for-coordinate; the
  folded structure moves all 20 atoms and lowers the energy 7,675 → 5,564.
- ✅ `revcheck` reports `max|Δ| 0.000000`; `rev_emit` lowers to
  **20,768,432 gates with 0 garbage bits** and 0 J at 300 K; `certify
  --check` holds all fifteen claims; `tapes/offlattice.tape` verifies
  offline and rejects three tamperings.
- ✅ CLI `import-pdb` and `export-offlattice`; `docs/offlattice_{folded,
  rewound}.pdb` bind the certificate by SHA-256.

**Accept:** `anastasis import-pdb examples/pdb/1L2Y.pdb --out
src/offlattice.cy` reproduces the committed model byte-for-byte from the
committed normalized input, and `make prove10` is green. ✅

**Landed:** `examples/pdb/1L2Y.pdb`, `examples/offlattice_1l2y.input`,
`tools/import_pdb.cy`, `tools/gen_offlattice.cy`, `src/offlattice.cy`,
`tools/export_pdb.cy`, `tools/tape_offlattice.cy`,
`certs/offlattice.cert.json`, `tapes/offlattice.tape`,
`docs/offlattice_{folded,rewound}.pdb`, `tests/prove10.sh`.

### Phase 11 — Tensor form: packed parameters, tensor kernel (landed)

- ✅ The same 87-term force field in tensor layout (`tools/
  gen_offlattice_tensor.cy`): term tensors `rest/pairs/ttype/gains` are
  emitted as flat `[i64]` parameter lists, packed into I64 safetensors
  (`models/offlattice_*.safetensors`, shapes [87,3]/[87,2]/[87]/[4]) by a
  pure POSIX-sh packer — no Python anywhere (Coyote `write_file` is UTF-8
  text, so byte emission is mechanical `printf` work; every number comes
  from the Coyote-generated data file).
- ✅ Tensor kernel (`force_t`/`step_t`/`unstep_t`) integrates the flat
  row-major state `[pos(60) | vel(60)]` term-by-term over the packed
  tensors — the ANE-facing shape. Its exact inverse recomputes each force
  from the positions it acts on (Bennett reconputation, zero storage).
- ✅ The scalar `rev host fn step(Off)` core is regenerated from the same
  packed terms and remains the gate-lowerable rung; `main` proves the two
  layouts bitwise identical over 16 steps (`tensor_equiv_max_delta 0`)
  and rewinds **both** exactly (`recovered 1`, `tensor_recovered 1`).
- ✅ Safetensors payloads are verified value-for-value, not by shape:
  engine `weights inspect`, exact header+payload sizes, and full-payload
  little-endian decode sums against the data file (rest 171,186 · pairs
  1,592 · types 151 · gains −6).
- ✅ `revcheck` `max|Δ| 0.000000`; `rev_emit` **20,768,432 gates, 0
  garbage**; `therm` 0 bits / 0 J; `certify --check` holds all fifteen
  claims. CLI `anastasis gen11` regenerates model, data, and all four
  safetensors byte-identically (89 fail-closed checks).

**Accept:** `anastasis gen11` reproduces `src/offlattice_tensor.cy`,
`examples/offlattice_tensor_data.txt`, and `models/*.safetensors`
byte-for-byte, and `make prove11` is green. ✅

**Landed:** `tools/gen_offlattice_tensor.cy`, `tools/gen_safetensors.sh`,
`src/offlattice_tensor.cy`, `examples/offlattice_tensor_data.txt`,
`models/offlattice_{rest,pairs,types,gains}.safetensors`,
`certs/offlattice_tensor.cert.json`, `tests/prove11.sh`.

### Phase 12 — Silicon compilation: the tensor step as a CoreML graph (landed; superseded by Phase 15 — direct ANE, no CoreML)

- ✅ The packed tensors compile to a native CoreML graph
  (`tools/ane_build`, Rust on the mil_spec toolchain; constants read from
  the Coyote-generated data file, nothing hard-coded): `gather_nd` spring
  pairs → subtract rests → power-of-two gain factors → `scatter_nd`
  add-impulses → `floor_div` 32 drift → second force → outputs. Package
  `models/offlattice_step.mlpackage` lints (31 ops classified) and
  compiles via `coremlc` to a native `.mlmodelc`.
- ✅ Exactness is measured, not assumed: the Coyote reference tool
  (`tools/tensor_ref.cy`, recomputed from the data file alone) bounds
  every intermediate — max |state| 10,198, max partial force sum 2,712,
  both ≪ 2²⁴ — and the compiled graph reproduces the 16-step reference
  trajectory **bit-for-bit under CPU, GPU-requested, and ANE-requested
  CoreML plans**, including a batch-256 graph (256 systems, one dispatch,
  all lanes asserted identical, lane 0 exact).
- ✅ Placement is reported as measured: `milc plan` places all 22 ops on
  CPU under every unit request at batch 1 and batch 256 on this machine
  (ANE favors fp16 matmul-class work; the scheduler declines fp32
  gather/scatter chains). No accelerator-utilization claim is made;
  exactness holds on every request because the graph is integer-valued
  end to end. (An fp32 probe — ×3 on 10007/−8191/12345 — confirmed no
  fp16 rounding anywhere in the executed graph.)
- ✅ Rebuilds are behaviorally identical despite protobuf
  nondeterminism (rebuilt package → same trajectory). CLI `gen12`,
  Makefile `gen12/run12/plan12`, 46 fail-closed checks.

**Accept:** `anastasis gen12` + the compiled graph reproduce
`tools/tensor_ref.cy`'s 120-lane final state exactly under all three
unit requests, and `make prove12` is green. ✅

**Landed:** `tools/ane_build/{Cargo.toml.in,src/main.rs}`,
`tools/tensor_ref.cy`, `models/offlattice_step.mlpackage`,
`tests/prove12.sh`.

### Phase 13 — Generality: a second structure through the same pipeline (landed)

- ✅ The tensor generator is `n`-generic via the Phase-10 job-file
  pattern (`gen_offlattice_tensor_job.txt`: input, model out, data out;
  missing fields fail closed). `anastasis gen13` runs it on a second
  real structure — 1L2Y residues 1–12 (`examples/pdb/1L2Y_12.pdb`,
  imported through the same fail-closed `import-pdb`) — emitting
  `src/offlattice_tensor12.cy` (46 terms: 11 bonds · 10 angles ·
  9 dihedrals · 16 contacts) and payload-verified
  `models/offlattice12_*.safetensors` through the generalized packer
  (path/prefix arguments, POSIX-sh byte emission unchanged).
- ✅ The full Phase 11 stack re-proves at n = 12: tensor ≡ scalar core
  (`tensor_equiv_max_delta 0`), exact double rewind, integer-only
  kernel scan, `revcheck` `max|Δ| 0.000000`, **11,102,636 gates /
  0 garbage**, `certify --check` all fifteen claims.
- ✅ The Phase 12 silicon path follows the same data files: the graph
  builder (unchanged, data-driven) compiles the 12-residue step and
  reproduces `tools/tensor_ref12.cy`'s 72-lane trajectory bit-for-bit.
- ✅ The 20-residue artifacts are byte-untouched by the 12-residue job
  (pinned by SHA-256 in the harness). 94 fail-closed checks.

**Accept:** `anastasis gen13` reproduces the 12-residue model, data,
and safetensors byte-for-byte, `make prove13` is green, and
`src/offlattice_tensor.cy` still hashes to its Phase 11 value. ✅

**Landed:** `examples/pdb/1L2Y_12.pdb`, `examples/offlattice_1l2y12.input`,
`src/offlattice_tensor12.cy`, `examples/offlattice_tensor12_data.txt`,
`models/offlattice12_{rest,pairs,types,gains}.safetensors`,
`tools/tensor_ref12.cy`, `certs/offlattice_tensor12.cert.json`,
`tests/prove13.sh` (+ job-file generalization of the generator/packer).

### Phase 14 — Encrypted reversible MD (landed)

- ✅ Both tensor steps garbled by `enc_rev` (Yao): two 128-bit labels
  per wire version, one-time-pad tables per gate, evaluator sees
  labels only. 20-residue step: 1,577,984 wires · 20,768,432 gates ·
  222,760,632 entries. 12-residue step: 843,520 wires ·
  11,102,636 gates · 119,001,520 entries.
- ✅ Forward evaluation is faithful (decodes to the plaintext result
  on every sampled output field) and the backward tables recover
  every initial label identically — inversion in ciphertext space,
  no plaintext in either direction.
- ✅ Wrong-key soundness measured exhaustively: all 341,762,152
  entries probed, **0 collisions** with valid labels.
- ✅ Garbling is deterministic (key derived from the netlist): key
  commitments and netlist SHA-256s committed in
  `certs/offlattice_tensor{,12}.enc.json` and re-derived by the
  harness (`anastasis enc14`). Substantiates the
  `encrypted_reversible` claim both certificates already carry.

**Accept:** `anastasis enc14` garbles both steps; `make prove14` is
green with faithful/inverse-label verdicts and zero collisions
re-derived from the netlists. ✅

**Landed:** `certs/offlattice_tensor.enc.json`,
`certs/offlattice_tensor12.enc.json`, `tests/prove14.sh`.

### Phase 15 — Compromises eliminated: native emission, direct ANE, i64 rung (landed)

Three architectural compromises from Phases 11–12 are removed by
upgrading the engines themselves:

- ✅ **Native binary emission (coyote).** `write_bytes` and
  `write_safetensors_i64` host builtins (hostck typing + VM dispatch,
  fs capability, fail-closed name/shape validation). `gen11`/`gen13`
  emit I64 safetensors natively from Coyote — byte-identical to the
  retired POSIX-sh packer (deleted); decode-and-sum payload
  verification stays in prove11/prove13.
- ✅ **Direct ANE execution (no CoreML).** The graph builder emits
  dense incidence matmuls (`G @ pos`, `S @ impulses`, 12 ops) as HWX
  `.mil` graphs with contraction dims padded to the ≥32 conv1x1
  template regime, executed directly on the Neural Engine via
  mil_spec `compile_graph` + e5rt. Exactness is structural: operands
  split into fp16-exact chunks (|chunk sums| < 2048) and recombined
  in i64 host-side — bit-exact vs the Coyote reference at batch 1
  and batch 256. (Measured en route: CoreML's scheduler places even
  84M-MAC skinny matmuls on CPU; the HWX path has no scheduler —
  the ANE executes the matmuls by construction.)
- ✅ **First-class i64 tensor rev rung (coyote/coyote-apple).**
  `DType::I64` end to end (parser, typeck, exact-domain-guarded
  integer lane evaluation with floor division, vm param loading
  without f16 rounding, storage-order `[N,K]` param convention
  honored in eval matmul). `revck` admits a statically lowerable
  class (elementwise add/sub/and/or, const mul/div, frozen-param
  matmul, const shifts; indexing banned with diagnostics).
  `rev_emit`'s tensor pass lowers i64 kernels per-element onto the
  scalar gate machinery (adders, shift wiring, const-mul shift-add,
  param-matmul contraction) with Bennett uncompute — the real
  20-residue kernel lowers to **14,652,740 gates, garbage_bits = 0,
  0 J**, `revcheck` exact on both pairs, trajectory bit-identical
  to the independent reference. `zeros_i64` host constructor added.

**Accept:** `anastasis gen15` emits the i64 rev kernel + params;
`revcheck`/`rev_emit --tensor`/`therm` prove kick/drift exact with
zero garbage; `make prove15` green; prove11–14 regression green. ✅

**Landed:** engine commits in coyote/coyote-apple (builtins, I64
rung, tensor gate pass); `tools/gen_offlattice_rev.cy`,
`src/offlattice_tensor_rev.cy`, `models/offlattice_rev_*.safetensors`,
`models/hwx/{graph_a,graph_b}.mil` + blobs, `tests/prove15.sh`
(88 checks).

### Phase 16 — Second-structure rev kernel + audit hardening (landed, v0.15.1)

- ✅ `anastasis gen16`: the identical rev generator on the 12-residue
  structure — `src/offlattice_tensor_rev12.cy` (46 terms), gates
  **7,762,568 / 0 garbage**, trajectory bit-identical to the
  independent reference, certificate holds. Every structure × stratum
  cell is now filled (prove16, 90 checks).
- ✅ **Audit hardening:** silent-zero parser holes found by adversarial
  testing are closed — `bad_coordinate` rejection in the PDB
  importer, `bad_token` guards in all generators and reference
  tools, explicit bounds in the graph builder, poisoned-HWX-cache
  handling in prove12. Permanent regression checks in prove10/11/
  12/15; full regression re-verified green (830 enumerated checks).

### Phase 17 — One-command pipeline + tensor tape (landed)

- ✅ `anastasis tensorize <input> <stem>` emits the full stack for any
  normalized input in one command (tensor model + i64 rev kernel +
  safetensors + HWX graphs); `import-pdb --tensor` chains ingestion
  into it. Pipeline artifacts verified end-to-end in prove17.
- ✅ `seal-host tensor_rev` binds the rev kernel into a host tape the
  *generic* verifier replays (marker-delimited digest — no
  tensor-specific verifier code); tamper of digest/program/cert
  hash rejected. 45 checks.

**Roadmap (designed, not yet built):** multi-thread tensor rev
composition (pos+vel as one `rev fn` step); native i64 lane execution
in the VM (drop the f32-lane 2²⁴ domain bound) and compiled-program
emission for i64 tensor kernels; coyote-apple public-build
feature-gating against MIT coyote (61 rev-AST reference sites,
censused); typed tensor literals + ND constructors +
`read_safetensors_i64` round-trip; CI over the public-safe subset.
See coyote-apple README "Build topology" for the two-coyote split.

---

## 8. Metrics / definition of done

1. **Exactness:** `inv^N ∘ f^N = id` at every phase, `max|Δ| = 0`.
2. **Thermodynamics:** `garbage_bits = 0`, Landauer floor `0 J`.
3. **Equivalence:** netlist ≡ interpreter on boundary vectors.
4. **Offline verification:** `certify --check` passes with no network.
5. **Reproducibility:** same source + same seed ⇒ same root, byte-for-byte.
6. **Physical fidelity:** forward trajectories match a reference within a
   declared tolerance (Phase 5+).
7. **Real sequence:** a FASTA file is the only input needed to emit a
   reversible model; the emitted model is byte-reproducible from it
   (Phase 9).
8. **Scale:** the phase's stated residue/body/step target.
9. **Precision:** every claim is a command and re-derives offline.

---

## 9. Repo layout

```
anastasis/
  README.md
  MEGAPLAN.md
  LICENSE
  Makefile
  src/
    hp2d.cy                 Phase 1 model
    hp3d.cy                 Phase 2 model
    nbody.cy                Phase 4 model
    chain.cy                Phase 5 model (generated)
    cipher.cy               Phase 6 model (tensor rev fn)
    trp_cage.cy             Phase 9 model (generated from FASTA)
  examples/
    trp_cage_1l2y.fasta     real 20-residue Trp-cage (1L2Y)
    amyloid_beta_42.fasta   real 42-residue amyloid-β 1-42 (1IYT)
  tests/
    prove.sh                fail-closed proof harness
    prove3d.sh              Phase 2 wrapper
    prove4.sh               Phase 4 wrapper
    prove5.sh               Phase 5 wrapper
    prove6.sh               Phase 6 wrapper
    prove8.sh               Phase 8 product surface
    prove9.sh               Phase 9 protein ingestion, PDB, host tape
  tools/
    gen_chain.cy            Coyote generator for src/chain.cy
    render.cy               Coyote-native SVG renderer
    import_fasta.cy         Phase 9 FASTA → reversible model
    export_pdb.cy           Phase 9 walk → PDB
    tape_host.cy            Phase 9 host-stratum tape writer
  docs/
    THERMODYNAMICS.md
    CERTIFICATE.md
    trp_cage_folded.pdb     Phase 9 folded C-alpha structure
    trp_cage_rewound.pdb    Phase 9 bit-exact rewound chain
  certs/
    hp2d.cert.json          committed Phase 1 certificate
    hp3d.cert.json          committed Phase 2 certificate
    nbody.cert.json         committed Phase 4 certificate
    chain.cert.json         committed Phase 5 certificate
    cipher.cert.json        committed Phase 6 certificate
    trp_cage.cert.json      committed Phase 9 certificate
    trp_cage.enc.json       committed Phase 9 encrypted claim
  tapes/
    cipher.tape             Phase 7 tensor tape
    trp_cage.tape           Phase 9 host tape
  netlists/
    hp2d.net.json           committed Phase 1 netlist
    hp3d.net.json           committed Phase 2 netlist
    nbody.manifest.json     committed Phase 4 netlist manifest
    chain.manifest.json     committed Phase 5 netlist manifest
    cipher.manifest.json    committed Phase 6 netlist manifest
```

---

## 10. The demo that sells it

1. `make prove` — folds a 20-residue protein, un-folds it exactly, prints
   the certificate.
2. `anastasis verify certs/hp2d.cert.json` — a clean machine re-derives
   every claim offline.
3. `make render` — the folds, the membrane, and the polymer, rendered by
   Coyote itself.
4. Flip one byte in the netlist. `verify` fails. Flip it back. It passes.

The sentence: **"I folded a protein, ran the simulation backward to the
exact starting atom positions, lowered it to a zero-garbage reversible
circuit, and proved it offline."**

---

## 11. Precision

The claim is exact, and it is the product:

- The trajectory is a bijection: `inv^N ∘ f^N = id`, bit-exact.
- The netlist is equivalent to the interpreter on boundary vectors.
- The garbage is zero bits; the inverse is the reversed gate list.
- The Landauer floor is 0 J at 300 K.
- The certificate re-derives offline from the source hash alone.

The certificate is an exact, gate-level, offline-verifiable proof that the
simulation ran backward to the bit. That is the stronger claim, and it is
true today.

Scope is the phase boundary: Phase 1 is the smallest system that exercises
every rung; Phase 2 is 3D; Phase 3 is encrypted; Phase 4 is N-body;
Phase 5 is continuous coarse-grained MD; Phase 6 is the tensor rung;
Phase 9 ingests a real FASTA sequence and exports a PDB. Phase 10 removes
the lattice and integrates an experimental structure in continuous exact
fixed point. The primitive
does not change — the system gets bigger.

---

## 12. Non-goals

- A production drug-discovery pipeline.
- All-atom force fields.
- Beating AlphaFold.
- A general-purpose MD package.
- A cryptocurrency or token.

---

## 13. Immediate next actions

1. ✅ Phase 0: repo, harness, docs.
2. ✅ Phase 1: 2D HP, exact un-fold, full proof stack.
3. ✅ Phase 2: 3D HP, exact un-fold, 3D renderer.
4. ✅ Phase 3: encrypted simulation, 128-bit labels, zero collisions.
5. ✅ Phase 4: 9-body membrane, 3,946,682 gates, exact un-fold.
6. ✅ Phase 5: 16-bead polymer, 26,541,792 gates, exact un-fold.
7. ✅ Phase 6: tensor `rev fn` gate lowering, 20,480 CNOTs, exact chain.
8. ✅ Phase 7: 10⁶ lanes × 10⁵ steps, 4 MB live state, GPU forward, streaming digest.
9. ✅ Phase 8: CLI, tape, offline verifier, paper, demo in 5 min 15 s.
10. ✅ Phase 9: FASTA ingestion, PDB export, host tape, real Trp-cage
    fold/unfold, 86 fail-closed checks.
11. ✅ Phase 10: off-lattice PDB ingestion, exact fixed-point velocity
    Verlet, bit-exact rewind, rewound PDB match, host tape, zero-garbage
    20.77 M-gate netlist, all checks green.
12. ✅ Phase 11: tensor form — packed I64 safetensors parameters, flat
    tensor kernel proven bitwise-identical to the scalar reversible core,
    exact double rewind, payload-verified packing, 89 checks green.
13. ✅ Phase 12: silicon compilation — packed tensors to a native CoreML
    graph, bit-exact vs the Coyote reference on cpu/gpu/ane requests
    including batch-256, compute plan measured and reported as-is,
    46 checks green.
14. ✅ Phase 13: generality — the n-generic generator proves a second
    real structure (12 residues) end to end: Coyote model, payload-
    verified safetensors, gate netlist, certificate, silicon graph,
    94 checks green, 20-residue artifacts pinned byte-identical.
15. ✅ Phase 14: encrypted reversible MD — both tensor steps Yao-garbled
    end to end (341.76M entries), faithful forward + inverse-label
    recovery in ciphertext space, zero wrong-key collisions in
    exhaustive probes, deterministic key commitments committed.
16. ✅ Phase 15: compromises eliminated — native safetensors emission
    in coyote-apple (shell packer deleted), dense incidence matmuls
    executing directly on the ANE via HWX/e5rt (no CoreML), and a
    first-class i64 tensor rev rung (14.65M gates, 0 garbage on the
    real kernel), 88 checks green.
17. ✅ Phase 16: second-structure rev kernel (7.76M gates) + audit
    hardening (silent-zero parsers closed, adversarial regressions
    permanent), 90 checks green.
18. ✅ Phase 17: one-command tensorize pipeline (import-pdb --tensor)
    and tensor_rev host tape verified by the generic verifier,
    45 checks green; 830 enumerated checks repo-wide.
