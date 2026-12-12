# ANASTASIS

**Run a molecule backward, and prove every bit of energy.**

ANASTASIS is a molecular simulator whose entire trajectory is a
**compiler-derived bijection**, lowered to a **zero-garbage reversible
netlist**, and **certified offline**. It is written in `.cy` and runs on
[`coyote-apple`](https://github.com/savageAZfck/coyote-apple).

Fold a lattice protein. Run the simulation backward. Recover the exact
starting conformation, bit-for-bit. The inverse is not a numerical
approximation and it is not stored: the compiler derives it, the emitter
lowers it to gates, and the runtime proves `inv^N ∘ f^N = id` over the
whole trajectory.

```
ANASTASIS v0.10.0          all capabilities landed
engine coyote-apple@41ed0d9
tape anastasis-tape/1
```

| 2D · 20 residues · E = −8 | 3D · 21 residues · E = −12 |
|---|---|
| ![the best 2D fold](docs/fold.svg) | ![the best 3D fold](docs/fold3d.svg) |

---

## Verify it in two commands

The repository ships a tape: the program hash, the certificate hash, the
run parameters, and one trajectory digest. The verifier recomputes the
certificate from the source and replays the emitted circuit. It reads no
stored verdict.

```console
$ ./bin/anastasis verify tapes/cipher.tape
tape tapes/cipher.tape
  format     anastasis-tape/1
  program    src/cipher.cy  19ea7c9f…e48f67f
  run        1000000 × 10000 steps, fn coupling
  digest     e899590c…68db2f46
  ✓ program hash matches the tape
  ✓ certificate hash matches the tape
  ✓ every claim in certs/cipher.cert.json holds
  ✓ the emitted circuit recovered bit-exactly
  ✓ live state is 4000000 B (bounded, matches the tape)
  ✓ streaming digest reproduced: e899590c…68db2f46
✓ tape verified — program, certificate, and trajectory agree
```

Reproduce the whole surface — fold, unfold, certify, tape, verify,
render — in five minutes:

```console
$ ./bin/anastasis demo
…
demo wall time: 315s (5 min 15s)
✓ demo reproduced end to end in under 10 minutes
```

---

## What it does

| # | Program | Capability | Measured result | Gates | Garbage |
|---|---|---|---|---|---|
| 1 | `src/hp2d.cy` | 2D HP fold / unfold, 20 residues | 200,000 steps, E = −8, bit-exact | 4,664 | 0 bits |
| 2 | `src/hp3d.cy` | 3D HP fold / unfold, 21 residues | 300,000 steps, E = −12, bit-exact | 4,664 | 0 bits |
| 3 | `enc_rev` | encrypted reversible evaluation | 128-bit labels, 0 collisions | 4,664 | 0 bits |
| 4 | `src/nbody.cy` | 9-body mass-spring membrane | 10,000 forward + 10,000 backward | 3,946,682 | 0 bits |
| 5 | `src/chain.cy` | 16-bead coarse-grained polymer | 10,000 forward + 10,000 backward | 26,541,792 | 0 bits |
| 6 | `src/cipher.cy` | tensor `rev fn` coupling layer | 3 layers, 64 lanes, 10,000-step chain | 20,480 CNOT | 0 bits |
| 7 | `src/trp_cage.cy` | real Trp-cage protein folded from FASTA | PDB export, bit-exact rewind | host tape | 0 bits |
| 8 | `src/offlattice.cy` | off-lattice 1L2Y C-alpha MD, exact fixed point | energy descent, exact rewound PDB | 20,768,432 | 0 bits |
| 9 | `src/offlattice_tensor.cy` | the same MD as packed tensors (safetensors params + flat tensor kernel) | tensor ≡ scalar core, `max|Δ|` 0, both rewind exact | 20,768,432 | 0 bits |
| 10 | `models/offlattice_step.mlpackage` | tensor step compiled to a CoreML graph for Apple silicon | 16-step trajectory ≡ Coyote reference on cpu/gpu/ane requests; batch-256 exact | 22 ops, plan-measured | exact |
| 11 | `src/offlattice_tensor12.cy` | same tensor stack on a second structure (12 residues, `gen13`) | tensor ≡ scalar at n=12, silicon graph ≡ reference | 11,102,636 | 0 bits |

Every row is certified by the same engine, in the same certificate shape,
and re-derived offline by `certify --check`. Landauer floor: 0 J at 300 K
on every row.

---

## Real FASTA and experimental PDB ingestion

### FASTA to reversible 3D model

A real FASTA file is the only input. `anastasis import` validates every
residue against the 20-letter IUPAC alphabet, maps the sequence to the HP
alphabet, prints the length, composition, and bitmask, and emits a
reversible 3D model built on the same packed-3-bit primitive as
`src/hp3d.cy` — generalized to 21 bonds per `i64` word so any length fits.

```console
$ ./bin/anastasis import examples/trp_cage_1l2y.fasta --out src/trp_cage.cy
  length 20
  hydrophobic 5
  polar 15
  hp_bitmask 01110110000000000000
  ✓ wrote src/trp_cage.cy
```

The committed `src/trp_cage.cy` is byte-for-byte reproducible from that
command. Its fold recovers the initial conformation bit-exactly
(`recovered 1`), `revcheck` reports `max|Δ| 0.000000`, and `therm`
accounts for zero garbage bits at 0 J.

`anastasis export --pdb` decodes the walk into C-alpha coordinates at
3.8 Å peptide-bond spacing and writes both conformations:

```console
$ ./bin/anastasis export --pdb docs/trp_cage_folded.pdb
  ✓ wrote docs/trp_cage_folded.pdb
  ✓ wrote docs/trp_cage_rewound.pdb
```

The folded structure is the best conformation found by the reversible
Monte Carlo; the rewound structure is the exact extended `(i·3.8, 0, 0)`
chain recovered by applying the inverse. Both PDB files bind the
certificate by SHA-256 in a `REMARK` record. The 42-residue amyloid-β
sequence in `examples/amyloid_beta_42.fasta` exercises the two-word path.

### Experimental PDB to off-lattice fixed-point MD

The input is a real experimental PDB structure (1L2Y model 1), quantized
to exact milli-ångström integers, and integrated with velocity Verlet in
exact Q-format fixed point. There is no float, no `sqrt`, no division, and
no multiplier in the reversible kernel; every stage is a
compiler-derived bijection.

```console
$ ./bin/anastasis import-pdb examples/pdb/1L2Y.pdb --out src/offlattice.cy
  model 1
  chain A
  residues 20
  atoms 20
  sequence NLYIQWLKDGGPSSGRPPPS
  scale_milli 1000
  lattice_coordinates 0
  ...
  ✓ wrote src/offlattice.cy
```

The force field is an exact harmonic elastic network with four terms:

| term | pairs | rest |
|---|---|---|
| covalent bond | `i, i+1` | 3.8 Å along the input bond direction |
| bond angle | `i, i+2` | the input 1-3 separation |
| dihedral | `i, i+3` | the input 1-4 separation |
| HP/MJ contact | `i, j` within 8 Å | the input contact vector, 88% for hydrophobic pairs, 96% otherwise |

Every term is linear in the positions and symmetric, so a half kick
`v += F(x)` inverts by subtraction. There is no clamp, no checkpoint, and
no stored inverse. The 1-3 and 1-4 terms are distance restraints that
penalize bond-angle and dihedral changes; the contact wells are repulsive
inside their rest separation, so they enforce excluded volume without a
branch.

| | |
|---|---|
| simulation | 20 residues, 2,000 forward + 2,000 inverse steps |
| force terms | 19 bonds · 18 angles · 17 dihedrals · 33 contacts |
| energy | 7,675 → 5,564 (fixed-point units) |
| motion | all 20 C-alpha atoms move; a real conformational relaxation |
| recovery | `recovered 1`, `revcheck max|Δ| 0.000000` |
| netlist | 20,768,432 gates, **0 garbage bits**, 0 J Landauer floor |
| PDB | the rewound coordinates match 1L2Y model 1 exactly |

```console
$ ./bin/anastasis export-offlattice --pdb docs/offlattice_folded.pdb
  moved_atoms 20
  rewound_matches input_structure
  folded_moved from the input structure
  ✓ wrote docs/offlattice_folded.pdb
  ✓ wrote docs/offlattice_rewound.pdb

$ ./bin/anastasis verify tapes/offlattice.tape
  ✓ program hash matches the tape
  ✓ certificate hash matches the tape
  ✓ every claim in certs/offlattice.cert.json holds
  ✓ the model recovered the initial conformation bit-exactly
  ✓ trajectory digest reproduced
✓ tape verified — program, certificate, and trajectory agree
```

### The same force field as packed tensors

`anastasis gen11` re-emits the identical 87-term force field in tensor
layout and packs its parameters as I64 safetensors (the interchange
format of the ANE stratum): `rest` [87×3], `pairs` [87×2], `types` [87],
and `gains` [4] in `models/`. The tensor kernel (`force_t`, `step_t`,
`unstep_t`) integrates a flat row-major state — `[pos(60) | vel(60)]` —
by looping over the packed terms, while the scalar `rev host fn step`
core remains the gate-lowerable form. The model proves the two layouts
bitwise identical over 16 steps (`tensor_equiv_max_delta 0`), and both
rewind exactly: the scalar core by compiler-derived `uncall`, the tensor
kernel by recomputing each force from the positions it acts on. The
safetensors payloads are decoded and summed back against the packed
data file in the harness — shapes alone are never trusted.

The same packed tensors compile to a native CoreML graph
(`models/offlattice_step.mlpackage`, built by `tools/ane_build` on the
mil_spec toolchain): gather the spring pairs, subtract rest vectors,
scale by power-of-two gains, scatter-add impulses, drift by
`floor_div` 32 — the arithmetic shift of the integer kernel. Every
intermediate is an integer far inside fp32's exact range (largest
partial force sum measured at 2,712), so the compiled graph reproduces
the Coyote trajectory bit-for-bit under CPU, GPU, and ANE execution
requests, including a batch-256 graph running 256 independent systems
in one dispatch. The measured CoreML compute plan places this op mix
on CPU at every batch size tried — reported as measured, not rounded
into an accelerator claim.

The generator is `n`-generic: `anastasis gen13` runs the identical
Coyote generator, packer, and graph builder on a second real structure
(1L2Y residues 1–12) and proves the whole stack again at n = 12 —
46 packed terms (11 bonds · 10 angles · 9 dihedrals · 16 contacts),
11,102,636 gates, payload-verified safetensors, and a compiled graph
matching its Coyote reference bit-for-bit. Nothing about the pipeline
is sized to 20.

---

## Scale

The inverse of a reversible chain is the reversed schedule. That single
fact removes the trajectory from memory: the forward pass stores nothing,
and the backward pass replays the schedule in reverse.

| | 10⁶ lanes × 10⁵ steps |
|---|---|
| work | **3 × 10¹¹** bitwise xors — the emitted circuit |
| live state | **4 MB** — bounded, independent of step count |
| naive tape | **400 GB** — what storing every step would cost |
| forward / inverse | **6.1 s / 6.7 s** — inverse **1.09×** forward |
| GPU forward (Metal) | **2.8 s** — checked bit-for-bit against the CPU |
| throughput | **2.35 × 10¹⁰** element-xors/s, eight threads |
| parallel tapes | N independent trajectories, every one recovers |
| streaming | one SHA-256 commits to the whole trajectory |
| float MD baseline | residual **6.3 × 10⁻¹³** |
| reversible residual | **0** |

![bounded memory at scale](docs/scale.svg)

The native runner consumes the exact CNOT netlist the emitter produced —
it re-expands the schedule at the model width and rejects any gate that
differs — then applies the same lane-independent xors at the requested
width. Lanes split across threads with no communication, and independent
tapes run concurrently.

The contrast is the point. A float velocity-Verlet integrator run forward
and backward leaves a residual of order `10⁻¹³`. The reversible circuit's
residual is exactly zero, because the reverse pass is the literal reverse
of the forward gates.

`revscale --gpu` runs the forward pass as one Metal dispatch, one thread
per lane, and keeps the inverse on the CPU. Before the inverse runs, the
GPU result is compared against a CPU forward of the same schedule; a
single differing bit fails the run. The forward pass is the
throughput-bound half; the inverse is the exactness-bound half where the
reversed gate list is the proof.

---

## The product surface

```console
$ ./bin/anastasis version
anastasis 0.13.0
tape format anastasis-tape/1
engine /Users/you/coyote-apple/target/release/coyote-apple
model src/cipher.cy
protein src/trp_cage.cy
offlattice src/offlattice.cy
tensor src/offlattice_tensor.cy
```

| command | what it does |
|---|---|
| `anastasis import <fasta> --out <model.cy>` | validate a real FASTA and emit a reversible 3D model |
| `anastasis import-pdb <pdb> --out <model.cy>` | ingest an experimental PDB and emit the off-lattice MD model |
| `anastasis gen11` | emit the tensor model and pack its parameters as I64 safetensors |
| `anastasis gen12` | compile the tensor step to a CoreML graph from the packed data |
| `anastasis gen13` | emit the 12-residue tensor model and its safetensors (second structure) |
| `anastasis export --pdb <out.pdb>` | decode the walk into folded and rewound PDB structures |
| `anastasis export-offlattice --pdb <out.pdb>` | write the folded and exact-rewound off-lattice PDB structures |
| `anastasis tape` | re-emit the schedule, run it, and write `tapes/cipher.tape` in Coyote |
| `anastasis seal-host` | fold Trp-cage and bind `tapes/trp_cage.tape` in Coyote |
| `anastasis seal-host offlattice` | simulate 1L2Y and bind `tapes/offlattice.tape` in Coyote |
| `anastasis verify [tape]` | re-hash the program and certificate, re-check every claim, replay the trajectory, compare the digest |
| `anastasis demo` | fold, unfold, certify, tape, verify, render — timed end to end |
| `anastasis doctor` | check the engine, the seven certificates, and the tapes |
| `anastasis version` | print CLI, tape-format, engine, and model versions |

The tape binds the program hash, the certificate hash, the run
parameters, and one SHA-256 over the whole forward trajectory. It
contains no timing, so regenerating it from the same inputs is
byte-identical. `verify` re-derives the certificate from the program,
replays the trajectory (with `revscale --stream` for tensor models, or by
re-running `main` for host models), and compares the digest against the
tape. A single changed byte in the program, the certificate, or the
digest fails verification.

---

## How reversibility is enforced

Conventional molecular dynamics is time-reversible in theory and lossy in
practice: floating point is not a bijection, stochastic thermostats
consume entropy that is never recorded, checkpoints store state instead
of inverting it, and "thermodynamically reversible" is a paper claim
rather than a gate-level fact.

ANASTASIS makes reversibility a compile-time property of the program:

1. The reversible kernel is written once. The engine derives its inverse
   from the source (`rev_lower`) and checks it (`revck`).
2. `revcheck` proves `inv ∘ f = id` on the kernel.
3. `revtrain` proves `inv^N ∘ f^N = id` over a multi-step trajectory.
4. `rev_emit` lowers the kernel to a reversible gate netlist and verifies
   it against the reference interpreter.
5. `therm` accounts for every erased bit: zero garbage, zero Landauer
   cost.
6. `certify` binds source hash, trajectory, netlist, and accounting into
   one artifact that a third party re-derives offline.

**No other language stack can do all six on the same program.**

---

## Proof harnesses

Every harness is fail-closed: a missing line, a changed byte, or a wrong
digest exits non-zero.

| harness | checks | scope |
|---|---|---|
| `tests/prove.sh` | 25 | 2D kernel, inverse, netlist, thermodynamics, certificate, tamper |
| `tests/prove3d.sh` | — | the same stack on the 3D lattice |
| `tests/prove4.sh` | 20 | 9-body membrane, exact un-fold, certificate |
| `tests/prove5.sh` | 24 | 16-bead polymer, exact un-fold, generator |
| `tests/prove6.sh` | 25 | tensor lowering, netlist equivalence, certificate |
| `tests/prove7.sh` | 23 | scale, bounded memory, streaming, parallel tapes, GPU, float baseline |
| `tests/prove8.sh` | 21 | CLI, byte-identical tape, verifier, three tamper rejections, demo |
| `tests/prove9.sh` | 86 | FASTA validation, byte-reproducible emission, exact rewind, PDB, host tape, two-word model, no Python |
| `tests/prove10.sh` | 106 | PDB ingestion, exact quantization, integer-only kernel, off-lattice dynamics, rewound PDB match, host tape, no Python |
| `tests/prove11.sh` | 89 | tensor params as safetensors (payload-verified), tensor≡scalar bitwise equivalence, exact double rewind, no Python |
| `tests/prove12.sh` | 46 | CoreML graph compiled from packed data, bit-exact on cpu/gpu/ane requests, batch-256 exact, plan-measured placement, no Python |
| `tests/prove13.sh` | 94 | second structure (12 residues) end to end: n-generic generator, payload-verified safetensors, gates, certificate, silicon graph, no Python |

```console
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove4
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove5
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove6
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove7
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove8
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove9
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove10
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove11
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove12
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove13
```

---

## Quickstart

Requirements: macOS on Apple silicon, Rust, and a built
[`coyote-apple`](https://github.com/savageAZfck/coyote-apple) at commit
`41ed0d9`, compiled against the proprietary `coyote-rev` language core
(branch `rev-core`). The engine's reversible compiler (`rev_lower`,
`revck`) is not in the public MIT
[`coyote`](https://github.com/savageAZfck/coyote) repo, so the sibling
checkout is `coyote-rev`, not `coyote`.

```console
$ git clone https://github.com/savageAZfck/anastasis.git
$ cd anastasis
$ export COYOTE=$HOME/coyote-apple/target/release/coyote-apple
$ ./bin/anastasis doctor
$ ./bin/anastasis verify tapes/cipher.tape
$ ./bin/anastasis demo
```

Regenerate the figures from the models — the renderer is a Coyote program:

```console
$ make render
```

It writes `docs/fold.svg`, `docs/fold3d.svg`, `docs/membrane.svg`,
`docs/chain.svg`, `docs/tensor.svg`, and `docs/scale.svg`. Regenerate the
Phase 5 model from its generator with `make gen`. There is no Python and
no image library in the loop.

Verify the committed certificates directly:

```console
$ coyote-apple certify --check certs/hp2d.cert.json
$ coyote-apple certify --check certs/hp3d.cert.json
$ coyote-apple certify --check certs/nbody.cert.json
$ coyote-apple certify --check certs/chain.cert.json
$ coyote-apple certify --check certs/cipher.cert.json
```

---

## What a certificate proves

Every certificate carries fifteen boolean claims, all held. The load-bearing
ones:

- **reversible** — `apply ↔ apply_inv`, max difference `0.0`.
- **gate_reversible** — forward and reversed netlists agree on boundary
  vectors; every wire returns; garbage bits `0`; Landauer floor `0 J`.
- **thermodynamic_budget** — the declared `@budget` is met.
- **noninterference** — secret internals stay off public channels.
- **differential_privacy** — calibration and composition against the
  declared budget.
- **encrypted_reversible** — the encrypted rung releases no plaintext.
- **translation_validation** — the netlist and the interpreter agree.

The certificate is produced by the engine from the source hash. A third
party re-derives every claim with `certify --check`, offline. See
[`docs/CERTIFICATE.md`](docs/CERTIFICATE.md) for the format and
[`docs/THERMODYNAMICS.md`](docs/THERMODYNAMICS.md) for the zero-garbage
accounting.

---

## What's in the box

```
src/hp2d.cy             2D HP lattice, 20 residues
src/hp3d.cy             3D HP lattice, 21 residues
src/nbody.cy            3x3 reversible mass-spring membrane
src/chain.cy            16-bead coarse-grained polymer
src/cipher.cy           3 xor-coupling tensor layers (64 lanes)
src/trp_cage.cy         real 20-residue Trp-cage, emitted from FASTA
src/offlattice.cy       off-lattice 1L2Y C-alpha MD, exact fixed point
examples/pdb/1L2Y.pdb   experimental Trp-cage NMR structure
examples/offlattice_1l2y.input  normalized milli-angstrom coordinates
examples/*.fasta        real 1L2Y and amyloid-β 1-42 sequences
bin/anastasis           product CLI: import, import-pdb, export, tape, verify, doctor
tools/gen_chain.cy      Coyote generator for src/chain.cy
tools/import_fasta.cy   FASTA → reversible model generator
tools/import_pdb.cy     PDB → exact milli-angstrom coordinates
tools/gen_offlattice.cy off-lattice model generator
tools/export_pdb.cy     PDB exporter (lattice and off-lattice)
tools/tape_host.cy      host-stratum tape writer
tools/tape_offlattice.cy off-lattice tape writer
tools/render.cy         Coyote-native SVG renderer
tools/tape.cy           Coyote-native tape writer
tapes/cipher.tape       program + certificate + run + trajectory digest
tapes/trp_cage.tape     host tape (fold + bit-exact rewind digest)
tapes/offlattice.tape   host tape (simulation + bit-exact rewind digest)
tests/prove*.sh         nine fail-closed harnesses
certs/*.cert.json       seven certificates, 15 claims each
certs/*.enc.json        encrypted-evaluation claims (2D, 3D, Trp-cage)
netlists/*.json         three full netlists + three manifests
docs/trp_cage_folded.pdb    folded C-alpha structure
docs/trp_cage_rewound.pdb   bit-exact rewound chain
docs/offlattice_folded.pdb  relaxed off-lattice structure
docs/offlattice_rewound.pdb exact input structure
docs/ANASTASIS.md       paper draft
docs/TAPE.md            tape format and offline verifier
docs/CERTIFICATE.md     certificate format
docs/THERMODYNAMICS.md  zero-garbage accounting
MEGAPLAN.md            the project roadmap, all landed
```

---

## Precision

The claim is exact, and it is the whole point:

- The trajectory is a **bijection**: `apply_inv^N ∘ apply^N = id`,
  bit-exact.
- The netlist is **equivalent** to the interpreter on boundary vectors.
- The garbage is **zero bits**. The inverse is the reversed gate list.
- The Landauer floor is **0 J** at 300 K.
- The tape **re-derives offline** from the source and certificate hashes.

Nothing above is a benchmark score. Every line is a command in this repo
and a claim the engine checks.

---

## License

Source-available, same terms as `coyote-apple`. See [`LICENSE`](LICENSE).
Non-commercial use, study, audit, and modification are granted; commercial
use requires written consent.
