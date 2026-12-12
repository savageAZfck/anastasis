# ANASTASIS

**Molecular dynamics that runs backward exactly — and proves it.**

ANASTASIS simulates protein folding and molecular dynamics in exact
integer arithmetic. Every step is a compiler-derived bijection: run a
trajectory forward ten thousand steps, run the inverse, and you are
back at the starting conformation bit-for-bit (`max|Δ| 0.000000`).
The kernels lower to NOT/CNOT/Toffoli gate netlists with **zero
garbage bits** and a **0 J Landauer floor**. There is no float, no
`sqrt`, no division, no multiplier, and no clamp in any reversible
kernel — and no stored trajectory, checkpoint, or inverse anywhere.
The inverse is the reversed gate list.

Every claim ships as a command that re-derives it offline:
fail-closed proof harnesses, proof-carrying certificates
(`certify --check`, fifteen claims), and tamper-evident tapes whose
digests reproduce only from the exact program and certificate.

```console
$ ./bin/anastasis version
anastasis 0.15.0
tape format anastasis-tape/1
engine /Users/you/coyote-apple/target/release/coyote-apple
model src/cipher.cy
protein src/trp_cage.cy
offlattice src/offlattice.cy
tensor src/offlattice_tensor.cy
tensor12 src/offlattice_tensor12.cy
```

---

## Quickstart

You need the `coyote-apple` engine binary (the Coyote toolchain with
its reversible-computation profile). Point `COYOTE` at it, or put
`coyote-apple` on `PATH`:

```console
$ export COYOTE=$HOME/coyote-apple/target/release/coyote-apple
$ ./bin/anastasis demo            # fold, unfold, certify, verify — timed
$ make prove10                    # off-lattice MD from a real PDB, bit-exact rewind
$ make prove13                    # the same pipeline on a second structure
$ make prove14                    # both MD steps garbled under encryption
```

Everything is deterministic: the same inputs regenerate every model,
data file, and certificate byte-for-byte, and the harnesses check
exactly that. There is no Python and no external scientific library
anywhere in the tree — the generator and models are pure Coyote
(safetensors are emitted by a native engine builtin), and the
silicon graph builder is Rust on the mil_spec toolchain. The
harnesses grep for all of these properties on every run.

---

## What it does

| program | capability | measured result |
|---|---|---|
| `src/hp2d.cy` | 2D HP-lattice fold / unfold, 20 residues | 200,000 steps, E = −8, bit-exact rewind · 4,664 gates |
| `src/hp3d.cy` | 3D HP-lattice fold / unfold, 21 residues | 300,000 steps, E = −12, bit-exact rewind · 4,664 gates |
| `src/nbody.cy` | 9-body mass-spring membrane | 10,000 forward + 10,000 backward · 3,946,682 gates |
| `src/chain.cy` | 16-bead coarse-grained polymer | 10,000 forward + 10,000 backward · 26,541,792 gates |
| `src/cipher.cy` | tensor reversible coupling layer (ANE stratum) | 3 layers × 64 lanes, 10,000-step chain recovered · 20,480 CNOT |
| `src/trp_cage.cy` | Trp-cage folded from a real FASTA sequence | best fold + exact rewind, PDB export bound by certificate hash |
| `src/offlattice.cy` | off-lattice 1L2Y C-α MD in exact fixed point | energy 7,675 → 5,564 over 2,000 steps; rewound PDB ≡ input PDB · 20,768,432 gates, 0 garbage |
| `src/offlattice_tensor.cy` | the same MD as packed tensors | safetensors params + flat tensor kernel ≡ scalar core bit-for-bit; both rewind exact |
| `models/offlattice_step.mlpackage` | tensor step compiled to a native CoreML graph | 16-step trajectory ≡ Coyote reference on CPU, GPU-requested, and ANE-requested plans; batch-256 exact |
| `src/offlattice_tensor12.cy` | second structure (12 residues) through the identical pipeline | 46 packed terms · 11,102,636 gates, 0 garbage · silicon graph ≡ reference |
| `certs/offlattice_tensor.enc.json` | encrypted reversible MD (both structures) | faithful + inverse-label recovery in ciphertext space · 0 wrong-key collisions in 341,762,152 probes |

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

```console
$ ./bin/anastasis import-pdb examples/pdb/1L2Y.pdb --out src/offlattice.cy --steps 2000
  model 1
  chain A
  residues 20
  sequence NLYIQWLKDGGPSSGRPPPS
  scale_milli 1000
  lattice_coordinates 0
  ✓ wrote src/offlattice.cy
$ ./bin/anastasis export-offlattice --pdb docs/offlattice_folded.pdb
  moved_atoms 20
  rewound_matches input_structure
  ✓ wrote docs/offlattice_folded.pdb
  ✓ wrote docs/offlattice_rewound.pdb
```

FASTA ingestion works the same way for sequence-only models: a real
FASTA is the only input, validated residue-by-residue, and the
emitted reversible model is byte-reproducible from it.

### One force field, packed tensors

`anastasis gen13` re-emits any structure's force field in tensor
layout: term tensors `rest [87×3]`, `pairs [87×2]`, `types [87]`,
`gains [4]` packed as I64 safetensors — the interchange format of the
ANE stratum — with payloads decoded and summed back against the
source data in the harness (shapes alone are never trusted). The
tensor kernel integrates the flat state `[pos | vel]` term by term;
the scalar reversible core remains the gate-lowerable form. The
model itself proves the two layouts bitwise identical and rewinds
both exactly — the tensor inverse recomputes each force from the
positions it acts on, Bennett-style, storing nothing.

### Silicon-compiled, plan-measured

The packed tensors compile to a native CoreML graph (mil_spec
toolchain): gather pairs, subtract rests, power-of-two gain factors,
scatter-add impulses, `floor_div` drift — the arithmetic shift of the
integer kernel, in fp32. Every intermediate is an integer far inside
fp32's exact range (largest partial force sum measured: 2,712 ≪ 2²⁴),
so the compiled graph reproduces the Coyote trajectory bit-for-bit
under CPU, GPU-requested, and ANE-requested plans — including a
batch-256 graph running 256 independent systems in one dispatch, all
lanes identical. The measured CoreML compute plan places this op mix
100% on CPU at every batch size tried; that is reported as measured,
not rounded into an accelerator claim.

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
  rejection, importer rejection paths, payload decoding — any
  failed check exits non-zero.

---

## CLI

| command | what it does |
|---|---|
| `anastasis import <fasta> --out <model.cy>` | validate a FASTA and emit a reversible 3D model |
| `anastasis import-pdb <pdb> --out <model.cy>` | ingest an experimental PDB and emit the off-lattice MD model |
| `anastasis gen11` | emit the 20-residue tensor model and pack its safetensors |
| `anastasis gen12` | compile the tensor step to a CoreML graph from the packed data |
| `anastasis gen13` | emit the 12-residue tensor model and its safetensors |
| `anastasis enc14` | garble both tensor steps (encrypted reversible MD) |
| `anastasis export --pdb <out.pdb>` | folded + rewound PDB structures for the FASTA model |
| `anastasis export-offlattice --pdb <out.pdb>` | folded + rewound PDB structures for the PDB model |
| `anastasis seal-host [offlattice]` | simulate and bind a host tape in Coyote |
| `anastasis tape` | regenerate the cipher tape |
| `anastasis verify [tape]` | re-hash program + certificate, re-check claims, replay, compare digest |
| `anastasis demo` | fold, unfold, certify, tape, verify — timed end to end |
| `anastasis doctor` | check the engine, every certificate, and every tape |
| `anastasis version` | CLI, tape format, engine, and model versions |

A tape binds the program hash, certificate hash, run parameters,
and one SHA-256 over the whole forward trajectory. `verify`
re-derives all of it offline; a single changed byte anywhere fails.

---

## Verification

```console
$ export COYOTE=$HOME/coyote-apple/target/release/coyote-apple
$ make prove        # lattice kernels, netlists, thermodynamics, tamper
$ make prove9       # FASTA ingestion, tape, no-Python
$ make prove10      # PDB → off-lattice MD, exact rewind, PDB match
$ make prove11      # safetensors payloads, tensor≡scalar, double rewind
$ make prove12      # CoreML graph ≡ Coyote reference, batch-256, plans
$ make prove13      # second structure end to end (n = 12)
$ make prove14      # garbled circuits: faithful, inverse labels, wrong-key
$ make prove15      # i64 tensor rev rung: direct gate lowering, zero garbage
$ make all          # everything, fail-closed (gate emission and garbling dominate)
```

**698 checks, all green:** lattice (25 + 20 + 24), tensor
lowering (25), scale (23), CLI/tape (21), FASTA (86), off-lattice
PDB (106), tensor form (89), silicon graph (46), second structure
(94), encrypted MD (51), i64 tensor rung (88).

---

## Repository layout

```
src/          reversible models (Coyote): lattice, membrane, polymer,
              tensor cipher, Trp-cage, off-lattice, tensor forms
tools/        Coyote generators/importers/exporters/tapes; the Rust
              CoreML graph builder (ane_build, on mil_spec)
examples/     FASTA + PDB inputs, normalized inputs, tensor data
models/       packed I64 safetensors + the CoreML step package
certs/        proof-carrying certificates (+ encrypted garblings)
tapes/        offline-verifiable trajectory tapes
netlists/     small gate netlists (large ones regenerate via make emit*)
tests/        fail-closed proof harnesses (prove*.sh)
bin/          the anastasis CLI driver
docs/         structures, figures, phase records
MEGAPLAN.md   architecture, physics, metrics, full design record
```

## Requirements

- `coyote-apple` engine binary (Coyote language + reversible
  profile): via `COYOTE=/path/to/coyote-apple` or on `PATH`.
- macOS with CoreML for the silicon-graph harness (prove12/13);
  everything else runs anywhere the engine runs.
- For the graph builder only: Rust (`cargo`) and a mil_spec checkout
  (`MIL_SPEC_DIR`, default `$HOME/mil_spec`).

No network access, no Python, no external runtime dependencies.
