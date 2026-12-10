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
ANASTASIS v0.8.0          all eight phases landed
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

## The six capabilities

One engine, one certificate shape, one offline verifier, six programs.

| # | Program | Capability | Measured result | Gates | Garbage |
|---|---|---|---|---|---|
| 1 | `src/hp2d.cy` | 2D HP fold / unfold, 20 residues | 200,000 steps, E = −8, bit-exact | 4,664 | 0 bits |
| 2 | `src/hp3d.cy` | 3D HP fold / unfold, 21 residues | 300,000 steps, E = −12, bit-exact | 4,664 | 0 bits |
| 3 | `enc_rev` | encrypted reversible evaluation | 128-bit labels, 0 collisions | 4,664 | 0 bits |
| 4 | `src/nbody.cy` | 9-body mass-spring membrane | 10,000 forward + 10,000 backward | 3,946,682 | 0 bits |
| 5 | `src/chain.cy` | 16-bead coarse-grained polymer | 10,000 forward + 10,000 backward | 26,541,792 | 0 bits |
| 6 | `src/cipher.cy` | tensor `rev fn` coupling layer | 3 layers, 64 lanes, 10,000-step chain | 20,480 CNOT | 0 bits |

Every row is certified by the same engine, in the same certificate shape,
and re-derived offline by `certify --check`. Landauer floor: 0 J at 300 K
on every row.

---

## The programs

### 1 · 2D HP lattice

A 20-residue hydrophobic–polar protein on a 2D lattice. The Metropolis
decision is **recorded, not consumed**: a move packs a direction delta and
an accept bit into one integer, and the reversible kernel is one XOR.

| | |
|---|---|
| search | 200,000 reversible Monte Carlo steps, deterministic 32-bit LCG |
| final state | `pos = 147513736694`, energy `−5` |
| best state | energy `−8` |
| un-fold | initial state recovered **bit-exactly** |
| kernel | `apply(apply(p, mv), mv) = p` |
| netlist | 4,664 `NOT`/`CNOT`/`Toffoli` gates |
| certificate | `466c736eb0e885fa`, all 15 claims held |

### 2 · 3D HP lattice

The same primitive on a harder lattice: three dimensions, six directions
per bond, 3 bits per bond packed into one `i64`.

| | |
|---|---|
| search | 300,000 reversible Monte Carlo steps |
| final state | `pos = 199608119809560770`, energy `−7` |
| best state | energy `−12` |
| un-fold | initial 3D walk recovered **bit-exactly** |
| netlist | 4,664 gates |
| certificate | all 15 claims held |

### 3 · Encrypted simulation

The simulator never sees the plaintext conformation. It computes on
128-bit labels, decodes the forward result, and runs the *same* 4,664-gate
netlist backward to recover the input labels.

| | |
|---|---|
| garbling | 1,026 wires · 4,664 gates · 50,936 table entries |
| forward | decodes to the plaintext result |
| backward | the tables recover every input label |
| wrong-key probes | 50,936 |
| collisions | **0** |
| claim | `faithful=true`, `inverse_labels=true` |

### 4 · Reversible membrane

A 3×3 mass-spring membrane, 9 bodies, open boundaries. Velocity Verlet in
three stages — half kick · drift · half kick — with a graph-Laplacian
force law: add, subtract, shift. No multiplication, no division, no
floating point.

![the membrane, before and after](docs/membrane.svg)

| | |
|---|---|
| steps | 10,000 forward, 10,000 backward |
| un-fold | initial membrane recovered **bit-exactly** |
| netlist | **3,946,682** gates |
| garbage | **0 bits** |
| certificate | all 15 claims held |

### 5 · Coarse-grained polymer

48 coordinates, 48 velocities, three force terms per bead per axis, all in
exact Q-format fixed point. Harmonic bonds, a fourth-difference bending
stiffness, and an optical trap. The generator that emits the scalar model
is itself a Coyote program.

![the polymer, before and after](docs/chain.svg)

| | |
|---|---|
| model | 16 beads in 3D, open boundaries |
| generator | `tools/gen_chain.cy` |
| steps | 10,000 forward, 10,000 backward |
| un-fold | initial chain recovered **bit-exactly** |
| netlist | **26,541,792** gates |
| garbage | **0 bits** |

### 6 · Tensor rung

A tensor `rev fn` is a bijection on the tensor stratum:
`rev fn f(state: T, ctx...) -> T`, one state thread, pure `let`s of
context, every update targeting the state. The reversible update is
`v ^= F(ctx)` — bitwise xor — so the body lowers to one `CNOT` per lane
per bit, with no ancillas anywhere.

![the tensor rung](docs/tensor.svg)

| | |
|---|---|
| model | 3 xor-coupling layers over a 64-lane vector |
| update | `v ^= F(ctx)`: CNOT only |
| chain | 10,000 steps forward, 10,000 backward, recovered **bit-exactly** |
| netlist | **20,480** `CNOT`, `Toffoli` 0 |
| ancillas | **0** |
| certificate | all 15 claims held |

That is the coupling primitive a RevNet is built from, `x ^= F(ctx)`,
proved at the gate level. The inverse is the reverse gate list, and the
emitter checks that the reversed netlist restores every wire on every
round.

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
anastasis 0.8.0
tape format anastasis-tape/1
engine /Users/you/coyote-apple/target/release/coyote-apple
model src/cipher.cy
```

| command | what it does |
|---|---|
| `anastasis tape` | re-emit the schedule, run it, and write `tapes/cipher.tape` in Coyote |
| `anastasis verify [tape]` | re-hash the program and certificate, re-check every claim, replay the trajectory, compare the digest |
| `anastasis demo` | fold, unfold, certify, tape, verify, render — timed end to end |
| `anastasis doctor` | check the engine, the five certificates, and the tape |
| `anastasis version` | print CLI, tape-format, engine, and model versions |

The tape binds the program hash, the certificate hash, the run
parameters, and one SHA-256 over the whole forward trajectory. It
contains no timing, so regenerating it from the same inputs is
byte-identical. `verify` re-derives the certificate from
`src/cipher.cy`, replays the schedule with `revscale --stream`, and
compares the digest against the tape. A single changed byte in the
program, the certificate, or the digest fails verification.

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

```console
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove4
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove5
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove6
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove7
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple make prove8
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
src/hp2d.cy             Phase 1: 2D HP lattice, 20 residues
src/hp3d.cy             Phase 2: 3D HP lattice, 21 residues
src/nbody.cy            Phase 4: 3x3 reversible mass-spring membrane
src/chain.cy            Phase 5: 16-bead coarse-grained polymer
src/cipher.cy           Phase 6: 3 xor-coupling tensor layers (64 lanes)
bin/anastasis           product CLI: tape, verify, demo, doctor, version
tools/gen_chain.cy      Coyote generator for src/chain.cy
tools/render.cy         Coyote-native SVG renderer
tools/tape.cy           Coyote-native tape writer
tapes/cipher.tape       program + certificate + run + trajectory digest
tests/prove*.sh         seven fail-closed harnesses
certs/*.cert.json       five certificates, 15 claims each
certs/*.enc.json        encrypted-evaluation claims (2D, 3D)
netlists/*.json         two full netlists + three manifests
docs/ANASTASIS.md       paper draft
docs/TAPE.md            tape format and offline verifier
docs/CERTIFICATE.md     certificate format
docs/THERMODYNAMICS.md  zero-garbage accounting
MEGAPLAN.md             the eight-phase plan, all landed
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
