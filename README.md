# ANASTASIS

**Run a molecule backward, and prove every bit of energy.**

ANASTASIS is the first molecular simulator whose entire trajectory is a
**compiler-derived bijection**, lowered to a **zero-garbage reversible
netlist**, and **certified offline** — written in `.cy` and running on
[`coyote-apple`](https://github.com/savageAZfck/coyote-apple).

Fold a lattice protein — 2D in Phase 1, 3D in Phase 2. Then run the
simulation backward and recover the exact starting conformation,
bit-for-bit. Not "approximately reversible" in the physics sense —
reversible *by construction*, because the compiler derived the inverse of
every step and the runtime proved `inv^N ∘ f^N = id` over the whole run.

The same primitive carries continuous dynamics: a 9-body membrane in
Phase 4 and a 16-bead coarse-grained polymer in Phase 5, both in exact
fixed point, both un-folded to the bit. Phase 6 takes it to the tensor
stratum: a `rev fn` coupling layer lowered to `CNOT`s, `x ^= F(ctx)`,
with no ancillas and no garbage.

| 2D · 20 residues · E = −8 | 3D · 21 residues · E = −12 |
|---|---|
| ![the best 2D fold](docs/fold.svg) | ![the best 3D fold](docs/fold3d.svg) |

---

## The Phase 1 result

| | |
|---|---|
| model | 2D hydrophobic–polar lattice protein, 20 residues |
| search | 200,000 reversible Monte Carlo steps, deterministic 32-bit LCG |
| final state | `pos = 147513736694`, energy `−5` |
| best state | energy `−8` |
| un-fold | initial state recovered **bit-exactly** |
| kernel | one XOR; `apply(apply(p, mv), mv) = p` |
| netlist | 4,664 `NOT`/`CNOT`/`Toffoli` gates |
| garbage | **0 bits** |
| Landauer floor | **0 J** |
| certificate | `466c736eb0e885fa`, all 15 claims held |
| offline check | `certify --check` passes on a clean machine |

The whole trajectory is a bijection because the Metropolis decision is
**recorded, not consumed**: a move packs a direction delta and an accept
bit into one integer, and the reversible kernel is one XOR. Randomness
enters the *context*; the computation stays invertible.

## The Phase 2 result

| | |
|---|---|
| model | 3D hydrophobic–polar lattice protein, 21 residues, 6 neighbours/site |
| search | 300,000 reversible Monte Carlo steps |
| final state | `pos = 199608119809560770`, energy `−7` |
| best state | energy `−12` |
| un-fold | initial 3D walk recovered **bit-exactly** |
| kernel | same XOR; 3 bits per bond, 60 bits in one `i64` |
| netlist | 4,664 `NOT`/`CNOT`/`Toffoli` gates |
| garbage | **0 bits** |
| Landauer floor | **0 J** |
| certificate | all 15 claims held |
| offline check | `certify --check` passes on a clean machine |

Phase 2 is the same primitive on a harder lattice: three dimensions, six
directions per bond, and a search space that grows by orders of magnitude,
with the identical kernel, gate count, and thermodynamic receipt.

## The Phase 3 result

| | |
|---|---|
| model | the Phase 1/2 kernel, evaluated on 128-bit labels |
| garbling | 1,026 wires · 4,664 gates · 50,936 table entries |
| forward | decodes to the plaintext result |
| backward | the tables recover every input label |
| wrong-key probes | 50,936 |
| collisions | **0** |
| claim | `faithful=true`, `inverse_labels=true` |
| offline | `enc_rev` reproduces both claims from source |

The simulator never sees the plaintext conformation. It computes on labels,
decodes the forward result, and runs the *same* gate netlist backward to
recover the input labels. The 4,664-gate circuit that proves zero garbage
is also the circuit that runs encrypted.

## The Phase 4 result

| | |
|---|---|
| model | 3×3 mass-spring membrane, 9 bodies, open boundaries |
| integrator | velocity Verlet: half kick · drift · half kick |
| force law | graph Laplacian, add/sub/shift only |
| steps | 10,000 forward, 10,000 backward |
| un-fold | initial membrane recovered **bit-exactly** |
| kernel | **3,946,682** `NOT`/`CNOT`/`Toffoli` gates |
| garbage | **0 bits** |
| Landauer floor | **0 J** |
| certificate | all 15 claims held |

![the membrane, before and after](docs/membrane.svg)

The force law is a graph Laplacian — no multiplication, no division, no
floating point — so the entire integrator lowers to reversible gates. The
membrane is kicked, drifts, kicks again, and then the compiler-derived
inverse runs the whole thing backward to the exact initial state.

## The Phase 5 result

| | |
|---|---|
| model | 16-bead coarse-grained polymer in 3D, open boundaries |
| force field | harmonic bonds · bending stiffness · optical trap |
| integrator | velocity Verlet: half kick · drift · half kick |
| steps | 10,000 forward, 10,000 backward |
| un-fold | initial chain recovered **bit-exactly** |
| kernel | **26,541,792** `NOT`/`CNOT`/`Toffoli` gates |
| garbage | **0 bits** |
| Landauer floor | **0 J** |
| generator | `tools/gen_chain.cy`, a Coyote program |
| certificate | all 15 claims held |

![the polymer, before and after](docs/chain.svg)

Phase 5 is continuous coarse-grained MD: 48 coordinates, 48 velocities,
three force terms per bead per axis, all in exact Q-format fixed point.
The force law is add/sub/shift only — harmonic bonds, a fourth-difference
bending stiffness, and a harmonic trap. The generator that emits the
scalar model is itself Coyote, so the source of truth and the tool that
writes it are the same language. The chain is kicked, drifts, kicks again,
and the inverse recovers all 96 fields to the bit.

---

## The Phase 6 result

| | |
|---|---|
| stratum | tensor `rev fn` — the coupling layer |
| model | 3 xor-coupling layers over a 64-lane vector |
| update | `v ^= F(ctx)`: CNOT only, no ancillas |
| chain | 10,000 steps forward, 10,000 backward, recovered **bit-exactly** |
| kernel | **20,480** `CNOT` gates, `Toffoli` 0 |
| garbage | **0 bits** |
| Landauer floor | **0 J** |
| lowering | `rev_emit --tensor`, a gate list per `rev fn` |
| certificate | all 15 claims held |

![the tensor rung](docs/tensor.svg)

Phase 6 is the tensor rung. A tensor `rev fn` is a bijection on the
tensor stratum: `rev fn f(state: T, ctx...) -> T`, one state thread,
pure `let`s of context, every update targeting the state. The only
reversible update on this rung is `v ^= e`, bitwise xor on the value's
bit pattern — so a body that is a sequence of `v ^= <ctx alias>` lowers
to exactly one `CNOT` per lane per bit, with no ancillas anywhere.

That is the coupling primitive a RevNet is built from, `x ^= F(ctx)`,
proved at the gate level: three layers, a 10,000-step chain, forward and
backward, all 64 lanes recovered bit-for-bit. The inverse is not
written: it is the reverse gate list, and the emitter checks that the
reversed netlist restores every wire on every round.

---

## The Phase 7 result

| | |
|---|---|
| run | **10⁶ lanes × 10⁵ steps** = 10¹¹ element-steps |
| work | **3 × 10¹¹** bitwise xors, the emitted circuit |
| live state | **4 MB** — bounded, independent of step count |
| naive tape | **400 GB** — what storing every step would cost |
| forward / inverse | **6.1 s / 6.7 s** — inverse **1.09×** forward |
| GPU forward (Metal) | **2.8 s** — 2.2× the CPU forward, checked bit-for-bit |
| throughput | **2.35 × 10¹⁰** element-xors/s, eight threads |
| parallel tapes | N independent trajectories, every one recovers |
| streaming | one SHA-256 commits to the whole trajectory |
| float MD baseline | residual **6.3 × 10⁻¹³** |
| reversible residual | **0** |
| harness | 23 checks, fail-closed |

![bounded memory at scale](docs/scale.svg)

Phase 7 is scale. The inverse of a reversible chain is the reversed
schedule, so the forward trajectory never has to be stored: at 10⁶ lanes
the live state is 4 MB no matter how many steps run, where a
store-every-step tape would need 400 GB. The native runner consumes the
exact CNOT netlist the emitter produced — it re-expands the schedule at
the model width and rejects any gate that differs — then applies the
same lane-independent xors at the requested width. Lanes split across
threads with no communication, and independent tapes run concurrently;
every tape recovers bit-exactly.

The contrast is the point. A float velocity-Verlet integrator run
forward and backward leaves a residual of order `10⁻¹³`; the reversible
circuit's residual is exactly zero, because the reverse pass is the
literal reverse of the forward gates. `revscale --stream` folds every
forward step into one running SHA-256, so a certificate can commit to a
trajectory far larger than memory.

`revscale --gpu` runs the forward pass as one Metal dispatch, one thread
per lane, and keeps the inverse on the CPU. Before the inverse runs, the
GPU result is compared against a CPU forward of the same schedule; a
single differing bit fails the run. The split is deliberate: the forward
pass is the throughput-bound half that an accelerator should own, and the
inverse is the exactness-bound half where the reversed gate list is the
proof.

---

## The Phase 8 result

ANASTASIS ships as a command you can run, a tape you can hand to someone
else, and a verifier that trusts nothing it did not recompute.

```console
$ ./bin/anastasis version
anastasis 0.8.0
tape format anastasis-tape/1
engine /Users/you/coyote-apple/target/release/coyote-apple
model src/cipher.cy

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

$ ./bin/anastasis demo
…
demo wall time: 315s (5 min 15s)
✓ demo reproduced end to end in under 10 minutes
```

| command | what it does |
|---|---|
| `anastasis tape` | re-emit the schedule, run it, and write `tapes/cipher.tape` in Coyote |
| `anastasis verify [tape]` | re-hash the program and certificate, re-check every claim, replay the trajectory, compare the digest |
| `anastasis demo` | fold, unfold, certify, tape, verify, render — timed end to end |
| `anastasis doctor` | check the engine, the five certificates, and the tape |
| `anastasis version` | print CLI, tape-format, engine, and model versions |

The tape is four hashes and one digest: the program, the certificate, the
run parameters, and the SHA-256 of the whole forward trajectory. It
contains no timing, so regenerating it from the same inputs is
byte-identical. `verify` never reads a stored verdict: it recomputes the
certificate from `src/cipher.cy` and recomputes the trajectory digest with
`revscale --stream`, then compares both against the tape. A single
changed byte in the program, the certificate, or the digest fails the
verification. The format is specified in `docs/TAPE.md`; the paper draft
is `docs/ANASTASIS.md`.

---

## The proof

Every claim below is produced by the engine, not asserted by this repo:

```console
$ coyote-apple revcheck src/hp2d.cy
revcheck — src/hp2d.cy (1 pairs, tol 0)
  ✓ apply ↔ apply_inv                    max|Δ| 0.000000
✓ pass — inv∘f = id on every rev pair

$ coyote-apple revtrain src/hp2d.cy --steps 64
revtrain — src/hp2d.cy (64 steps)
  ✓ [host] apply ↔ apply_inv   chain 64, tape 64 ctx, recovered bit-exact
  gates 4664  garbage 0 bits  Landauer 0.000e0 J
✓ pass — the training run is a bijection; the inverse recovers the initial model

$ coyote-apple rev_emit src/hp2d.cy -o netlists/hp2d.net.json
✓ rev_emit → netlists/hp2d.net.json (1 functions)
  ✓ apply gates=4664 garbage=0 landauer=0.000e0J sha256=757c40e293211468

$ coyote-apple enc_rev src/hp2d.cy
enc_rev — src/hp2d.cy
  ✓ apply · 1026 wires · 4664 gates · 50936 table entries · 128 labels
    faithful=true inverse_labels=true wrong-key probes=50936 collisions=0
✓ pass — encrypted forward and backward evaluation hold

$ coyote-apple therm src/hp2d.cy
therm — src/hp2d.cy
  gates 4664  garbage 0 bits  Landauer 0.000e0 J
✓ pass — every declared thermodynamic bound holds

$ coyote-apple rev_emit src/nbody.cy -o /tmp/nbody.net.json
✓ rev_emit → /tmp/nbody.net.json (1 functions)
  ✓ step gates=3946682 garbage=0 landauer=0.000e0J sha256=a26f28ff9019a52c

$ coyote-apple rev_emit src/chain.cy -o /tmp/chain.net.json
✓ rev_emit → /tmp/chain.net.json (1 functions)
  ✓ step gates=26541792 garbage=0 landauer=0.000e0J sha256=32d26878511c1f31

$ coyote-apple certify --check certs/hp2d.cert.json
✓ certificate verified — all claims hold
```

`tests/prove.sh` runs all of it fail-closed, including a determinism check
and a tamper test that must reject a changed byte. `tests/prove3d.sh` runs
the identical stack on `src/hp3d.cy`: same 4,664 gates, same 0 garbage
bits, same 0 J, same offline certificate. `tests/prove4.sh` runs it on
`src/nbody.cy`: 3,946,682 gates, still zero garbage, still 0 J.
`tests/prove5.sh` runs it on `src/chain.cy`: 26,541,792 gates, still zero
garbage, still 0 J.

---

## Why this is hard

Conventional molecular dynamics is time-reversible *in theory* and lossy
in practice:

- floating point is not a bijection (`x + y − y ≠ x`),
- stochastic thermostats consume entropy that is never recorded,
- checkpoints store the state instead of inverting it,
- "thermodynamically reversible" is a paper claim, not a gate-level fact.

ANASTASIS makes reversibility a **compile-time property of the program**:

1. The reversible kernel is written once. `coyote-apple` derives its
   inverse from the source (`rev_lower`) and checks it (`revck`).
2. `revcheck` proves `inv ∘ f = id` on the kernel.
3. `revtrain` proves `inv^N ∘ f^N = id` over a multi-step trajectory.
4. `rev_emit` lowers the kernel to a reversible gate netlist and verifies
   it against the reference interpreter.
5. `therm` accounts for every erased bit: zero garbage, zero Landauer cost.
6. `certify` binds source hash, trajectory, netlist, and accounting into
   one artifact that a third party re-derives offline.

No other language stack can do all six on the same program.

---

## Quickstart

Requirements: macOS on Apple silicon, Rust, and a built
[`coyote-apple`](https://github.com/savageAZfck/coyote-apple) at commit
`41ed0d9`, compiled against the proprietary `coyote-rev` language core
(branch `rev-core`) — the engine's reversible compiler (`rev_lower`,
`revck`) is not in the public MIT [`coyote`](https://github.com/savageAZfck/coyote)
repo, so the sibling checkout must be `coyote-rev`, not `coyote`.

```console
$ git clone https://github.com/savageAZfck/anastasis.git
$ cd anastasis
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple ./tests/prove.sh
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple ./tests/prove3d.sh
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple ./tests/prove4.sh
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple ./tests/prove5.sh
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple ./tests/prove6.sh
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple ./tests/prove7.sh
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple ./tests/prove8.sh
```

Fold, un-fold, and look at it:

```console
$ make render
```

`make render` runs the six models and then `tools/render.cy`, which is
itself a Coyote program. The renderer reads the run logs and writes
`docs/fold.svg`, `docs/fold3d.svg`, `docs/membrane.svg`,
`docs/chain.svg`, `docs/tensor.svg`, and `docs/scale.svg`. There is no
Python and no image library in the loop.

Regenerate the Phase 5 model from its Coyote generator:

```console
$ make gen
```

Verify the committed certificates offline:

```console
$ coyote-apple certify --check certs/hp2d.cert.json
$ coyote-apple certify --check certs/hp3d.cert.json
$ coyote-apple certify --check certs/nbody.cert.json
$ coyote-apple certify --check certs/chain.cert.json
$ coyote-apple certify --check certs/cipher.cert.json
```

---

## What's in the box

```
src/hp2d.cy             Phase 1: 2D HP lattice, 20 residues
src/hp3d.cy             Phase 2: 3D HP lattice, 21 residues
src/nbody.cy            Phase 4: 3x3 reversible mass-spring membrane
src/chain.cy            Phase 5: 16-bead coarse-grained polymer
src/cipher.cy           Phase 6: 3 xor-coupling tensor layers (64 lanes)
tests/prove.sh          fail-closed proof harness (parameterised)
tests/prove3d.sh        Phase 2 proof harness
tests/prove4.sh         Phase 4 proof harness
tests/prove5.sh         Phase 5 proof harness
tests/prove6.sh         Phase 6 proof harness
tests/prove7.sh         Phase 7 scale/streaming/parallel harness
tests/prove8.sh         Phase 8 product-surface harness (CLI, tape, verifier, demo)
tools/gen_chain.cy      Coyote generator for src/chain.cy
tools/render.cy         Coyote-native SVG renderer (2D, 3D, mesh, chain, tensor, scale)
tools/tape.cy           Coyote-native tape writer (hashes + run + digest)
bin/anastasis           product CLI: tape, verify, demo, doctor, version
tapes/cipher.tape       the Phase 8 tape (program + certificate + trajectory)
certs/hp2d.cert.json    Phase 1 certificate (all 15 claims)
certs/hp3d.cert.json    Phase 2 certificate (all 15 claims)
certs/nbody.cert.json   Phase 4 certificate (all 15 claims)
certs/chain.cert.json   Phase 5 certificate (all 15 claims)
certs/cipher.cert.json  Phase 6 certificate (all 15 claims)
certs/hp2d.enc.json     Phase 3 encrypted-evaluation claim (2D)
certs/hp3d.enc.json     Phase 3 encrypted-evaluation claim (3D)
netlists/hp2d.net.json  Phase 1 reversible netlist (4,664 gates)
netlists/hp3d.net.json  Phase 2 reversible netlist (4,664 gates)
netlists/nbody.manifest.json  Phase 4 netlist manifest (3,946,682 gates)
netlists/chain.manifest.json  Phase 5 netlist manifest (26,541,792 gates)
netlists/cipher.manifest.json Phase 6 netlist manifest (20,480 gates)
docs/THERMODYNAMICS.md  what "zero garbage" means
docs/CERTIFICATE.md     the certificate format and verify recipe
docs/TAPE.md            the tape format and offline verifier
docs/ANASTASIS.md       paper draft: the construction and the results
MEGAPLAN.md             phases 0–8
```

---

## Roadmap

| Phase | What | State |
|---|---|---|
| 0 | foundations, harness, docs | **landed** |
| 1 | 2D HP lattice protein, exact un-fold, full proof stack | **landed** |
| 2 | 3D HP lattice protein, exact un-fold, full proof stack | **landed** |
| 3 | encrypted simulation: the same kernel on 128-bit labels | **landed** |
| 4 | reversible N-body: a 9-body membrane, exact un-fold | **landed** |
| 5 | coarse-grained MD: a 16-bead polymer, exact un-fold | **landed** |
| 6 | tensor `rev fn` gate lowering, recompute-from-inverse | **landed** |
| 7 | GPU/ANE scale, parallel tapes | **landed** |
| 8 | CLI, verifier, paper, demo | **landed** |

See [`MEGAPLAN.md`](MEGAPLAN.md) for acceptance criteria.

---

## Precision

The claim is exact, and it is the whole point:

- The trajectory is a **bijection**. `apply_inv^N ∘ apply^N = id`, bit-exact.
- The netlist is **equivalent** to the interpreter on boundary vectors.
- The garbage is **zero bits**. The inverse is the reversed gate list.
- The Landauer floor is **0 J** at 300 K.
- The certificate **re-derives offline** from the source hash alone.

Nothing above is a benchmark score. Every line is a command in this repo
and a claim the engine checks.

Phase 1 is a 20-residue 2D HP lattice protein and Phase 2 is a 21-residue
3D one. That is the smallest pair that exercises every rung — kernel,
inverse, trajectory, netlist, thermodynamics, certificate — end to end,
in two and three dimensions. Phase 3 runs the same circuit on 128-bit
labels. Phase 4 is a 9-body mass-spring membrane at 3.9 million gates.
Phase 5 is a 16-bead coarse-grained polymer at 26.5 million gates.
Phase 6 is the tensor rung. The primitive does not change; the system gets
bigger.

---

## License

Source-available, same terms as `coyote-apple`. See [`LICENSE`](LICENSE).
Non-commercial use, study, audit, and modification are granted; commercial
use requires written consent.
