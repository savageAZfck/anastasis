# ANASTASIS

**Run a molecule backward, and prove every bit of energy.**

ANASTASIS is the first molecular simulator whose entire trajectory is a
**compiler-derived bijection**, lowered to a **zero-garbage reversible
netlist**, and **certified offline** — written in `.cy` and running on
[`coyote-apple`](https://github.com/savageAZfck/coyote-apple).

Fold a 20-residue lattice protein. Then run the simulation backward and
recover the exact starting conformation, bit-for-bit. Not "approximately
reversible" in the physics sense — reversible *by construction*, because
the compiler derived the inverse of every step and the runtime proved
`inv^N ∘ f^N = id` over the whole run.

![the best fold](docs/fold.svg)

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

$ coyote-apple therm src/hp2d.cy
therm — src/hp2d.cy
  gates 4664  garbage 0 bits  Landauer 0.000e0 J
✓ pass — every declared thermodynamic bound holds

$ coyote-apple certify --check certs/hp2d.cert.json
✓ certificate verified — all claims hold
```

`tests/prove.sh` runs all of it fail-closed, including a determinism check
and a tamper test that must reject a changed byte.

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
`c12b8a2`.

```console
$ git clone https://github.com/savageAZfck/anastasis.git
$ cd anastasis
$ COYOTE=$HOME/coyote-apple/target/release/coyote-apple ./tests/prove.sh
```

Fold, un-fold, and look at it:

```console
$ coyote-apple run src/hp2d.cy --cpu > run.txt
$ python3 tools/render.py --in run.txt --which best --out docs/fold.svg
$ python3 tools/render.py --in run.txt --which best --ascii
```

Verify the committed certificate offline:

```console
$ coyote-apple certify --check certs/hp2d.cert.json
```

---

## What's in the box

```
src/hp2d.cy             the Phase 1 model: kernel, energy, fold, un-fold
tests/prove.sh          fail-closed proof harness (9 gates + tamper test)
tools/render.py         SVG / ASCII contact-map renderer
certs/hp2d.cert.json    committed certificate (all 15 claims)
netlists/hp2d.net.json  committed reversible netlist (4,664 gates)
docs/THERMODYNAMICS.md  what "zero garbage" means
docs/CERTIFICATE.md     the certificate format and verify recipe
MEGAPLAN.md             phases 0–8
```

---

## Roadmap

| Phase | What | State |
|---|---|---|
| 0 | foundations, harness, CI, docs | **landed** |
| 1 | 2D HP lattice protein, exact un-fold, full proof stack | **landed** |
| 2 | 3D HP lattice, benchmarks, energy landscape | next |
| 3 | reversible N-body, un-explode a galaxy | planned |
| 4 | encrypted simulation (`enc_rev`) | planned |
| 5 | coarse-grained MD, Q-format fixed point | planned |
| 6 | tensor `rev fn` gate lowering, recompute-from-inverse | planned |
| 7 | GPU/ANE scale, parallel tapes | planned |
| 8 | CLI, verifier, paper, demo | planned |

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

Phase 1 is a 20-residue HP lattice protein because that is the smallest
system that exercises every rung — kernel, inverse, trajectory, netlist,
thermodynamics, certificate — end to end. Phase 2 is 3D. Phase 3 is
N-body. Phase 5 is continuous coarse-grained MD. Phase 6 is the tensor
rung. The primitive does not change; the system gets bigger.

---

## License

Source-available, same terms as `coyote-apple`. See [`LICENSE`](LICENSE).
Non-commercial use, study, audit, and modification are granted; commercial
use requires written consent.
