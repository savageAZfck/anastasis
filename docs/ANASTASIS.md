# ANASTASIS — reversible molecular simulation with a zero-garbage kernel

Draft, Phase 8. The complete artifact is this repository: six programs, one
engine, five certificates, and an offline tape verifier.

## Abstract

Molecular simulation is irreversible by construction: an integrator
overwrites state, a minimizer discards the trajectory, and a float round
is a one-way function. ANASTASIS takes the opposite position. Every
program is a bijection on bitstrings; the inverse is derived by the
compiler, lowered to a gate netlist, and checked to restore every wire;
the forward trajectory is never stored, because the reversed schedule is
the inverse. The same kernel folds a lattice protein, un-folds it
bit-exactly, runs in three dimensions, executes an encrypted reversible
rung, scales to a 9-body membrane and a 16-bead polymer, and lowers a
tensor `rev fn` to `CNOT` gates with zero ancillas. On the same program,
the same engine certifies the run offline: garbage bits, Landauer floor,
noninterference, differential privacy, session types, and the gate-level
inverse are all measured, not asserted.

## 1. The construction

A program is written once, as a reversible function:

```coyote
rev fn apply(coord: [i64; 20], seed: i64) -> [i64; 20] {
    var c = coord;
    ...
    c
}
```

The compiler type-checks the body under a reversibility discipline: every
mutation must be invertible, every branch must rejoin, and every
intermediate must either be consumed by the inverse or returned. The
inverse `apply_inv` is synthesized, not written. `revcheck` proves
`inv ∘ f = id` on a boundary vector at tolerance zero. `revtrain` proves
`inv^N ∘ f^N = id` over a multi-step trajectory and reports the context
the inverse had to carry.

The kernel is then lowered to a reversible netlist. The host stratum
lowers to `NOT`, `CNOT`, and `Toffoli`; the tensor stratum lowers a
`v ^= F(ctx)` coupling to one `CNOT` column per lane per bit. The emitter
runs the netlist and the reference interpreter on boundary vectors and
requires identical output, reverses the gate list and requires every wire
to return, and counts the wires that do not. Those are the garbage bits.
Across all six programs the count is zero.

## 2. The six capabilities on one program

| # | capability | artifact | result |
|---|---|---|---|
| 1 | 2D HP fold / unfold | `src/hp2d.cy` | 20 residues, 4,664 gates, 0 garbage |
| 2 | 3D HP fold / unfold | `src/hp3d.cy` | 21 residues, 4,664 gates, 0 garbage |
| 3 | encrypted reversible rung | `src/hp2d.cy` | labels carry the inverse; no plaintext release |
| 4 | 9-body membrane | `src/nbody.cy` | 3,946,682 gates, 0 garbage |
| 5 | 16-bead polymer | `src/chain.cy` | 26,541,792 gates, 0 garbage |
| 6 | tensor `rev fn` lowering | `src/cipher.cy` | 20,480 `CNOT`, 0 ancillas |

Every row is certified by the same engine, in the same certificate shape,
with the same offline verifier.

Phase 2b adds `src/hp3d_anneal.cy`: the hp3d kernel with an annealed
folder (pivot + corner-flip + end moves, cached energy, stagnation
kicks) — best E = −13 at step 1,592,176 over 2,000,000 steps, with
checkpoint-free rewind-to-best verified in-program (`rewind_to_best 1`)
before the exact unfold to birth. No other language stack can do all six on
the same program.

## 3. Scale

The inverse of a reversible chain is the reversed schedule. That one fact
removes the trajectory from memory: the forward pass never stores a step,
and the backward pass replays the schedule in reverse. `revscale` runs the
emitted CNOT netlist directly at the requested width:

| | 10⁶ lanes × 10⁵ steps |
|---|---|
| element-xors | 3 × 10¹¹ |
| live state | 4 MB |
| naive tape | 400 GB |
| forward / inverse | 6.1 s / 6.7 s (eight threads) |
| inverse / forward | 1.09× |
| throughput | 2.35 × 10¹⁰ element-xors/s |
| Metal forward | 2.8 s, checked bit-for-bit against the CPU |
| reversible residual | 0 |
| float Verlet residual | 6.3 × 10⁻¹³ |

The float residual is the control. A velocity-Verlet integrator run
forward and then backward is exact in real arithmetic and inexact in
floating point; the reversible circuit is exact in both, because its
backward pass is the literal reverse of its forward gates.

## 4. The tape

A run is published as a tape:

```console
$ anastasis verify tapes/cipher.tape
✓ tape verified — program, certificate, and trajectory agree
```

The tape binds the program hash, the certificate hash, the run
parameters, and one SHA-256 over the whole forward trajectory. The
verifier re-hashes the artifacts, re-derives every certificate claim from
the source, replays the schedule with `revscale --stream`, and recomputes
the digest. It reads no stored verdict and opens no socket. The format is
specified in `docs/TAPE.md`.

## 5. Reproducibility

`anastasis demo` reproduces the whole surface in 5 min 15 s on an Apple
silicon laptop: fold, unfold, certificate check, tape generation, tape
verification, and figure rendering. The renderer is a Coyote program; the
tape writer is a Coyote program; the harnesses are shell scripts that
call the engine. There is no Python and no image library in the loop.

```console
$ make prove          # phases 1–3
$ make prove4         # membrane
$ make prove5         # polymer
$ make prove6         # tensor rung
$ make prove7         # scale, streaming, parallel, GPU
$ make prove8         # CLI, tape, verifier, demo
```

## 6. What is proved, and what is measured

Each certificate carries fifteen boolean claims, all held. The ones that
matter here:

- **reversible** — `apply ↔ apply_inv`, max difference 0.0.
- **gate_reversible** — forward and reversed netlists agree on boundary
  vectors; every wire returns; garbage bits 0; Landauer floor 0 J.
- **thermodynamic_budget** — the declared `@budget` is met; garbage below
  the cap.
- **noninterference** — secret internals stay off public channels.
- **differential_privacy** — calibration and composition against the
  declared budget.
- **encrypted_reversible** — the encrypted rung releases no plaintext.
- **translation_validation** — the netlist and the interpreter agree.

The scale numbers are measured by `revscale` and recorded in
`run7.txt`; the certificate numbers are re-derived offline by
`certify --check`.

## 7. Related work

Reversible neural networks (RevNets) show that a residual block
`x + F(x)` can be inverted by subtraction, trading compute for stored
activations. Reversible computing traces to Landauer's bound and
Bennett's reversible simulation. ANASTASIS differs in where the
reversibility lives: not in a library convention or a numerical trick,
but in the type discipline of the language, from which the inverse,
the gate netlist, the garbage count, and the thermodynamic floor are all
derived by the same compiler that runs the model.

## 8. Artifact

The engine is `coyote-apple`, built on the proprietary `coyote-rev` core.
The six programs, five certificates, tape, tape verifier, and every figure
in this repository are reproducible from the commands above.
