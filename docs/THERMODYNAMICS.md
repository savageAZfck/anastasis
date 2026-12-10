# Thermodynamics

## Landauer's principle

Every irreversible bit operation that erases information dissipates at
least

```
E ≥ k_B · T · ln 2
```

At `T = 300 K` that is `2.87 × 10⁻²¹ J` per erased bit. Reversible
computing avoids the tax by never erasing: every intermediate value is
uncomputed by running its inverse.

ANASTASIS reports two numbers per program:

- **garbage bits** — information left behind at the end of the forward
  pass that the inverse does not consume.
- **Landauer floor** — `garbage_bits · k_B · T · ln 2`.

For Phase 1 both are zero: the kernel is an involution, the tape is the
context of the trajectory, and the inverse consumes every bit it produced.
Phase 2 has the same receipt on a 3D lattice. Phase 4 carries the same
result to 3,946,682 gates: the velocity-Verlet membrane still leaves zero
garbage, because every intermediate is uncomputed by the derived inverse.
Phase 5 carries it to 26,541,792 gates: the 16-bead polymer still leaves
zero garbage, for the same reason. Phase 6 carries it to the tensor
stratum: 20,480 `CNOT` gates across three `rev fn` layers, still zero
garbage — the tensor rung has no ancillas at all. Phase 7 multiplies the
same schedule to 10⁶ lanes × 10⁵ steps — 3 × 10¹¹ xors — and the live
state stays at 4 MB, because the inverse is the reversed schedule and no
trajectory is stored. The reversible residual remains exactly zero; a
float velocity-Verlet baseline over the same step count leaves
`6.3 × 10⁻¹³`.

## What `rev_emit` actually proves

`rev_emit` lowers the `rev host fn` to a netlist of `NOT`, `CNOT`, and
`Toffoli` gates (`rev_emit --tensor` lowers a tensor `rev fn` to `CNOT`
only), then:

1. runs the netlist and the reference interpreter on boundary vectors and
   requires identical output (`xlate`),
2. reverses the gate list and requires every wire — including ancillas —
   to return to its initial value,
3. counts the wires that do not return: those are the garbage bits.

Because the inverse is the reversed gate list, no extra gates are added.
The netlist for `apply` has 4,664 gates and 0 garbage bits; the netlist for
the membrane `step` has 3,946,682 gates and still 0 garbage bits; the
netlist for the polymer `step` has 26,541,792 gates and still 0 garbage
bits; the three tensor layers total 20,480 `CNOT`s and 0 garbage bits.

## Reading the number

The Landauer number is the exact logical floor for the emitted netlist:
`garbage_bits × k_B × T × ln 2`. With zero garbage it is zero. Adiabatic
silicon adds leakage, clocking, and interconnect on top of the floor; the
floor itself is what the circuit makes possible, and ANASTASIS hits it.

The netlist is correct, reversible, and garbage-free by construction: the
inverse is the reversed gate list, so no gate is added and no wire is left
behind.

## Why the kernel is an involution

```
apply(p, mv) = p XOR (accept ? delta : 0)
```

XOR is its own inverse, and `mv` is fixed context. So

```
apply(apply(p, mv), mv) = p
```

The Metropolis decision is made *outside* the kernel and written into
`mv`. That is the whole trick: the simulation's randomness becomes part of
the recorded input, so the computation stays a bijection. Un-folding is
replaying the tape backward.
