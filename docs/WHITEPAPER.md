# ANASTASIS: Bit-Exact Reversible Molecular Dynamics — Scalar, Tensor, Silicon, and Encrypted

**Author:** Adam Clark
**Date:** December 2026
**Version:** anastasis v0.15.1 (post-hardening), built on `coyote-apple`
**Repositories:** `savageAZfck/anastasis` (public, source-available proprietary); engine profile `savageAZfck/coyote-apple` (public, source-available proprietary); reversible language extensions in the private `savageAZfck/coyote-rev` tree (see §11)

---

## Abstract

We present ANASTASIS, a molecular-dynamics and protein-folding system in which every simulation step is a *compiler-derived bijection* implemented in exact integer arithmetic. Forward trajectories and their inverses are the same gate netlist traversed in opposite directions: after any number of steps, applying the derived inverse returns the initial conformation bit-for-bit (`max|Δ| = 0.000000` in the reference evaluator), with no checkpoints, no stored trajectory, and no stored inverse. All reversible kernels lower to NOT/CNOT/Toffoli netlists with **zero garbage bits** and a **0 J Landauer floor** at 300 K. The system spans discrete HP-lattice folding, coarse-grained polymers, a reversible tensor coupling layer, FASTA- and PDB-ingested protein models, off-lattice fixed-point molecular dynamics from a real experimental structure (1L2Y), a packed-tensor form of the same force field (I64 safetensors parameters), direct execution of the tensor step on the Apple Neural Engine via dense incidence matmuls, encrypted (Yao-garbled) evaluation of the exact MD steps with inverse recovery in ciphertext space, and a first-class static-shape **i64 tensor reversible rung** in which the tensor kernel itself — not a scalar fallback — lowers to zero-garbage gates. Every claim is backed by fail-closed, offline-reproducible harnesses (695 enumerated checks), proof-carrying certificates with fifteen claims, and tamper-evident tapes. There is no floating point, square root, division, variable multiplier, or clamp in any reversible kernel, and no Python or external scientific library anywhere in the tree.

**Keywords:** reversible computing, molecular dynamics, Landauer principle, fixed-point arithmetic, gate-level verification, Yao garbling, Apple Neural Engine, protein folding

---

## 1. Introduction

Molecular simulation is, in practice, irreversible twice over. First, IEEE-754 floating-point arithmetic is not a bijection: rounding discards low-order bits at every operation, so a forward–backward round trip in double precision leaves a residual of order 10⁻¹³ even for a perfectly time-symmetric integrator. Second, the standard remedy — checkpointing — trades the problem for storage: a long trajectory must be stored to be rewound at all. Both costs are artifacts of representation, not of physics. The equations we integrate (harmonic bonds, elastic networks, lattice Hamiltonians) are linear or piecewise-linear and time-symmetric; it is the arithmetic that destroys information.

ANASTASIS removes the representation problem by construction. Dynamics are written in a reversible stratum of the Coyote language (`rev fn` on tensors, `rev host fn` on scalar/struct state) where the compiler *requires* bijectivity: a single state thread seeded by identity, updates restricted to `+=`, `-=`, `^=` with right-hand sides independent of the updated variable (the Janus no-self-reference rule), and no control flow except dual-branch reversible conditionals. The inverse program is *derived* by the compiler (`rev_lower`) — it is never hand-written — and proven by execution (`revcheck`: `inv∘f = id`) and at gate level (`rev_emit`: the reversed gate list restores every wire). Because every gate is self-inverse and ancillas are uncomputed (Bennett's trick, applied systematically), the thermodynamic accounting is exact: **garbage_bits = 0**, Landauer floor **0 J**.

This paper documents the system as it stands at v0.15.1: what it computes, how each stratum proves its claims, what was measured, and — equally important — where the honest limits are (§9), including two platform findings that shaped the design (the CoreML scheduler's refusal to place skinny fp32 matmuls on the Neural Engine, solved by direct HWX execution; and the previous absence of an integer tensor rung, solved by building one).

The headline results:

- **Exact rewind at every scale.** 200,000-step lattice folds, 2,000-step off-lattice MD from a real PDB structure, 10⁶-lane × 10⁵-step tensor streams — all recover their initial conditions bit-for-bit.
- **Real structures in.** FASTA sequences and experimental PDB coordinates are ingested with fail-closed validation (including garbage-coordinate rejection) and quantized exactly (milli-ångström integers).
- **One force field, four executions.** The 87-term elastic network over 1L2Y runs as (i) a scalar reversible kernel (20,768,432 gates), (ii) a flat tensor kernel over packed safetensors parameters proven bitwise identical, (iii) dense incidence matmuls executing directly on the Apple Neural Engine (HWX/e5rt, no CoreML), and (iv) pure i64 tensor `rev fn`s lowered directly to 14,652,740 zero-garbage gates — plus Yao-garbled encrypted evaluation of both structures' steps with 0 wrong-key collisions in 341,762,152 probes.
- **Bounded memory by reversibility.** Because the inverse is recomputation, live state is the current configuration only: 4 MB for a 10⁶ × 10⁵-step tensor stream whose naive tape would be 400 GB.

## 2. Background

**Reversible computation.** Bennett (1973) showed that any computation can be embedded in a reversible one at the cost of history space, and Landauer (1961) tied bit erasure to a minimum heat dissipation of *kT* ln 2 per erased bit. Fredkin & Toffoli (1982) established NOT/CNOT/Toffoli as a universal conservative gate basis. The practical programming model used here descends from Janus (Lutz & Derby; Yokoyama et al.): reversible updates `x += e` are invertible for fixed `e`; reversible conditionals must assert their exit condition; procedure inversion is call reversal. ANASTASIS's host language, Coyote, implements this lineage with a checker (`revck`) that makes irreversible programs unrepresentable rather than merely discouraged, and derives inverses mechanically (`rev_lower`): reverse the statement order, flip each update (`+=`↔`-=`), keep `^=` and swaps, swap branch roles at reversible conditionals.

**Why fixed point.** Floating-point addition is not invertible (rounding depends on the result), and floating-point multiplication/division are worse. Integer addition modulo 2⁶⁴, subtraction, xor, and shifts by constants *are* invertible given the other operand. If the physics can be expressed with a linear force law and shift-gain coefficients (powers of two), the entire integrator is exact integer arithmetic and the inverse is subtraction. Sections 5–7 show that the force fields used here — harmonic elastic networks, HP lattice energies, mass-spring systems — have exactly this shape. Quantities are milli-ångström integers (10⁻³ Å) for coordinates; velocities share the scale; the drift is an arithmetic right shift by 5 (a `dt` of 1/32 in scaled units, folded into the shift).

**Gate-level semantics.** `rev_emit` lowers reversible bodies to the {NOT, CNOT, Toffoli} basis over 64-bit wires (mod-2⁶⁴ arithmetic), with adder circuits whose carry ancillas are computed, consumed, and uncomputed — every ancilla returns to zero, so garbage is measured, not assumed: the harness simulates the netlist against the reference evaluator over deterministic rounds and requires the reversed gate list to restore every wire, then counts set ancilla wires at forward exit. `therm` reports the same accounting with the Landauer floor `E = G · k_B · T · ln 2` at 300 K.

**Encrypted reversible evaluation.** Yao's garbled circuits (1986) assign each wire version two 128-bit labels; each gate becomes one-time-pad table entries encrypted under input labels. Because every gate here is self-inverse, a backward table set garbles the same circuit in reverse: evaluating backward recovers the *input labels* exactly. The evaluator therefore never sees plaintext bits in either direction, and a wrong key succeeds with negligible probability — measured here exhaustively over all table entries.

## 3. Architecture

ANASTASIS is a set of programs in Coyote (`.cy`) driven by a POSIX-shell CLI (`bin/anastasis`) over the `coyote-apple` engine. The engine pipeline is uniform:

```
.cy source ──► revck (bijectivity) ──► typeck (programs + derived inverses)
            └► revcheck  (inv∘f = id by execution, max|Δ|)
            ├─► rev_emit (NOT/CNOT/Toffoli netlist, reverse-restoration proof)
            ├─► therm    (garbage bits + Landauer floor)
            ├─► enc_rev  (Yao garbling of the netlist; label-space inverse)
            └─► certify  (15-claim proof-carrying certificate)
```

Three reversible strata are used, each where it is exact:

1. **Scalar/struct stratum (`rev host fn`).** State is a struct of i64 fields (e.g. 120 fields for 20 residues × (x,y,z,vx,vy,vz)); each field gets one `var` seeded from the state argument; updates may read *other* state vars. This is the gate-proven stratum for the off-lattice kernels (20.77M gates, 0 garbage).
2. **Tensor stratum (`rev fn`).** Single state thread over a static-shape tensor; updates are whole-tensor `+=`/`-=`/`^=`; lets are pure functions of context and frozen params. Originally float-lane xor-coupling (the Phase-6 cipher: 20,480 CNOTs, 0 ancillas); since v0.15.1 there is a first-class **i64 tensor rung** (§6.3) — elementwise ops, const multiplication/division, and frozen-param matmul — lowering directly to zero-garbage gates.
3. **Encrypted stratum.** The gate netlist of a scalar-stratum kernel is garbled (Yao); forward and backward tables are both produced, so evaluation and inversion happen entirely on labels (§7).

Around the kernels sit generators (Coyote programs that emit models from normalized inputs), a native safetensors emitter (`write_safetensors_i64`, an engine builtin since v0.15.1), a Rust graph builder for the direct-ANE formulation (§6.2), and fail-closed harnesses (`tests/prove*.sh`, 695 enumerated checks) that re-derive every artifact and reject tampering.

## 4. Discrete models: lattice folding, membranes, polymers

**HP lattice proteins (`hp2d`, `hp3d`).** The hydrophobic-polar model on 2D/3D cubic lattices, driven by reversible Metropolis Monte Carlo: each move packs its direction delta and accept/reject decision into the move integer so the transition is a lossless xor involution (`apply(apply(p, mv), mv) = p`). Measured: 200,000 steps to E = −8 (2D, 20 residues) and 300,000 steps to E = −12 (3D, 21 residues), both rewinding bit-exactly at 4,664 gates, 0 garbage.

**Trp-cage from FASTA (`trp_cage`).** A real 20-residue FASTA sequence is validated residue-by-residue against the 20-letter IUPAC alphabet, mapped to the HP alphabet, and emitted as a reversible 3D model generalized to 21 bonds per i64 word (the 42-residue amyloid-β example exercises the two-word path). Folded and rewound PDB structures are exported bound to the certificate by SHA-256.

**Continuous coarse-grained systems (`nbody`, `chain`).** A 9-body mass-spring membrane (10,000 forward + 10,000 backward steps, 3,946,682 gates) and a 16-bead polymer with harmonic bonds, bending stiffness, and an optical trap (26,541,792 gates), both zero-garbage.

**Tensor coupling layer (`cipher`).** Three xor-coupling `rev fn` layers over 64 fp16 lanes lower to 20,480 CNOTs with zero Toffolis and zero ancillas — the tensor rung's existence proof that preceded the i64 extension.

## 5. Off-lattice molecular dynamics in exact fixed point

### 5.1 Ingestion and quantization

`anastasis import-pdb` parses an experimental PDB file (model 1, chain A), extracts the C-α trace, and quantizes coordinates to milli-ångström integers (`scale_milli 1000`). Validation is fail-closed and named: missing file, unknown residue, non-monotonic residue numbers, missing model, short chain, missing chain, FASTA mismatches — and, since the v0.15 hardening pass, garbage coordinate fields (`bad_coordinate` rather than a silent zero). The 1L2Y example (20 residues, sequence `NLYIQWLKDGGPSSGRPPPS`) has no coordinate on the 3.8 Å lattice, i.e. it is genuinely off-lattice.

### 5.2 Force field

The force field is a harmonic elastic network with four term families — 19 bonds (rest: input direction rescaled to 3.8 Å), 18 bond-angle restraints (input 1–3 separations), 17 dihedral restraints (input 1–4 separations), and 33 HP/MJ-weighted contacts (pairs within 8 Å; hydrophobic–hydrophobic contacts contract to 88% of input separation, all others to 96%): 87 spring terms total. Every term contributes an equal-and-opposite impulse `±g·(r_j − r_i − r0)` with shift gains g ∈ {−2, −2, −1, −1} (shl 2, shl 2, shl 1, shl 1). Linearity is the whole design: forces are linear in positions, symmetric, and free of branches, so each half-kick inverts by subtraction and the gate lowering needs no multiplier, divider, or clamp.

### 5.3 Integrator

Velocity Verlet in Q-format: half-kick (`v += F(x)`), drift (`x += v >> 5`, arithmetic shift with sign-fill correction `(shr(v,5) − shl(shr(v,63),59))` on the scalar stratum; floor division by 32 on the tensor stratum), half-kick at the new positions. The scalar kernel `rev host fn step(st: Off) -> Off` carries 120 i64 fields. There is no `*`, `/`, `sqrt`, float, or clamp token in the kernel body — the harness extracts the kernel text and scans for exactly those tokens.

### 5.4 Measured behavior

Over 2,000 forward + 2,000 inverse steps the fixed-point energy descends 7,675 → 5,564, all 20 C-α atoms move, every covalent bond remains within 3.3–4.4 Å, and the rewound PDB reproduces 1L2Y model 1 coordinate-for-coordinate. `revcheck` reports `max|Δ| 0.000000`; `rev_emit` lowers the step to **20,768,432 gates with 0 garbage bits** and 0 J Landauer floor; the host tape (`tapes/offlattice.tape`) re-derives offline and rejects tampering of digest, program hash, and certificate hash.

## 6. Tensor forms, silicon execution, and the i64 rung

### 6.1 Packed-tensor form

The identical force field is emitted in tensor layout: term tensors `rest [87×3]`, `pairs [87×2]`, `types [87]`, `g gains [4]` packed as **I64 safetensors** (native emission via the `write_safetensors_i64` engine builtin since v0.15.1; previously a POSIX-sh packer, deleted — emission is byte-identical either way). The flat tensor kernel (`force_t`/`step_t`/`unstep_t`) integrates `[pos(60) | vel(60)]` term-by-term over the packed tensors; its inverse recomputes each force from the positions it acts on (Bennett reconputation). The model proves the two layouts bitwise identical over 16 steps (`tensor_equiv_max_delta 0`, energy 7,675 → 4,649), and payloads are decoded and summed back against the source data in the harness (rest Σ=171186, pairs Σ=1592, types Σ=151, gains Σ=−6) — shapes alone are never trusted.

### 6.2 Direct Neural Engine execution (dense incidence matmuls)

The tensor step compiles to two HWX graphs (`models/hwx/graph_{a,b}.mil` + fp16 blobs, emitted by the Rust builder `tools/ane_build` on mil_spec) that execute **directly on the Apple Neural Engine via e5rt — no CoreML anywhere in the loop**. The formulation is dense linear algebra, the shape the ANE accepts:

```
D  = G @ pos                  G[k,i] = −1, G[k,j] = +1   (displacements)
fc = gain · (D − rest)                                     (per-term power-of-two gains)
F  = S @ fc                 S = −Gᵀ                        (scatter-accumulation)
v1 = vel + F;  p2 = pos + (v1 >> 5 floor);  v2 = v1 + F(p2)
```

12 ops total, no gather/scatter. Exactness on fp16 tensor cores is structural, by chunk splitting: positions decompose as `16·hi16 + lo` (|lo| ≤ 8, |D_hi| ≤ 1500) and impulses as `1024·c1 + 32·d1 + d0` (|d0|,|d1| ≤ 16, |S@c1| ≤ 1750) — every ANE operand and output is an integer below fp16's exact ceiling of 2048, recombined host-side in exact i64. Contraction dims are zero-padded to the ≥32 conv1x1 template regime HWX requires (measured: unpadded Cin=20 is rejected by the template). Domain is asserted per step (|pos| ≤ 12000, |fc| ≤ 128000; measured maxima on this trajectory: |state| 10198, partial force sum 2712). The ANE trajectory matches the Coyote reference bit-for-bit at batch 1 and across 256 batch lanes (all lanes asserted identical; 16,384 graph executions in 9.6 s).

*Platform finding (measured, §9):* CoreML's scheduler places even an 84M-MAC skinny `[87×20]@[20×49152]` matmul 100% on CPU, while a balanced 512³ fp16 matmul places 100% on ANE — placement is shape-gated, and MD shapes (K=20) never qualify. The HWX path has no scheduler: the ANE executes the matmuls by construction.

### 6.3 First-class i64 tensor reversible rung

Until v0.15.1, the tensor stratum was float-lane xor-coupling only, and exact MD lived on the scalar stratum. The i64 rung closes that gap in the engines:

- **Language:** `DType::I64` end to end (parser, typeck, program formation). Previously `i64[...]` parsed as a generic dtype variable and tensor rev fns over i64 silently formed no program.
- **Evaluation:** checked i64 lane arithmetic with fail-closed exact-domain guards (|v| ≤ 2²⁴ integral lanes; floor division = arithmetic shift); param operands transposed from `[N,K]` storage to declared order in matmul and elementwise ops; **no f16 rounding for I64 params** (the generic load path previously rounded 3135 → 3136 — caught by this audit and fixed in both vm and evaluator).
- **revck class:** i64 tensor bodies must stay in the statically lowerable class — elementwise add/sub/and/or, multiplication/division only by constants (literal or frozen param), matmul only by a frozen param matrix, const shifts. Indexing, tensor×tensor multiplication, user-function calls, transposes, and float literals are rejected with named diagnostics. Stores remain banned by the general v1 discipline, so bijectivity stays statically provable.
- **Gate lowering (`rev_emit` i64 tensor pass):** each element is a 64-wire two's-complement lane; elementwise expressions become per-lane adder/shift circuits reusing the scalar `Circuit` machinery; frozen-param matmul becomes const-coefficient shift-adds; every expression is Bennett-uncomputed after consumption and let blocks uncompute at exit. Verification simulates 128 deterministic rounds against the reference evaluator, requires reverse-gate restoration, and *errors* if any garbage wire is set at forward exit.

The real 20-residue kernel as `rev fn`s over `i64[20, 3]` tensors (`src/offlattice_tensor_rev.cy`: `kick` = S@(gain·(G@pos−rest)) accumulation, `drift` = floor-divide by 32) lowers to **kick 14,561,120 + drift 91,620 = 14,652,740 gates, garbage_bits = 0, Landauer 0 J**, with `revcheck` exact on both pairs and a composed Verlet trajectory bit-identical to the independent reference. A `zeros_i64` host constructor and native safetensors emission (`write_safetensors_i64`, storage-order transposed) complete the loop: `.cy` programs now emit their own binary parameters.

## 7. Encrypted reversible evaluation

Both MD steps (20-residue: 1,577,984 wires, 20,768,432 gates; 12-residue: 843,520 wires, 11,102,636 gates) are garbled with Yao's protocol: two 128-bit labels per wire version and one-time-pad tables per gate (222,760,632 + 119,001,520 entries). Forward evaluation is faithful (decodes to the plaintext step on every sampled output field) and backward evaluation recovers every initial label identically — inversion entirely in ciphertext space. All 341,762,152 entries are probed with a wrong key: **zero** decrypt to a valid label. Keys derive deterministically from the netlists; commitments (`key_commitment`, `netlist_sha256`) are committed in `certs/offlattice_tensor{,12}.enc.json` and re-derived by the harness. This substantiates the `encrypted_reversible` claim both kernel certificates carry.

## 8. Scale

Reversibility removes the trajectory from memory: the forward pass stores nothing, and the backward pass replays the schedule in reverse. The tensor runner (`revscale`) consumes the emitted CNOT schedule, re-expands it at model width (rejecting any differing gate), splits lanes across threads, and streams one SHA-256 over the whole trajectory: **10⁶ lanes × 10⁵ steps = 3 × 10¹¹ element-xors, 6.1 s forward / 6.7 s inverse (ratio 1.09×) on eight threads, 4 MB live state** against a 400 GB naive tape; the one-dispatch Metal forward runs 2.8 s and is checked bit-for-bit against CPU before inverting. A float velocity-Verlet baseline leaves a 6.3 × 10⁻¹³ round-trip residual; the reversible circuit leaves exactly zero.

## 9. Limitations and honest negatives

- **Evaluator domain.** The reference evaluator stores tensor lanes as f32; i64 tensor evaluation is therefore exact only inside |v| ≤ 2²⁴, enforced fail-closed (diagnostics, never silent rounding). Gate lowering itself is exact 64-bit; the bound applies to *evaluation*, and every shipped trajectory sits orders of magnitude inside it (max partial sum 2,712).
- **ANE placement is shape-gated.** Through CoreML, skinny MD matmuls (K=20) place 100% on CPU at every size tried (21M and 84M MAC measured), while balanced 512³ fp16 matmuls place on ANE. The shipped silicon path therefore bypasses CoreML entirely (direct HWX/e5rt execution, §6.2); its cost is split-chunk emulation (5 matmuls per force evaluation instead of 2) and sequential batch lanes.
- **revck class false positives.** The i64 class is deliberately narrow: aliasing a param through a let (`let g2 = gainp; g2 * x`) is rejected even though it is safe, because constancy must be syntactically obvious. Fail-closed by design; the kernel writes params directly.
- **fp16 chunking cost.** ANE execution trades ~2.5× matmul count for exactness; acceptable at MD graph sizes, but a native fp32/int ANE path would be preferable if the hardware exposes one.
- **Engine availability.** The reversible language extensions (i64 rung, native emission) live in the private `coyote-rev` dirty tree; the public MIT `coyote` repository is rev-free by construction and public `coyote-apple` carries the gate/encryption passes. All anastasis artifacts (models, safetensors, certificates, garblings, netlist hashes) are published so every numeric claim can be checked against the artifacts themselves (§11).

## 10. Discussion: what this means

**Simulation as bijection.** The usual contract of an MD code is approximate agreement with a reference trajectory. ANASTASIS replaces it with an identity: the inverse is not an approximation of backward integration, it is the same circuit read backward. `inv^N ∘ f^N = id` holds at the gate level, which makes *rewind* a verification act rather than a numerical hope — the rewound PDB either matches the input coordinate-for-coordinate or the proof has failed loudly.

**Thermodynamics made accounting-exact.** Landauer's principle is usually a floor argued in principle. Here erasure is a countable property of a produced netlist: ancilla wires set at forward exit, measured by simulation, are zero on every certified model, so the floor is 0 J *by construction*, not by estimate. Uncomputation (Bennett's trick, mechanized) is what makes this affordable: scratch is computed, consumed, and reversed, costing gates and time but no erasure.

**Memory from reversibility, not from storage.** Because the past is recomputable from the present, bounded memory is a theorem of the method, not a tuning parameter: live state is the current configuration at any step count (4 MB at 10¹¹ operations). Checkpointing strategies in conventional codes exist precisely because their arithmetic cannot do this.

**Encryption composes with reversibility.** Garbling a reversible circuit yields something stronger than encrypted evaluation of a function: the *inverse* also exists in ciphertext space, with the same tables read backward. Simulation-as-a-service therefore need not expose states in either direction, and wrong-key soundness is measured exhaustively (341M probes), not sampled.

**Silicon without schedulers.** The ANE result is a reminder that accelerator "support" is a scheduling decision layered over hardware capability. Direct HWX emission removes the layer: the same dense formulation that a scheduler strands on CPU executes on the Neural Engine by construction, at exact-integer fidelity through chunk splitting. The formulation (incidence matmuls) is the durable contribution; the placement machinery is replaceable.

**Reproducibility as artifact integrity.** Every claim in this paper re-derives from committed artifacts: byte-identical regeneration (`cmp` on models, data, safetensors), payload decode-and-sum, gate counts from two independent paths (scalar and tensor passes agree where they overlap), and certificates whose fifteen claims are re-checked offline. The harnesses are fail-closed throughout — including the adversarial cases (garbage tokens, malformed coordinates, class bypass attempts, batch-0, tampered tapes), each added permanently after the audit that found it.

## 11. Reproducibility and availability

- **ANASTASIS (this system):** `github.com/savageAZfck/anastasis`, tag `v0.15.1` (+ README correction on `main`). 695 enumerated checks across `tests/prove*.sh` (lattice 25+20+24, tensor lowering 25, scale 23, CLI/tape 21, FASTA 86, PDB MD 108, tensor form 91, silicon 37, second structure 94, encrypted MD 51, i64 rung 90; the `prove3d` lattice stack is exercised additionally via `make prove3d`).
- **Engine profile:** `github.com/savageAZfck/coyote-apple` (public) — revcheck, rev_emit (scalar + tensor + i64 passes), therm, enc_rev, certify, revscale.
- **Language:** `github.com/savageAZfck/coyote` (public MIT) is intentionally rev-free. Reversible extensions (revck/rev_lower, i64 rung, native binary emission) live in the private `coyote-rev` dirty tree (`rev-core` branch); the published artifacts above (gate netlist hashes, certificates, garbling commitments, safetensors payloads) allow every numeric claim in this paper to be verified against the artifacts without engine source access, and `coyote-apple`'s public passes re-derive the gate-level claims from the emitted models.
- **Silicon graphs:** `models/hwx/graph_{a,b}.mil` + fp16 blobs (committed); builder `tools/ane_build` (Rust, mil_spec `compile_graph`/e5rt).
- **Requirements:** `coyote-apple` binary (`COYOTE` env or PATH); macOS with a Neural Engine for the direct-ANE harness; Rust + mil_spec checkout for the graph builder. No network, no Python, no external runtime dependencies in any deliverable.

## References

1. Bennett, C. H. "Logically Reversible Computation." *IBM Journal of Research and Development* 17(6), 1973.
2. Landauer, R. "Irreversibility and Heat Generation in the Computing Process." *IBM Journal of Research and Development* 5(3), 1961.
3. Fredkin, E., & Toffoli, T. "Conservative Logic." *Scientific American* 247(6), 1982.
4. Yao, A. C. "How to Generate and Exchange Secrets." *Proc. 27th IEEE FOCS*, 1986. (Garbled circuits.)
5. Lutz, R., & Derby, J. "Janus: A Time-Reversible Language." (Reversible programming lineage.)
6. Yokoyama, T., et al. Work on the reversible language-family semantics and reversible compilation.
7. Clark, A. *Coyote-Apple Whitepaper*; *Mil-Spec Whitepaper*; *Bad Apple Whitepaper*. Companion system papers for the engine profile, the ML-package toolchain, and the silicon execution stack.
8. Clark, A. *ANASTASIS Repository* — `github.com/savageAZfck/anastasis`, tags v0.11.0–v0.15.1. All models, generators, safetensors, certificates, garblings, and harnesses cited herein.

---

*ANASTASIS v0.15.1 — "The code is the claim. The tape is the proof."*
