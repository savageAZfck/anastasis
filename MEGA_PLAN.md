# ANASTASIS mega-plan — build everything, in phases, pushed per phase

Rule: no Python prototyping (Coyote builds are the prototype; Python
only for mechanical codegen/rendering/testing utilities). No shortcuts:
each phase lands verified (run + proofs where applicable), then commits
and pushes. When all phases complete: redo READMEs/docs and rewrite the
whitepaper in ~/Documents (new versioned file).

## P0 — hp3d_anneal completion (anastasis)
- [x] src/hp3d_anneal.cy: mixed moves + annealing, best E=-13 @1,592,176,
      rewind_to_best verified, recovered=1 (Coyote prototype in
      coyote-apple/examples, canonical copy in anastasis/src)
- [x] revcheck max|Δ|=0; rev_emit 4,664 gates / 0 garbage (SHA = stock hp3d)
- [x] certs/hp3d_anneal.cert.json generated + --check holds
- [x] therm pass; netlists/hp3d_anneal.net.json emitted
- [x] Makefile family (prove3d_anneal, cert/run/emit/therm/verify3d_anneal),
      README row, docs/ANASTASIS.md note
- [x] showcase video re-rendered from annealed trajectory (demo/)
- [x] tests/prove3d_anneal.sh full pass (29/29)
- [x] run3d_anneal.txt artifact; anastasis commit + push (d422daa)

## P1 — DONE (7093061) Ballistic computer (coyote-apple)
Fredkin-Toffoli conservative logic as a reversible lattice gas:
head-on collision rotation, diagonal move, doubled-state bijection,
uncall rewind. Verify: roundtrip, ball-count conservation, designed
collision event. Video. Commit + push coyote-apple.

## P2 — DONE (608a9e1) Reversible-Mind capstone (coyote-apple)
REVERSIBLE.md Phase 8: coupling-block transformer mind trained by a
rev host fn optimizer step; 10k-step episode uncalled to bit-identical
birth weights; revcheck + gate count; tamper beat; video. Commit + push.

## P3 — DONE (2d606e9) Adiabatic simulator (coyote-apple Rust)
`coyote-apple adiabatic <netlist.json>`: power-clock energy-recovery
simulation over real rev_emit netlists; recovery factors vs clock
period; Ice-River-class comparison (1.77x/1.41x published). Commit + push.

## P4 — DONE (anastasis e9e57a6) Greener-style reversible FF training (anastasis)
Reverse-time adjoint gradients for elastic-network gains via uncall
replay (constant memory), verified against finite differences in
Coyote; training loop itself uncallable. Harness + cert. Commit + push.

## P5 — DONE (6c9dd99) DONE Blind trajectory service (anastasis + coyote-apple)
Garbled multi-step MD trajectory via enc_rev: labels-only forward,
label-space unlearn, signed result. Certify. Commit + push.

## P6 — DONE (f446ae6) Counterfactual fork-replay (anastasis, eidolon-replay crate)
Fork tape at step k under altered force constant; replay; signed
divergence certificate. Commit + push.

## P7 — DONE (this commit) Tape v2, manifests, signing (anastasis tools/)
flight_tape witness bundles for new tapes; manitou manifests for
safetensors/HWX blobs; touchstone-identity Secure-Enclave signing of
cert/tapes. Commit + push.

## P8 — Published mil crates (anastasis tools/ane_build) — DONE (c6fe970)
Replace absolute-path mil_infer dep with crates.io mil_infer; rebuild;
HWX graphs byte-match; mil_lint/mil_verify wired into harness.
Commit + push.

## P9 — DONE Mesh witness + on-chip ANE training (anastasis/coyote-apple)
kola-witness two-process tape notarization demo; one ANE-resident
force-parameter update via mil_spec mutable weights. Commit + push.

## P10 — DONE Docs redo (final)
README.md (anastasis) + coyote-apple README refresh; docs/ updates;
whitepaper v4 in ~/Documents covering P0-P9 with measured numbers.
Commit + push. Desktop copies of all videos.

## P11 — Production biomedicine engine — DONE
Sequence-derived FF (universal bonds; i,i+2 rests from residue identity;
i,i+3 / i,i+4 rests from Chou-Fasman helix and proline-rich PPII windows;
excluded-volume core; soft inner wall; bounded shell attraction weighted by
the Ding-Buldyrev-Dokholyan motif set — hydrophobic burial on the Eisenberg
scale, aromatic-aromatic, aromatic-proline, salt bridges), Andersen tape
thermostat, blind fold + refinement + ensemble with exact per-phase rewind.

Measured (tools/efield.rs reference lab, tools/score.rs scoring):
* blind fold from an extended chain, 20 independent 150k-step trajectories,
  7000 -> 0 mÅ/s Andersen schedule. Selection protocol v2 (top-5 by
  fold_energy -> max MIYS960102 contact score): shipped fold **2.258 Å**
  Kabsch, native-contact **F1 0.676** (pure energy ranking picks the
  2.906 Å fold); 5/20 trajectories reach the native basin (<= 3.05 Å)
* the force field's own ground state (15k-step sigma=0 quench from
  native) is 2.43 Å from the deposited model — the coarse-grained
  resolution floor, not a folding failure
* refinement from a 1.28 Å decoy converges into that same ground state
  (2.48 Å), i.e. the native basin is attracting
* MJ provenance FIXED: MIYS960101/960102 embedded in tools/ff.rs from
  AAindex3 (GenomeNet DBGET, PMID 8604144), cross-checked vs tcren
  MJ1996 csv (205/210 identical; 5 variant pairs documented). MJ in
  the force driver REJECTED by measurement (0/16 hits); i2-alpha
  5.4 A (floor 1.99 A, hits 2/20) and bond 3.85 A (floor 2.15 A, hits
  1/20) likewise rejected — floor levers trade against sampling
* decoy discrimination: the deposited model ranks below **all 210 decoys**
  (rank 0/210; Pearson(E, RMSD) 0.916 over 1.0-5.3 Å decoys)
* corr = 0 diagnosed (1L2Y zeroed B-factors; integer overflow fixed in the
  correlation helper)

prove_prod 21/21 (pins updated to measured values). md_step gate-unsupported
documented (variable products/divisions); revcheck Δ0 and a 64-step revtrain
chain recovered bit-exact. Generator: tools/gen_prod.rs (Rust), engine:
src/prod_md.cy; single source of truth for the force field: tools/ff.rs.


## P12 — Pre-registered blind multi-target validation — DONE (measured, fails verbatim)

Cryptographic lock `manifests/prereg_p12.json` @112d9dc (SHA-256 of
ff/gen_prod/efield/score) committed BEFORE fetching 1T8J/1UAO. Frozen
protocol v2 (20 seeds 123456789+k*7919, 150k steps sigma 7000->0,
top-5 by energy -> max MIYS960102). Sequence-only engines (FASTA in,
zero native coords in .cy; PDB mode byte-identical verified).

| target | pick | Kabsch | F1 | hits<=3.5A | floor | decoy |
|---|---|---|---|---|---|---|
| 1UAO 10aa | 123551817 | 2.803 A | 0.476 | 13/20 | 1.374 A | 0/210 |
| 1T8J 22aa* | 123599331 | 5.626 A | 0.540 | 0/20 | 3.436 A | 0/210 |
| 1VII 36aa | 123583493 | 5.850 A | 0.457 | 0/20 | 4.463 A | 0/210 |

*1T8J deposited CA trace missing D-Pro (6.33 A gap) — deviation recorded.
1VII previously exposed under docs/BLIND_VALIDATION.md (disclosed in manifest).
Verdict vs pre-declared criteria (pick <=3.5 A & F1>=0.60 on >=2/3): NOT MET.
Discrimination 0/210 on all three; revcheck D0 + exact rewind on all picks.
Failure mode = scaling: floor/hit-rate degrade with n. prove_prereg pins
hashes + selected-seed metrics fail-closed.
