# ANASTASIS — 3D reversible folding video (annealed folder)

~61s runtime. Ship files: `demo/anastasis_hp3d.mp4` (primary) and
`demo/anastasis_hp3d.gif`.

**Hook:** "Two million steps of annealed folding on a 3D lattice.
Then run every step backward. Bit-identical at step zero. No
conformation was ever stored — the unfold needs only the move tape."

## Beats

| t | screen | voice-over (suggested) |
|---|--------|------------------------|
| 0:00–0:02 | Title — ANASTASIS | "Molecular dynamics that runs backward exactly — and proves it." |
| 0:02–0:27 | 21-bead chain (orange = hydrophobic) crumples from a straight rod into a globule; step counter and energy tick | "Two million annealed Metropolis steps on a cubic lattice — pivot, corner-flip and end moves, temperature decaying to the end. Every move is recorded as one integer on a tape." |
| ~0:22 | Hold at the best conformation found: "STEP 1,592,176 · E = −13" | "The best fold, energy minus thirteen, at step 1,592,176 — better than the stock 300k-step folder ever reaches." |
| 0:27–0:29 | Hold on final state: "2,000,000 STEPS · E = −10 · best −13" | "The chain keeps thermally wandering after that, ending at minus ten. Now unfold it." |
| 0:29–0:55 | Amber bonds; globule retraces its history back to a straight rod | "Uncall down the tape: the compiler-derived inverse of every move, in reverse order. Watch it retrace itself — through the best conformation again, on the way back." |
| 0:55–0:58 | Straight rod: "STEP 0 — BIT-IDENTICAL · recovered = 1" | "Step zero. Bit identical. No snapshot was ever taken — the program unfolded, verified it passed through its best conformation, and landed on birth." |
| end | Proof card: 2,000,000 steps there and back · max\|Δ\| 0 · 0 garbage · 4,664 gates | "ANASTASIS: reversible molecular dynamics, gates to silicon." |

## What you are looking at

- The program is `src/hp3d_anneal.cy` (Phase 2b): the hp3d reversible
  kernel (`apply`, byte-identical) with an annealed folder — mixed
  pivot/corner-flip/end moves, quadratic cooling schedule, stagnation
  kicks (first 80%), cached current energy self-checked every 100k
  steps. 2,000,000 steps, seed 123456789: best energy −13 at step
  1,592,176, final energy −10, 938,064 accepted moves. The unfold
  verifies exact passage through `best_pos` at `best_step`
  (`rewind_to_best = 1`) and then the bit-identical birth state
  (`recovered = 1`, checked in-program before anything prints).
- Snapshots for the renderer come from `tools/hp3d_anneal_video.cy`,
  a copy whose only additions are prints of the packed conformation
  every 20,000 steps (and whenever the best improves). Its
  `final_pos`, `best_pos`, energies and accepted counts match the
  stock anneal program exactly — cross-checked by diffing outputs.
  The shipped kernel remains `src/hp3d_anneal.cy` (certificates bind
  to it; the stock `src/hp3d.cy` is untouched).
- Every backward snapshot in the renderer's input is assert-equal to
  its forward twin at the same step. Renderer interpolation between
  snapshots (3 subframes) is visual smoothing only.
- Final energy is −10, best seen is −13: after step 1,592,176 the
  chain keeps thermally wandering (equal-energy plateau moves are
  always accepted), ending at −10. The unfold retraces the whole
  journey regardless, best conformation included — that is the point.

## Reproduce

```
export COYOTE=$HOME/coyote-apple/target/release/coyote-apple
$COYOTE run tools/hp3d_anneal_video.cy > /tmp/hp3d_anneal_video.out
python3 ~/anastasis-demo-tools/render_hp3d_video.py /tmp/hp3d_anneal_video.out
make prove3d_anneal   # full proof stack over the shipped kernel
```

Renderer needs Pillow, numpy, imageio + imageio-ffmpeg. Stock anneal
run takes ~213s (2M steps in the VM).

## Further showcase material in this repo

- `src/trp_cage.cy` — real FASTA sequence folded, PDB export bound
  by certificate hash (`make prove` family).
- `src/offlattice.cy` — 1L2Y C-α MD from a real PDB file in exact
  fixed point, 20,768,432 gates, rewound PDB ≡ input PDB.
- `certs/offlattice_tensor.enc.json` — both MD steps garbled under
  encryption, inverse-label recovery in ciphertext space.
- `demo/anastasis_live_take.mp4` — the no-frills live terminal take
  of the stock folder (`demo/LIVE_TAKE.md`).
