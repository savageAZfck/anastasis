# ANASTASIS — 3D reversible folding video

~40s runtime. Ship files: `demo/anastasis_hp3d.mp4` (primary) and
`demo/anastasis_hp3d.gif`.

**Hook:** "300,000 steps of Metropolis folding on a 3D lattice. Then
run every step backward. Bit-identical at step zero. No conformation
was ever stored — the unfold needs only the move tape."

## Beats

| t | screen | voice-over (suggested) |
|---|--------|------------------------|
| 0:00–0:02 | Title — ANASTASIS | "Molecular dynamics that runs backward exactly — and proves it." |
| 0:02–0:19 | 21-bead chain (orange = hydrophobic) crumples from a straight rod into a globule; step counter and energy tick | "300,000 Metropolis steps on a cubic lattice. Every accepted move is recorded as one integer on a tape." |
| ~0:08 | Hold: "STEP 85,180 — best conformation found · E = −12" | "The best fold, energy minus twelve, found at step 85,180." |
| 0:19–0:21 | Hold on final state: "300,000 steps · E = −7 · best −12" | "The chain keeps thermally wandering after that, ending at minus seven. Now unfold it." |
| 0:21–0:38 | Amber bonds; globule retraces its history back to a straight rod | "Uncall down the tape. The compiler-derived inverse of every move, in reverse order. Watch it retrace itself." |
| 0:38–0:40 | Straight rod: "STEP 0 — BIT-IDENTICAL · recovered = 1" | "Step zero. Bit identical. No snapshot was ever taken — the kernel stores one packed integer and a tape of moves." |
| end | Proof card: 300,000 steps · max\|Δ\| 0 · 0 garbage · 4,664 gates | "ANASTASIS: reversible molecular dynamics, gates to silicon." |

## What you are looking at

- The program is `src/hp3d.cy` (Phase 2): 21 residues, conformation
  packed in one i64 (3 bits per bond), Metropolis folding for 300,000
  steps (82,069 accepted), then exact unfold by replaying the move
  tape backward through `uncall apply`. `recovered = 1` is checked
  inside the program before anything prints.
- Snapshots for the renderer come from `tools/hp3d_video.cy`, a copy
  whose only additions are prints of the packed conformation every
  5,000 steps (and whenever the best energy improves). Its
  `final_pos`, `best_pos`, energies and accepted count match the
  stock program exactly — cross-checked by diffing the outputs.
  The shipped kernel remains `src/hp3d.cy` (certificates bind to it).
- Every backward snapshot in the renderer's input is assert-equal to
  its forward twin at the same step. Renderer interpolation between
  snapshots (3 subframes) is visual smoothing only.
- Final energy is −7, best seen is −12: after step 85,180 the chain
  keeps thermally wandering (Metropolis at fixed temperature), so the
  endpoint is not the optimum. The unfold retraces the whole journey
  regardless — that is the point of the demo.

## Reproduce

```
export COYOTE=$HOME/coyote-apple/target/release/coyote-apple
$COYOTE run tools/hp3d_video.cy > /tmp/hp3d_video.out
python3 demo/render_hp3d_video.py /tmp/hp3d_video.out
```

Renderer needs Pillow, numpy, imageio + imageio-ffmpeg. Stock run
takes ~110s (300k steps × energy evaluations in the VM).

## Further showcase material in this repo

- `src/trp_cage.cy` — real FASTA sequence folded, PDB export bound
  by certificate hash (`make prove` family).
- `src/offlattice.cy` — 1L2Y C-α MD from a real PDB file in exact
  fixed point, 20,768,432 gates, rewound PDB ≡ input PDB.
- `certs/offlattice_tensor.enc.json` — both MD steps garbled under
  encryption, inverse-label recovery in ciphertext space.
