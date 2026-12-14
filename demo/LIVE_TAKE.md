# ANASTASIS — live terminal take (the scientists' cut)

`demo/anastasis_live_take.mp4` (~32s) + `.gif`. This is a genuine
recording of a real terminal session: a PTY was spawned in this repo,
real commands were typed into a real zsh, and the stock program ran
unmodified. The renderer reconstructs the terminal screen from the
captured byte stream. Every character of program output in the video
is verbatim.

Playback compression, labeled on screen with a TIMELAPSE badge
whenever active: the 113s fold/unfold compute runs at 10x (an elapsed
ticker visible in the take shows the real seconds passing), and idle
gaps (the ~226s certificate re-derivation) at 20x. Real session:
346.6s. Nothing else is sped up, edited, or synthesized.

## What happens in the take

1. `./bin/anastasis version` — v0.18.0, engine path, model inventory.
2. `sed -n '13,23p' src/hp3d.cy` — the reversible kernel on screen:
   `rev host fn apply` with its dual-branch `fi`. The inverse is
   derived from this, never written.
3. `time $COYOTE run src/hp3d.cy` — the stock Phase-2 program:
   300,000 Metropolis steps (82,069 accepted), full unfold built into
   the run, exits 1 (`recovered = 1` is checked inside the program
   before it prints). Output: final/best energies (−7 / −12) and all
   21 final + best coordinates. Wall time printed by `time` itself:
   1:52.90.
4. `$COYOTE revcheck src/hp3d.cy` — `apply ↔ apply_inv`, `max|Δ| 0`,
   `inv ∘ f = id`.
5. `$COYOTE rev_emit src/hp3d.cy | grep ...` — gate netlist verdict:
   `"gates": 4664`, `"garbage_bits_max": 0`,
   `"landauer_floor_joules": 0.0`, `"verdict": "pass"`.
6. `$COYOTE certify --check certs/hp3d.cert.json` — offline
   re-derivation of every certificate claim: `certificate verified —
   all claims hold`.
7. Verdict lines + reproduce pointer (`./bin/anastasis demo`).

## Reproduce the take

```
python3 ~/anastasis-demo-tools/record_anastasis_take.py     # ~6 min real time, writes /tmp/take_events.json
python3 ~/anastasis-demo-tools/render_live_take.py           # renders demo/anastasis_live_take.mp4/.gif
```

The recorder drives zsh over a PTY and detects command completion by
the prompt-redraw sequence, so outputs cannot be truncated by timing
guesses. The recorder and renderer live outside the repository
(`~/anastasis-demo-tools/`) because the repo tracks no Python files
(enforced by prove9); the shipped artifacts are the `.mp4`/`.gif`
files checked in beside this doc. The renderer implements a
minimal terminal emulator (SGR colors, CR overwrites for the ticker,
scroll) and the timelapse mapping described above.

## Companion pieces

- `demo/anastasis_hp3d.mp4` — the narrated 3D visualization cut
  (`demo/VIDEO.md`): same trajectory, ball-and-stick render.
- `tools/hp3d_video.cy` — snapshot-printing copy used only for the
  visualization cut; outputs cross-checked equal to stock.
