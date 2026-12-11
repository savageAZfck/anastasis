# The tape

A tape is the smallest artifact that lets someone else re-derive a run
without trusting the machine that produced it. It binds four things:

1. the program source, by SHA-256;
2. the certificate, by SHA-256;
3. the exclusions of the run (function, lanes, steps, live state);
4. one SHA-256 over the whole forward trajectory.

Nothing in a tape is a timing or a wall-clock stamp, so regenerating a
tape from the same inputs is byte-identical.

## Shape

```json
{
  "format": "anastasis-tape/1",
  "program": "src/cipher.cy",
  "program_sha256": "19ea7c9f7a4bf22db83f11cf946b44a5b9236967424a9fca1072725ebe48f67f",
  "certificate": "certs/cipher.cert.json",
  "certificate_sha256": "5bdf854cf0569091edd6528304eedc4595ff50390290bf0749a917185d89f73a",
  "run": {
    "mode": "revscale",
    "function": "coupling",
    "lanes": 1000000,
    "steps": 10000,
    "state_bytes": 4000000,
    "naive_tape_bytes": 40000000000,
    "recovered": true
  },
  "digest": {
    "algorithm": "sha256",
    "scope": "forward trajectory",
    "value": "e899590cd8682dc99c8ee6721a7b43b539f7e26e3d5e40825569056968db2f46"
  }
}
```

The committed tape is `tapes/cipher.tape`.

## How it is written

`anastasis tape` runs the emitted schedule and then `tools/tape.cy`:

```console
$ coyote-apple revscale src/cipher.cy --lanes 1000000 --steps 10000 \
    --threads 8 --stream > run7.txt
$ coyote-apple run tools/tape.cy --cpu
```

`tools/tape.cy` is a Coyote program. It reads the program, the
certificate, and the run log, hashes the first two with the engine's
`sha256` primitive, and writes `tapes/cipher.tape`. There is no Python
and no external tool in the path.

## How it is verified

```console
$ anastasis verify tapes/cipher.tape
```

The verifier performs five independent checks:

1. **format** — the tape declares `anastasis-tape/1`.
2. **program hash** — `sha256(src/cipher.cy)` equals `program_sha256`.
3. **certificate hash** — `sha256(certs/cipher.cert.json)` equals
   `certificate_sha256`.
4. **certificate** — `coyote-apple certify --check` re-derives every
   claim from the program and requires all of them to hold.
5. **trajectory** — `coyote-apple revscale --stream` replays the run,
   requires bit-exact recovery, requires the live state to equal
   `state_bytes`, and requires its streaming digest to equal `digest.value`.

Any changed byte — in the source, the certificate, or the digest — fails
the verifier. A stored verdict is never read.

The verifier is offline: it opens no socket and downloads nothing. It
needs only the engine binary, the program, the certificate, and the tape.

## Host mode (Phase 9)

Tensor models (`rev fn`) replay through `revscale --stream`. A host model
(`main`) replays by re-running the program and committing only to the
model's own trajectory, between explicit markers:

```json
{
  "run": {
    "mode": "host",
    "function": "main",
    "residues": 20,
    "steps": 100000,
    "recovered": true
  },
  "digest": {
    "algorithm": "sha256",
    "scope": "model stdout: forward fold and bit-exact rewind",
    "value": "25e5250e8ad77bca5a996aa90a50d831be79856be0bf3eb2bdebf5ac22dfe6f4"
  }
}
```

The writer is `tools/tape_host.cy`; the committed tape is
`tapes/trp_cage.tape`. The model prints `anastasis_begin` before its
trajectory and `anastasis_end` after it. The verifier re-runs `main` and
recomputes `sha256` over exactly those lines, so engine chatter, progress
messages, or witness lines cannot enter the digest. `verify` still checks
the program hash, the certificate hash, and every certificate claim
before it replays anything.

## Why the digest is the right commitment

The forward trajectory of a `steps`-long run is `steps × lanes` words. At
10⁶ lanes and 10⁴ steps that is 40 GB, which is why a store-every-step
tape is not the artifact. `revscale --stream` folds each step into one
running SHA-256 as it is produced, so the tape commits to the whole
trajectory in 32 bytes while the verifier holds one step (4 MB) at a
time. The digest is reproducible because the seed and the schedule are
fixed by the tape's run parameters.

The inverse is the reversed schedule, so the verifier does not need the
stored trajectory to check recovery: `revscale` runs forward, reverses
the gate list, runs backward, and compares against the initial state bit
for bit.
