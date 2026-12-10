# The certificate

`certs/hp2d.cert.json`, `certs/hp3d.cert.json`,
`certs/nbody.cert.json`, `certs/chain.cert.json`, and
`certs/cipher.cert.json` are produced by

```console
$ coyote-apple certify src/hp2d.cy -o certs/hp2d.cert.json
$ coyote-apple certify src/hp3d.cy -o certs/hp3d.cert.json
$ coyote-apple certify src/nbody.cy -o certs/nbody.cert.json
$ coyote-apple certify src/chain.cy -o certs/chain.cert.json
$ coyote-apple certify src/cipher.cy -o certs/cipher.cert.json
```

and re-derived offline by

```console
$ coyote-apple certify --check certs/hp2d.cert.json
$ coyote-apple certify --check certs/hp3d.cert.json
$ coyote-apple certify --check certs/nbody.cert.json
$ coyote-apple certify --check certs/chain.cert.json
$ coyote-apple certify --check certs/cipher.cert.json
```

All five certificates have the same shape. Phase 2 binds `src/hp3d.cy`,
the 21-residue 3D run, and the same 4,664-gate / 0-garbage / 0 J netlist.
Phase 4 binds `src/nbody.cy`, the 9-body velocity-Verlet membrane, and a
3,946,682-gate netlist that is still 0 garbage bits and 0 J. Phase 5 binds
`src/chain.cy`, the 16-bead coarse-grained polymer, and a 26,541,792-gate
netlist that is still 0 garbage bits and 0 J. Phase 6 binds `src/cipher.cy`,
the 3-layer tensor `rev fn` model, and a 20,480-gate CNOT netlist that is
still 0 garbage bits and 0 J. Phase 7 does not add a new certificate shape;
it proves the same tensor certificate scales. `revscale` runs the emitted
schedule at 10⁶ lanes × 10⁵ steps with 4 MB live state, recovers
bit-exactly, and `tests/prove7.sh` checks the recovery, the streaming
digest, the bounded state, the parallel tapes, the 2× inverse bound, the
GPU/CPU agreement, and the float baseline's nonzero residual.

## Shape

```json
{
  "built": 1796777816,
  "program": "src/hp2d.cy",
  "program_sha256": "5c02406d…",
  "spec": "…",
  "toolchain": { "crate": "coyote-apple", "version": "0.1.0" },
  "verdict": "CERTIFIED",
  "claims": {
    "reversible":            { "held": true, "pairs": { "apply↔apply_inv": { "held": true, "max_diff": 0.0 } }, "tol": 0.0 },
    "reversible_training":   { "held": true, "steps": 8, "note": "inv^N ∘ f^N = id — the training run is a bijection" },
    "gate_reversible":       { "held": true, "gates": 4664, "erasure": { "garbage_bits": 0, "landauer_floor_joules": 0.0 } },
    "thermodynamic_budget":  { "held": true, "gate_measured": true },
    "translation_validation":{ "held": true },
    "parity":                { "held": true },
    "replay_determinism":    { "held": true },
    "noninterference":       { "held": true },
    "differential_privacy":  { "held": true },
    "session_types":         { "held": true },
    "encrypted_reversible":  { "held": true },
    "lineage_carrying":      { "held": true },
    "model_artifact":        { "held": true },
    "legacy_port":           { "held": true },
    "compiles":              { "held": true }
  }
}
```

## What each claim means here

| Claim | Meaning for ANASTASIS |
|---|---|
| `compiles` | the model typechecks |
| `reversible` | `apply_inv ∘ apply = id`, `max_diff = 0` |
| `reversible_training` | `apply_inv^N ∘ apply^N = id` over a multi-step chain |
| `gate_reversible` | the kernel lowers to gates; the reversed gate list returns every wire |
| `thermodynamic_budget` | `garbage_bits = 0`, Landauer floor `0 J` |
| `translation_validation` | netlist ≡ interpreter on boundary vectors |
| `parity` | CPU reference and lowered target agree |
| `replay_determinism` | the same source and seed replay identically |
| `noninterference` | declared flows hold (trivially, no secrets declared) |
| `differential_privacy` | declared mechanisms hold (trivially, none declared) |
| `session_types` | declared global type holds (trivially, none declared) |
| `encrypted_reversible` | the reversible surface is compatible with `enc_rev` |
| `lineage_carrying` | the model root carries its data lineage |
| `model_artifact` | the artifact root is well formed |
| `legacy_port` | the model is portable to the legacy backend |

## Verify recipe

1. `sha256(src/hp2d.cy) == program_sha256`. A changed byte voids the
   certificate.
2. Re-run every claim from the source; do not trust the stored booleans.
3. `certify --check` exits `0` only if the source hash matches and every
   claim re-derives.

`tests/prove.sh` adds a tamper test: it appends one comment line to a copy
of the model and requires `certify --check` to fail.

## Encrypted evaluation

`enc_rev` emits a separate claim for the same kernel on 128-bit labels
(`certs/hp2d.enc.json`, `certs/hp3d.enc.json`):

```json
{
  "name": "apply",
  "gates": 4664,
  "wires": 1026,
  "label_bits": 128,
  "table_entries": 50936,
  "faithful": true,
  "inverse_labels": true,
  "wrong_key_probes": 50936,
  "collisions": 0,
  "key_commitment": "684a5955…",
  "netlist_sha256": "757c40e2…"
}
```

The evaluator sees only labels. `faithful` means the forward pass decodes
to the plaintext result; `inverse_labels` means the backward tables recover
every input label. Zero collisions across 50,936 wrong-key probes.
