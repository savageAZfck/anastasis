#!/usr/bin/env bash
# ANASTASIS — Phase 20 proof harness (spatial hash + multi-node mesh shards).
#
# Proves, fail-closed:
#   1. deterministic exact-integer spatial-hash cell lists in
#      src/spatial_hash.cy scale to 100,001 atoms;
#   2. a 64-atom chain and 12 sampled atoms of the 100,001-atom complex
#      match brute-force neighbour counts exactly;
#   3. the probe count is far below the O(N^2) brute-force operation count;
#   4. revcheck max|Δ| = 0.000000 on the two-shard cluster_step boundary
#      kernel, with uncall rewind recovering bit-exactly;
#   5. tools/gen_spatial.rs regenerates src/mesh_shard.cy and
#      models/spatial_shard.safetensors byte-identically;
#   6. two real coyote-apple meshnodes serve the mesh fn shards; both
#      nodes return outputs bit-identical to local evaluation, with
#      cross-boundary sensitivity and boundary link checks;
#   7. signed witness tapes: both witness logs are merged into a
#      witness journal exchange (incl. tamper detection) and a signed
#      manifest verifies clean, then rejects a tampered copy;
#   8. the ranknode wire surface is present and no Python is used.
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

COYOTE="${COYOTE:-}"
if [ -z "$COYOTE" ] || ! command -v "$COYOTE" >/dev/null 2>&1; then
  if command -v coyote-apple >/dev/null 2>&1; then
    COYOTE="$(command -v coyote-apple)"
  elif [ -x "$HOME/coyote-apple/target/release/coyote-apple" ]; then
    COYOTE="$HOME/coyote-apple/target/release/coyote-apple"
  else
    echo "error: coyote-apple not found. Set COYOTE=/path/to/coyote-apple" >&2
    exit 2
  fi
fi
export COYOTE
export PATH="$(dirname "$COYOTE"):$HOME/.cargo/bin:$PATH"

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis_mesh.XXXXXX")"
NODE_PIDS=""
cleanup() {
  for p in $NODE_PIDS; do kill "$p" 2>/dev/null || true; done
  rm -rf "$TMP"
}
trap cleanup EXIT

PASS=0
FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

ok_if() {
  local label="$1"; shift
  if "$@" >/dev/null 2>&1; then ok "$label"; else bad "$label"; fi
}

contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -14 "$3" >&2 || true; fi
}

echo "anastasis — Phase 20 harness (spatial hash + multi-node mesh shards)"
echo "engine: $COYOTE"

# --- 1. spatial-hash model ----------------------------------------------------
"$COYOTE" check src/spatial_hash.cy >"$TMP/check_spatial.log" 2>&1
if [ $? -eq 0 ]; then ok "src/spatial_hash.cy typechecks"; else bad "src/spatial_hash.cy failed to typecheck"; tail -12 "$TMP/check_spatial.log" >&2 || true; fi
contains "the hash uses a 4,096 mA cell" 'print("cell_size", 4096)' src/spatial_hash.cy
contains "the hash uses a 65,536-bucket table" 'print("hash_table", 65536)' src/spatial_hash.cy
contains "the reversible kernel is a rev host fn" "rev host fn cluster_step" src/spatial_hash.cy
contains "the rewind uses uncall" "uncall cluster_step(ms)" src/spatial_hash.cy

"$COYOTE" run src/spatial_hash.cy --cpu >"$TMP/run1.log" 2>&1
if [ $? -eq 0 ]; then ok "the spatial-hash model runs"; else bad "the spatial-hash model failed to run"; tail -14 "$TMP/run1.log" >&2 || true; fi
"$COYOTE" run src/spatial_hash.cy --cpu >"$TMP/run2.log" 2>&1
if cmp -s "$TMP/run1.log" "$TMP/run2.log"; then ok "the spatial-hash output is deterministic (two runs identical)"; else bad "the spatial-hash output is not deterministic"; fi

contains "the small chain has 64 atoms" "small_atoms 64" "$TMP/run1.log"
contains "the small chain hashes to the brute-force pair count" "small_match 1" "$TMP/run1.log"
contains "the complex has 100,001 atoms" "atoms 100001" "$TMP/run1.log"
contains "all 100,001 atoms are in cell lists" "cell_lists 100001" "$TMP/run1.log"
contains "the sampled atoms all match brute force" "sample_mismatch 0" "$TMP/run1.log"
contains "12 sample atoms were checked" "sample_checked 12" "$TMP/run1.log"
contains "the reversible cluster recovers bit-exactly" "recovered 1" "$TMP/run1.log"
contains "the spatial-hash run succeeds" "result ok" "$TMP/run1.log"
contains "the fail-closed aggregate is verified" "verified 1" "$TMP/run1.log"
sh_pairs="$(awk '$1 == "small_hash_pairs" { print $2; exit }' "$TMP/run1.log")"
sb_pairs="$(awk '$1 == "small_brute_pairs" { print $2; exit }' "$TMP/run1.log")"
if [ -n "$sh_pairs" ] && [ "$sh_pairs" = "$sb_pairs" ] && [ "$sh_pairs" -gt 0 ]; then
  ok "small-chain hash pairs ($sh_pairs) equal brute-force pairs"
else
  bad "small-chain hash/brute-force pairs differ ($sh_pairs vs $sb_pairs)"
fi
hash_pairs="$(awk '$1 == "hash_pairs" { print $2; exit }' "$TMP/run1.log")"
probes="$(awk '$1 == "hash_probes" { print $2; exit }' "$TMP/run1.log")"
brute_ops="$(awk '$1 == "brute_force_ops" { print $2; exit }' "$TMP/run1.log")"
if [ -n "$hash_pairs" ] && [ "$hash_pairs" -gt 0 ]; then
  ok "the 100,001-atom complex finds $hash_pairs non-bonded pairs"
else
  bad "the 100,001-atom complex found no pairs"
fi
if [ -n "$probes" ] && [ -n "$brute_ops" ] && [ "$brute_ops" = "5000050000" ] && [ $((probes * 100)) -lt "$brute_ops" ]; then
  ok "hash probes $probes are <1% of $brute_ops brute-force ops"
else
  bad "hash probe scaling check failed (probes=$probes brute_ops=$brute_ops)"
fi

# --- 2. reversibility of the cross-shard kernel --------------------------------
"$COYOTE" revcheck src/spatial_hash.cy >"$TMP/revcheck.log" 2>&1
if [ $? -eq 0 ]; then ok "revcheck passes on src/spatial_hash.cy"; else bad "revcheck failed on src/spatial_hash.cy"; tail -10 "$TMP/revcheck.log" >&2 || true; fi
contains "cluster_step max|Δ| = 0.000000" "max|Δ| 0.000000" "$TMP/revcheck.log"
contains "cluster_step inverse is the identity" "inv∘f = id on every rev pair" "$TMP/revcheck.log"

# --- 3. generator reproducibility ---------------------------------------------
if rustc -O tools/gen_spatial.rs -o "$TMP/gen_spatial" >"$TMP/gen_build.log" 2>&1; then
  ok "tools/gen_spatial.rs builds clean"
else
  bad "tools/gen_spatial.rs failed to build"
  tail -20 "$TMP/gen_build.log" >&2 || true
fi
mkdir -p "$TMP/genroot/models" "$TMP/genroot/src"
if (cd "$TMP/genroot" && "$TMP/gen_spatial") >"$TMP/gen.log" 2>&1; then
  ok "tools/gen_spatial.rs emits shard artifacts"
else
  bad "tools/gen_spatial.rs failed to emit"
  tail -12 "$TMP/gen.log" >&2 || true
fi
contains "the generator proves the matrix is reversible" "matrix_reversible 1" "$TMP/gen.log"
contains "the generator expects boundary sensitivity 1" "boundary_sensitivity_expected 1" "$TMP/gen.log"
if cmp -s "$TMP/genroot/src/mesh_shard.cy" src/mesh_shard.cy; then
  ok "src/mesh_shard.cy regenerates byte-identically"
else
  bad "src/mesh_shard.cy differs from the generator output"
fi
if cmp -s "$TMP/genroot/models/spatial_shard.safetensors" models/spatial_shard.safetensors; then
  ok "models/spatial_shard.safetensors regenerates byte-identically"
else
  bad "models/spatial_shard.safetensors differs from the generator output"
fi

# --- 4. local mesh kernel + parity --------------------------------------------
"$COYOTE" check src/mesh_shard.cy >"$TMP/check_mesh.log" 2>&1
if [ $? -eq 0 ]; then ok "src/mesh_shard.cy typechecks"; else bad "src/mesh_shard.cy failed to typecheck"; tail -10 "$TMP/check_mesh.log" >&2 || true; fi
contains "the mesh shard declares shard_step" "mesh fn shard_step" src/mesh_shard.cy
contains "the mesh shard declares shard_inv" "mesh fn shard_inv" src/mesh_shard.cy
"$COYOTE" run src/mesh_shard.cy --cpu >"$TMP/mesh_local.log" 2>&1
if [ $? -eq 0 ]; then ok "the mesh shard runs locally (--cpu)"; else bad "the mesh shard failed locally"; tail -12 "$TMP/mesh_local.log" >&2 || true; fi
contains "the mesh step is boundary-sensitive" "boundary_sensitivity 1" "$TMP/mesh_local.log"
contains "the shard boundary lanes link both shards" "boundary_linked 1" "$TMP/mesh_local.log"
contains "the local mesh shard rewinds bit-exactly" "recovered 1" "$TMP/mesh_local.log"
contains "the local mesh shard is verified" "verified 1" "$TMP/mesh_local.log"
contains "the local mesh shard succeeds" "result ok" "$TMP/mesh_local.log"
grep -E '^(final|final_b|boundary|recovered|verified)' "$TMP/mesh_local.log" >"$TMP/mesh_local_state.txt"

# --- 5. two meshnodes over the Bad Apple wire ---------------------------------
export COYOTE_MESH_KEY="anastasis-spatial-mesh-key-32b!!"
export COYOTE_MESH_ENC=1
BASE_PORTS=$((20000 + ($$ % 20000)))
PORT_A="$BASE_PORTS"
PORT_B="$((BASE_PORTS + 1))"
"$COYOTE" meshnode --listen "127.0.0.1:$PORT_A" >"$TMP/meshnode_a.log" 2>&1 &
NODE_PIDS="$NODE_PIDS $!"
"$COYOTE" meshnode --listen "127.0.0.1:$PORT_B" >"$TMP/meshnode_b.log" 2>&1 &
NODE_PIDS="$NODE_PIDS $!"
sleep 1
if grep -q "meshnode listening on 127.0.0.1:$PORT_A" "$TMP/meshnode_a.log"; then
  ok "meshnode A listens on 127.0.0.1:$PORT_A"
else
  bad "meshnode A did not start"
  tail -10 "$TMP/meshnode_a.log" >&2 || true
fi
if grep -q "meshnode listening on 127.0.0.1:$PORT_B" "$TMP/meshnode_b.log"; then
  ok "meshnode B listens on 127.0.0.1:$PORT_B"
else
  bad "meshnode B did not start"
  tail -10 "$TMP/meshnode_b.log" >&2 || true
fi

COYOTE_MESH_HOST="127.0.0.1:$PORT_A" "$COYOTE" run src/mesh_shard.cy -o "$TMP/node_a_build" >"$TMP/mesh_a_remote.log" 2>&1
if [ $? -eq 0 ]; then ok "mesh shard executes on meshnode A"; else bad "mesh shard failed on meshnode A"; tail -14 "$TMP/mesh_a_remote.log" >&2 || true; fi
COYOTE_MESH_HOST="127.0.0.1:$PORT_B" "$COYOTE" run src/mesh_shard.cy -o "$TMP/node_b_build" >"$TMP/mesh_b_remote.log" 2>&1
if [ $? -eq 0 ]; then ok "mesh shard executes on meshnode B"; else bad "mesh shard failed on meshnode B"; tail -14 "$TMP/mesh_b_remote.log" >&2 || true; fi
contains "node A returns result ok" "result ok" "$TMP/mesh_a_remote.log"
contains "node B returns result ok" "result ok" "$TMP/mesh_b_remote.log"
contains "node A reports boundary sensitivity" "boundary_sensitivity 1" "$TMP/mesh_a_remote.log"
contains "node B reports bit-exact recovery" "recovered 1" "$TMP/mesh_b_remote.log"
grep -E '^(final|final_b|boundary|recovered|verified)' "$TMP/mesh_a_remote.log" >"$TMP/mesh_a_state.txt"
grep -E '^(final|final_b|boundary|recovered|verified)' "$TMP/mesh_b_remote.log" >"$TMP/mesh_b_state.txt"
if cmp -s "$TMP/mesh_local_state.txt" "$TMP/mesh_a_state.txt"; then
  ok "meshnode A state is bit-identical to local evaluation"
else
  bad "meshnode A state differs from local evaluation"
  diff "$TMP/mesh_local_state.txt" "$TMP/mesh_a_state.txt" | head -8 >&2 || true
fi
if cmp -s "$TMP/mesh_local_state.txt" "$TMP/mesh_b_state.txt"; then
  ok "meshnode B state is bit-identical to local evaluation"
else
  bad "meshnode B state differs from local evaluation"
  diff "$TMP/mesh_local_state.txt" "$TMP/mesh_b_state.txt" | head -8 >&2 || true
fi
for n in a b; do
  w="$TMP/node_${n}_build/witness.jsonl"
  if [ -s "$w" ]; then
    lines="$(grep -c 'mesh-exec' "$w")"
    if [ "$lines" -eq 5 ]; then
      ok "node $n witness log records 5 remote mesh-exec entries"
    else
      bad "node $n witness log has $lines mesh-exec entries (expected 5)"
    fi
  else
    bad "node $n witness log is missing"
  fi
done

# --- 6. signed witness tapes + signed manifest --------------------------------
TOOLS="tools/tape_tools/target/release/anastasis-tape-tools"
if [ ! -x "$TOOLS" ]; then
  if (cd tools/tape_tools && PATH="$HOME/.cargo/bin:$PATH" cargo build --release --quiet) >"$TMP/tools_build.log" 2>&1; then
    ok "tools/tape_tools builds clean"
  else
    bad "tools/tape_tools failed to build"
    tail -20 "$TMP/tools_build.log" >&2 || true
  fi
else
  ok "tools/tape_tools binary is present"
fi
if [ -x "$TOOLS" ]; then
  ART="$TMP/spatial_mesh_artifacts"
  mkdir -p "$ART"
  cp "$TMP/node_a_build/witness.jsonl" "$ART/witness_node_a.jsonl"
  cp "$TMP/node_b_build/witness.jsonl" "$ART/witness_node_b.jsonl"
  cp "$TMP/mesh_local_state.txt" "$ART/state_local.txt"
  cp "$TMP/mesh_a_state.txt" "$ART/state_node_a.txt"
  cp "$TMP/mesh_b_state.txt" "$ART/state_node_b.txt"
  fork_a="$(head -1 "$ART/witness_node_a.jsonl")"
  base_b="$(tail -1 "$ART/witness_node_b.jsonl")"
  printf 'FORK 0 %s\nBASELINE %s\n' "$fork_a" "$base_b" >"$ART/fork_mesh.txt"
  # Pin integer mtimes: serde_json's default float parser is 1-ulp lossy on
  # some fractional mtimes, which would make a signed manifest fail to
  # verify after round-trip. Integer seconds round-trip exactly.
  find "$ART" -type f -exec touch -t 202601010000.00 {} +
  "$TOOLS" witness "$ART/fork_mesh.txt" -o "$TMP/journals" >"$TMP/witness_exchange.log" 2>&1
  if [ $? -eq 0 ]; then ok "tools/tape_tools witness exchange succeeds"; else bad "witness exchange failed"; tail -12 "$TMP/witness_exchange.log" >&2 || true; fi
  contains "the witness audit confirms the chain head" "audit: checked=1 confirmed=1 contradicted=0" "$TMP/witness_exchange.log"
  contains "the witness tamper test catches a flipped hash" "tamper-test: contradicted=1" "$TMP/witness_exchange.log"
  contains "mutual witness exchange is verified" "✓ mutual witness exchange verified (incl. tamper detection)" "$TMP/witness_exchange.log"
  ok_if "witness journal A written" test -s "$TMP/journals/witness_a.json"
  ok_if "witness journal B written" test -s "$TMP/journals/witness_b.json"

  SEED="1111111111111111111111111111111111111111111111111111111111111111"
  "$TOOLS" manifest "$ART" anastasis-spatial-mesh --sign-seed "$SEED" -o "$TMP/spatial_mesh.manifest.json" >"$TMP/manifest.log" 2>&1
  if [ $? -eq 0 ]; then ok "signed manifest records the mesh artifacts"; else bad "signed manifest failed"; tail -12 "$TMP/manifest.log" >&2 || true; fi
  contains "the manifest is signed" "(signed)" "$TMP/manifest.log"
  "$TOOLS" verify-manifest "$ART" "$TMP/spatial_mesh.manifest.json" >"$TMP/verify_manifest.log" 2>&1
  if [ $? -eq 0 ]; then ok "the signed manifest verifies clean"; else bad "manifest verification failed"; tail -12 "$TMP/verify_manifest.log" >&2 || true; fi
  contains "no drift is detected" "✓ manifest verified — no drift" "$TMP/verify_manifest.log"
  contains "the manifest signature is valid" "✓ manifest signature valid" "$TMP/verify_manifest.log"

  # Fail-closed: tamper one witness log and verify the manifest rejects it.
  cp -R "$ART" "$TMP/tampered_art"
  printf '\n' >>"$TMP/tampered_art/witness_node_a.jsonl"
  "$TOOLS" verify-manifest "$TMP/tampered_art" "$TMP/spatial_mesh.manifest.json" >"$TMP/tamper_manifest.log" 2>&1
  if [ $? -ne 0 ] && grep -q 'drift detected' "$TMP/tamper_manifest.log"; then
    ok "a tampered witness log fails manifest verification (fail-closed)"
  else
    bad "manifest verification did not reject a tampered witness log"
    cat "$TMP/tamper_manifest.log" >&2 || true
  fi
else
  bad "tape_tools binary unavailable; witness checks skipped"
fi

# --- 7. ranknode wire surface + no Python -------------------------------------
"$COYOTE" --help >"$TMP/coyote_help.txt" 2>&1 || true
if grep -q 'ranknode --shard' "$TMP/coyote_help.txt"; then
  ok "the ranknode --shard wire surface is present"
else
  bad "ranknode --shard is not listed"
fi
if [ -z "$(git ls-files '*.py')" ]; then
  ok "the repository tracks no Python files"
else
  bad "the repository tracks Python files"
fi
if grep -rIl --include='*.sh' --include='*.cy' --include='*.rs' \
     -E '^#!.*python' src tools bin tests >/dev/null 2>&1; then
  bad "a Python interpreter shebang is present"
else
  ok "no Python interpreter shebang anywhere"
fi
if grep -rIq --include='*.cy' --include='*.sh' --include='*.rs' --include='*.toml' \
     -E '^[[:space:]]*(import|from)[[:space:]]+(numpy|Bio|scipy|pandas|torch)' \
     src tools bin tests >/dev/null 2>&1; then
  bad "an external scientific library is imported"
else
  ok "no external scientific library is imported"
fi

echo
if [ "$FAIL" -ne 0 ]; then
  printf '\033[31m✗ %d passed, %d failed\033[0m\n' "$PASS" "$FAIL"
  exit 1
fi
printf '\033[32m✓ %d checks passed — spatial hash scales to 100,001 atoms, two meshnodes agree bit-for-bit, and signed witness tapes verify\033[0m\n' "$PASS"
