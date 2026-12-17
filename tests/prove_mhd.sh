#!/usr/bin/env bash
# ANASTASIS — Phase 21 proof harness: reversible integer MHD kernel +
# S.Y.N.A.P.S.E. UDP hook + on-chip HWX execution.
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

MIL_SPEC_DIR="${MIL_SPEC_DIR:-$HOME/mil_spec}"
if [ ! -d "$MIL_SPEC_DIR/crates/mil_infer" ]; then
  echo "error: mil_infer not found under $MIL_SPEC_DIR. Set MIL_SPEC_DIR=/path/to/mil_spec" >&2
  exit 2
fi

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis_mhd.XXXXXX")"
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT

PASS=0
FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -14 "$3" >&2 || true; fi
}

echo "anastasis — Phase 21 harness (reversible integer MHD + UDP hook + ANE)"
echo "engine: $COYOTE"
echo "mil_spec: $MIL_SPEC_DIR"

# --- 1. generator + frozen operators ------------------------------------------
rustc -O tools/gen_mhd.rs -o "$TMP/gen_mhd" >"$TMP/gen_build.log" 2>&1
if [ $? -eq 0 ]; then ok "tools/gen_mhd.rs builds"; else bad "gen_mhd failed to build"; tail -20 "$TMP/gen_build.log" >&2 || true; fi
mkdir -p "$TMP/genroot/src" "$TMP/genroot/models" "$TMP/genroot/examples"
(cd "$TMP/genroot" && "$TMP/gen_mhd") >"$TMP/gen.log" 2>&1
contains "generator reports the frozen Laplacian" "lap_diag 3 offdiag -1" "$TMP/gen.log"
contains "generator reports the frozen rotation" "rot_det 1" "$TMP/gen.log"
if cmp -s "$TMP/genroot/src/mhd_rev.cy" src/mhd_rev.cy; then ok "src/mhd_rev.cy matches generator byte-for-byte"; else bad "src/mhd_rev.cy drifted"; fi
if cmp -s "$TMP/genroot/models/mhd.safetensors" models/mhd.safetensors; then ok "models/mhd.safetensors matches generator byte-for-byte"; else bad "models/mhd.safetensors drifted"; fi
if cmp -s "$TMP/genroot/examples/mhd_data.txt" examples/mhd_data.txt; then ok "examples/mhd_data.txt matches generator byte-for-byte"; else bad "examples/mhd_data.txt drifted"; fi
if grep -a -q '"lap"' models/mhd.safetensors && grep -a -q '"rot"' models/mhd.safetensors; then
  ok "frozen I64 lap[8,8] and rot[3,3] are present in the safetensors model"
else
  bad "frozen matrices missing from safetensors"
fi
contains "the kernel is a rev host fn step" "rev host fn step" src/mhd_rev.cy
contains "the coil hook is a rev host fn apply_coil" "rev host fn apply_coil" src/mhd_rev.cy
contains "the kernel uses uncall step" "uncall step" src/mhd_rev.cy
contains "the kernel uses uncall apply_coil" "uncall apply_coil" src/mhd_rev.cy

# --- 2. Coyote VM execution + revcheck + revtrain -----------------------------
"$COYOTE" check src/mhd_rev.cy >"$TMP/check.log" 2>&1
if [ $? -eq 0 ]; then ok "src/mhd_rev.cy typechecks"; else bad "src/mhd_rev.cy failed check"; tail -15 "$TMP/check.log" >&2 || true; fi
"$COYOTE" run src/mhd_rev.cy --cpu >"$TMP/vm.log" 2>&1
VM_RC=$?
if [ $VM_RC -eq 0 ]; then ok "Coyote VM executes the 8-tick MHD trajectory"; else bad "MHD VM run failed"; tail -15 "$TMP/vm.log" >&2 || true; fi
contains "the lattice has 8 cells" "mhd_cells 8" "$TMP/vm.log"
contains "the lattice is 3D" "lattice_3d 1" "$TMP/vm.log"
contains "the coil control is sensitive" "control_sensitivity 1" "$TMP/vm.log"
contains "uncall rewinds bit-exactly" "recovered 1" "$TMP/vm.log"
contains "the live state is 4 MiB" "live_state_bytes 4194304" "$TMP/vm.log"
contains "the live state is constant" "live_state_constant 1" "$TMP/vm.log"
contains "the VM result is ok" "result ok" "$TMP/vm.log"
NSTATE="$(grep -c '^state ' "$TMP/vm.log")"
if [ "$NSTATE" -eq 56 ]; then ok "the VM prints all 56 final state lanes"; else bad "VM state line count $NSTATE (expected 56)"; fi
NSTATE1="$(grep -c '^state1 ' "$TMP/vm.log")"
if [ "$NSTATE1" -eq 56 ]; then ok "the VM prints all 56 after-tick-1 state lanes"; else bad "VM state1 line count $NSTATE1 (expected 56)"; fi
if awk '$1=="state"{i++; if(i==1 && $3!=-16) exit 1} END{exit 0}' "$TMP/vm.log"; then
  ok "measured first final density lane matches -16"
else
  bad "unexpected first final density lane"
fi

"$COYOTE" revcheck src/mhd_rev.cy >"$TMP/revcheck.log" 2>&1
contains "revcheck reports max|Δ| 0.000000" "max|Δ| 0.000000" "$TMP/revcheck.log"
contains "revcheck passes inv∘f = id" "inv∘f = id on every rev pair" "$TMP/revcheck.log"
if [ "$(grep -c 'max|Δ| 0.000000' "$TMP/revcheck.log")" -eq 2 ]; then
  ok "both step and apply_coil invert exactly"
else
  bad "revcheck did not cover both rev host fns"
fi

"$COYOTE" revtrain src/mhd_rev.cy --steps 16 --json >"$TMP/revtrain.json" 2>&1
contains "revtrain verdict is pass" '"verdict":"pass"' "$TMP/revtrain.json"
contains "revtrain emits zero garbage bits" '"garbage_bits":0' "$TMP/revtrain.json"
contains "revtrain reports max_diff 0.0" '"max_diff":0.0' "$TMP/revtrain.json"
contains "revtrain reports 16 steps" '"steps":16' "$TMP/revtrain.json"
"$COYOTE" revtrain src/mhd_rev.cy --steps 16 >"$TMP/revtrain.log" 2>&1
contains "revtrain recovers bit-exact" "recovered bit-exact" "$TMP/revtrain.log"
contains "revtrain chain emits zero garbage bits" "garbage 0 bits" "$TMP/revtrain.log"

# --- 3. rev_emit + adiabatic energy receipts ----------------------------------
"$COYOTE" rev_emit src/mhd_rev.cy -o "$TMP/mhd.net.json" >"$TMP/emit.log" 2>&1
EMIT_RC=$?
if [ $EMIT_RC -eq 0 ]; then ok "rev_emit lowers both MHD functions"; else bad "rev_emit failed"; tail -15 "$TMP/emit.log" >&2 || true; fi
contains "apply_coil lowers to 13,706 zero-garbage gates" "apply_coil gates=13706 garbage=0" "$TMP/emit.log"
contains "step lowers to 301,816 zero-garbage gates" "step gates=301816 garbage=0" "$TMP/emit.log"
if grep -q '"verdict": "pass"' "$TMP/mhd.net.json" || grep -q '"verdict":"pass"' "$TMP/mhd.net.json"; then
  ok "rev_emit netlist verdict is pass"
else
  bad "rev_emit netlist verdict is not pass"
fi
"$COYOTE" adiabatic src/mhd_rev.cy --json >"$TMP/adi.json" 2>&1
contains "adiabatic reports step gates 301,816" '"gates": 301816' "$TMP/adi.json"
contains "adiabatic reports 11.867742960944547x energy recovery" '"recovery": 11.867742960944547' "$TMP/adi.json"
contains "adiabatic reports apply_coil recovery 4.7280083237221096" '"recovery": 4.7280083237221096' "$TMP/adi.json"

# --- 4. on-chip HWX MHD execution matches the VM ------------------------------
sed "s|@MIL_SPEC_DIR@|$MIL_SPEC_DIR|" tools/ane_build/Cargo.toml.in > tools/ane_build/Cargo.toml
if (cd tools/ane_build && cargo build --release --quiet) >"$TMP/cargo.log" 2>&1; then
  ok "the HWX builder builds (release)"
else
  bad "HWX builder build failed"
  tail -20 "$TMP/cargo.log" >&2 || true
fi
tools/ane_build/target/release/anastasis-ane-build mhd examples/mhd_data.txt "$TMP/hwx" >"$TMP/ane.log" 2>&1
ANE_RC=$?
if [ $ANE_RC -eq 0 ]; then ok "anastasis-ane-build mhd executes on HWX/e5rt"; else bad "ANE MHD failed"; tail -20 "$TMP/ane.log" >&2 || true; fi
contains "ANE reports 8 ticks" "ticks_done 8" "$TMP/ane.log"
contains "ANE execution is HWX/e5rt" "ane_execution e5rt" "$TMP/ane.log"
contains "ANE live state is 4 MiB" "live_state_bytes 4194304" "$TMP/ane.log"
contains "ANE live state is constant" "live_state_constant 1" "$TMP/ane.log"
contains "ANE result is ok" "result ok" "$TMP/ane.log"
if grep -q 'matmul' "$TMP/hwx/graph_mhd.mil"; then ok "the emitted MIL graph uses matmuls"; else bad "MIL graph missing matmul"; fi
if grep -qi 'coreml' "$TMP/hwx/graph_mhd.mil"; then bad "CoreML referenced in MHD graph"; else ok "no CoreML in the MHD graph"; fi
if diff -q <(grep '^state ' "$TMP/vm.log") <(grep '^state ' "$TMP/ane.log") >/dev/null; then
  ok "HWX ANE final state matches the Coyote VM bit-for-bit"
else
  bad "HWX ANE final state differs from the Coyote VM"
fi
if diff -q <(grep '^state1 ' "$TMP/vm.log") <(grep '^state1 ' "$TMP/ane.log") >/dev/null; then
  ok "HWX ANE after-tick-1 state matches the Coyote VM bit-for-bit"
else
  bad "HWX ANE after-tick-1 state differs from the Coyote VM"
fi

# --- 5. S.Y.N.A.P.S.E. UDP hook -----------------------------------------------
rustc -O tools/mhd_udp.rs -o "$TMP/mhd_udp" >"$TMP/udp_build.log" 2>&1
if [ $? -eq 0 ]; then ok "tools/mhd_udp.rs builds"; else bad "mhd_udp build failed"; tail -20 "$TMP/udp_build.log" >&2 || true; fi
"$TMP/mhd_udp" selftest examples/mhd_data.txt >"$TMP/udp.log" 2>&1
UDP_RC=$?
if [ $UDP_RC -eq 0 ]; then ok "UDP loopback selftest runs"; else bad "UDP selftest failed"; tail -20 "$TMP/udp.log" >&2 || true; fi
contains "the UDP frame is 148 bytes" "frame_len 148" "$TMP/udp.log"
contains "the SYNAPSE token is 0x53594E41" "token 0x53594E41" "$TMP/udp.log"
contains "the UDP ring capacity is 64" "ring_cap 64" "$TMP/udp.log"
contains "72 valid frames are accepted" "udp_frames_accepted 72" "$TMP/udp.log"
contains "the ring evicts 8 old frames" "ring_evicted 8" "$TMP/udp.log"
contains "bad CRC is rejected" "crc_rejected 1" "$TMP/udp.log"
contains "bad token is rejected" "token_rejected 1" "$TMP/udp.log"
contains "replayed tick is rejected" "replay_rejected 1" "$TMP/udp.log"
contains "short frame is rejected" "short_rejected 1" "$TMP/udp.log"
contains "out-of-bounds payload is rejected" "bounds_rejected 1" "$TMP/udp.log"
contains "UDP result is ok" "result ok" "$TMP/udp.log"
if diff -q <(grep '^state ' "$TMP/vm.log") <(grep '^state ' "$TMP/udp.log") >/dev/null; then
  ok "UDP-hook MHD final state matches the Coyote VM bit-for-bit"
else
  bad "UDP-hook MHD final state differs from the Coyote VM"
fi
contains "UDP frame length constant is 148" "FRAME_LEN: usize = 148" tools/mhd_udp.rs
contains "UDP ring capacity constant is 64" "RING_CAP: usize = 64" tools/mhd_udp.rs
contains "UDP token constant is SYNAPSE" "TOKEN: u32 = 0x5359_4E41" tools/mhd_udp.rs
contains "UDP magic is SY" 'MAGIC: [u8; 2] = *b"SY"' tools/mhd_udp.rs
contains "UDP version is 1" "VERSION: u8 = 1" tools/mhd_udp.rs
contains "UDP header length is 20" "HDR_LEN: usize = 20" tools/mhd_udp.rs

# --- 6. no Python / external framework in the simulation core ------------------
if grep -qE 'python|coremltools|torch|jax' src/mhd_rev.cy tools/gen_mhd.rs tools/mhd_udp.rs tools/ane_build/src/main.rs; then
  bad "Python or external ML framework referenced in MHD core"
else
  ok "no Python or external ML framework in the MHD core"
fi

echo
if [ "$FAIL" -eq 0 ]; then
  echo "✓ Phase 21 harness passed ($PASS checks)"
  exit 0
else
  echo "✗ Phase 21 harness failed ($FAIL failed, $PASS passed)"
  exit 1
fi
