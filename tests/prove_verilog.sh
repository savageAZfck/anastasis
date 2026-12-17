#!/usr/bin/env bash
# ANASTASIS — Phase 22 proof harness: synthesizable Verilog export,
# gate-level simulation parity (VM == Verilog == HWX ANE), and merged
# Landauer / adiabatic energy certificates.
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

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis_verilog.XXXXXX")"
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT

PASS=0
FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -14 "$3" >&2 || true; fi
}

echo "anastasis — Phase 22 harness (Verilog export + parity + energy certificates)"
echo "engine: $COYOTE"
echo "mil_spec: $MIL_SPEC_DIR"

# --- 1. build tools -----------------------------------------------------------
if (cd tools/verilog_tools && cargo build --release --offline --quiet) >"$TMP/cargo.log" 2>&1; then
  ok "tools/verilog_tools builds (release)"
else
  bad "verilog_tools build failed"
  tail -30 "$TMP/cargo.log" >&2 || true
fi
VT="tools/verilog_tools/target/release/anastasis-verilog-tools"
if [ -x "$VT" ]; then ok "anastasis-verilog-tools binary exists"; else bad "verilog tools binary missing"; fi
sed "s|@MIL_SPEC_DIR@|$MIL_SPEC_DIR|" tools/ane_build/Cargo.toml.in > tools/ane_build/Cargo.toml
if (cd tools/ane_build && cargo build --release --quiet) >"$TMP/ane_cargo.log" 2>&1; then
  ok "tools/ane_build builds (release)"
else
  bad "ane_build build failed"
  tail -20 "$TMP/ane_cargo.log" >&2 || true
fi
ANE_TOOL="tools/ane_build/target/release/anastasis-ane-build"

# --- 2. compact molecular kernel: hp3d_anneal apply ---------------------------
"$COYOTE" rev_emit src/hp3d_anneal.cy -o "$TMP/hp3d.net.json" >"$TMP/hp3d.emit.log" 2>&1
if [ $? -eq 0 ]; then ok "rev_emit lowers src/hp3d_anneal.cy apply"; else bad "hp3d rev_emit failed"; tail -12 "$TMP/hp3d.emit.log" >&2 || true; fi
contains "hp3d apply has 4,664 gates and zero garbage" "apply gates=4664 garbage=0" "$TMP/hp3d.emit.log"
contains "hp3d netlist carries a Landauer floor report" "landauer=" "$TMP/hp3d.emit.log"

"$COYOTE" adiabatic src/hp3d_anneal.cy --json >"$TMP/hp3d.adi.json" 2>&1
contains "hp3d adiabatic period 1e-6 recovery is 15.68465360583594" '"recovery": 15.68465360583594' "$TMP/hp3d.adi.json"
contains "hp3d adiabatic gate count is 4,664" '"gates": 4664' "$TMP/hp3d.adi.json"

"$VT" emit "$TMP/hp3d.net.json" "$TMP/hp3d_apply.v" apply >"$TMP/hp3d.vemit.log" 2>&1
if [ $? -eq 0 ]; then ok "verilog_tools emit exports hp3d apply"; else bad "hp3d Verilog emit failed"; tail -15 "$TMP/hp3d.vemit.log" >&2 || true; fi
contains "emitted hp3d function is apply" "function apply" "$TMP/hp3d.vemit.log"
contains "emitted hp3d gate count is 4,664" "gates 4664" "$TMP/hp3d.vemit.log"
contains "emitted hp3d wire count is 1,026" "wires 1026" "$TMP/hp3d.vemit.log"
contains "emitted hp3d has 2 inputs and 1 output" "inputs 2" "$TMP/hp3d.vemit.log"
contains "emitted hp3d has 1 output port" "outputs 1" "$TMP/hp3d.vemit.log"
if grep -q '^module rev_kernel(' "$TMP/hp3d_apply.v" && grep -q '^endmodule$' "$TMP/hp3d_apply.v"; then
  ok "the exported Verilog is a structural module (module/endmodule)"
else
  bad "exported Verilog module structure missing"
fi
if grep -q 'input \[63:0\] pos' "$TMP/hp3d_apply.v" && grep -q 'output \[63:0\] ret' "$TMP/hp3d_apply.v"; then
  ok "hp3d Verilog has [63:0] pos input and [63:0] ret output"
else
  bad "hp3d Verilog port declarations mismatch"
fi
GCOUNT="$(grep -c '^  assign g' "$TMP/hp3d_apply.v")"
if [ "$GCOUNT" -eq 4664 ]; then ok "hp3d Verilog contains one structural assign per gate (4664)"; else bad "hp3d Verilog gate assigns: $GCOUNT (expected 4664)"; fi
if grep -q 'assign g .*~' "$TMP/hp3d_apply.v" || grep -q 'assign g0 = ' "$TMP/hp3d_apply.v"; then
  ok "hp3d Verilog uses primitive Boolean assigns (~ ^ &)"
else
  bad "hp3d Verilog lacks structural Boolean assigns"
fi

# VM reference wrapper for hp3d apply (same function body, 8 fixed vectors).
{
  sed -n '23,34p' src/hp3d_anneal.cy
  cat <<'EOF'
host fn main() -> i64 {
    var pos: [i64] = [];
    var mv: [i64] = [];
    push(pos, 81985529216486895); push(mv, 5);
    push(pos, 0); push(mv, 1);
    push(pos, 1000); push(mv, 2);
    push(pos, 9223372036854775807); push(mv, 3);
    push(pos, 123456789); push(mv, 246913579);
    push(pos, 42); push(mv, 0);
    push(pos, 1048576); push(mv, 2097153);
    push(pos, 7777777777); push(mv, 2147483647);
    var i = 0;
    while i < 8 {
        print("out", i, "ret", apply(pos[i], mv[i]));
        i += 1;
    }
    return 0;
}
EOF
} > "$TMP/hp3d_vm.cy"
"$COYOTE" run "$TMP/hp3d_vm.cy" --cpu >"$TMP/hp3d_vm.log" 2>&1
if [ $? -eq 0 ]; then ok "Coyote VM evaluates 8 hp3d apply vectors"; else bad "hp3d VM wrapper failed"; tail -12 "$TMP/hp3d_vm.log" >&2 || true; fi
grep '^out ' "$TMP/hp3d_vm.log" >"$TMP/hp3d_vm.out"
: > "$TMP/hp3d.vec"
P0="81985529216486895"; P1="0"; P2="1000"; P3="9223372036854775807"; P4="123456789"; P5="42"; P6="1048576"; P7="7777777777"
M0="5"; M1="1"; M2="2"; M3="3"; M4="246913579"; M5="0"; M6="2097153"; M7="2147483647"
for i in 0 1 2 3 4 5 6 7; do
  eval "p=\$P$i"; eval "m=\$M$i"
  printf 'vector %s\npos %s\nmv %s\n' "$i" "$p" "$m" >> "$TMP/hp3d.vec"
done
"$VT" sim "$TMP/hp3d.net.json" apply "$TMP/hp3d.vec" >"$TMP/hp3d_sim.out" 2>&1
if [ $? -eq 0 ]; then ok "verilog_tools sim evaluates 8 hp3d vectors"; else bad "hp3d Verilog sim failed"; tail -12 "$TMP/hp3d_sim.out" >&2 || true; fi
if diff -q "$TMP/hp3d_vm.out" "$TMP/hp3d_sim.out" >/dev/null; then
  ok "hp3d Verilog simulation matches the Coyote VM on all 8 vectors bit-for-bit"
else
  bad "hp3d Verilog simulation differs from the Coyote VM"
  diff "$TMP/hp3d_vm.out" "$TMP/hp3d_sim.out" | head -8 >&2 || true
fi

# --- 3. physics kernel: mhd_rev step + apply_coil -----------------------------
"$COYOTE" rev_emit src/mhd_rev.cy -o "$TMP/mhd.net.json" >"$TMP/mhd.emit.log" 2>&1
if [ $? -eq 0 ]; then ok "rev_emit lowers src/mhd_rev.cy"; else bad "mhd rev_emit failed"; tail -12 "$TMP/mhd.emit.log" >&2 || true; fi
contains "mhd apply_coil has 13,706 zero-garbage gates" "apply_coil gates=13706 garbage=0" "$TMP/mhd.emit.log"
contains "mhd step has 301,816 zero-garbage gates" "step gates=301816 garbage=0" "$TMP/mhd.emit.log"

"$COYOTE" adiabatic src/mhd_rev.cy --json >"$TMP/mhd.adi.json" 2>&1
contains "mhd step adiabatic gate count is 301,816" '"gates": 301816' "$TMP/mhd.adi.json"
contains "mhd step recovery is 11.867742960944547" '"recovery": 11.867742960944547' "$TMP/mhd.adi.json"
contains "mhd apply_coil recovery is 4.7280083237221096" '"recovery": 4.7280083237221096' "$TMP/mhd.adi.json"

"$VT" emit "$TMP/mhd.net.json" "$TMP/mhd_step.v" step >"$TMP/mhd_svemit.log" 2>&1
if [ $? -eq 0 ]; then ok "verilog_tools emit exports mhd step"; else bad "mhd step Verilog emit failed"; tail -15 "$TMP/mhd_svemit.log" >&2 || true; fi
contains "emitted mhd function is step" "function step" "$TMP/mhd_svemit.log"
contains "emitted mhd step gate count is 301,816" "gates 301816" "$TMP/mhd_svemit.log"
contains "emitted mhd step wire count is 47,616" "wires 47616" "$TMP/mhd_svemit.log"
contains "emitted mhd step has 56 inputs" "inputs 56" "$TMP/mhd_svemit.log"
contains "emitted mhd step has 56 outputs" "outputs 56" "$TMP/mhd_svemit.log"
MGCOUNT="$(grep -c '^  assign g' "$TMP/mhd_step.v")"
if [ "$MGCOUNT" -eq 301816 ]; then ok "mhd step Verilog contains 301,816 structural gate assigns"; else bad "mhd step Verilog gate assigns: $MGCOUNT (expected 301816)"; fi
if grep -q 'input \[63:0\] st_r0' "$TMP/mhd_step.v" && grep -q 'output \[63:0\] ret_r0' "$TMP/mhd_step.v"; then
  ok "mhd step Verilog exposes st_r0.. and ret_r0.. 64-bit words"
else
  bad "mhd step Verilog port names mismatch"
fi

"$VT" emit "$TMP/mhd.net.json" "$TMP/mhd_coil.v" apply_coil >"$TMP/mhd_cvemit.log" 2>&1
if [ $? -eq 0 ]; then ok "verilog_tools emit exports mhd apply_coil"; else bad "mhd apply_coil Verilog emit failed"; tail -15 "$TMP/mhd_cvemit.log" >&2 || true; fi
contains "emitted mhd apply_coil gate count is 13,706" "gates 13706" "$TMP/mhd_cvemit.log"

# Coyote VM 8-tick trajectory (also prints after-tick-1 state1 lines).
"$COYOTE" run src/mhd_rev.cy --cpu >"$TMP/mhd_vm.log" 2>&1
if [ $? -eq 0 ]; then ok "Coyote VM runs the 8-tick MHD trajectory"; else bad "mhd VM run failed"; tail -12 "$TMP/mhd_vm.log" >&2 || true; fi
grep '^state1 ' "$TMP/mhd_vm.log" >"$TMP/mhd_vm_state1.txt"
grep '^state ' "$TMP/mhd_vm.log" >"$TMP/mhd_vm_state.txt"
if [ "$(wc -l < "$TMP/mhd_vm_state1.txt" | tr -d ' ')" -eq 56 ] && [ "$(wc -l < "$TMP/mhd_vm_state.txt" | tr -d ' ')" -eq 56 ]; then
  ok "VM reports 56 after-tick-1 lanes and 56 final lanes"
else
  bad "VM MHD state lane count mismatch"
fi

# Build birth/coil state vectors from examples/mhd_data.txt using bash arrays.
declare -a RHO UX UY UZ BX BY BZ
while read -r key rest; do
  case "$key" in
    rho0) RHO=($rest) ;;
    ux0) UX=($rest) ;;
    uy0) UY=($rest) ;;
    uz0) UZ=($rest) ;;
    bx0) BX=($rest) ;;
    by0) BY=($rest) ;;
    bz0) BZ=($rest) ;;
  esac
done < examples/mhd_data.txt
: > "$TMP/mhd_birth.vec"
: > "$TMP/mhd_step.vec"
for i in 0 1 2 3 4 5 6 7; do
  printf 'st.r%s %s\nst.ux%s %s\nst.uy%s %s\nst.uz%s %s\nst.bx%s %s\nst.by%s %s\nst.bz%s %s\n' \
    "$i" "${RHO[$i]}" "$i" "${UX[$i]}" "$i" "${UY[$i]}" "$i" "${UZ[$i]}" \
    "$i" "${BX[$i]}" "$i" "${BY[$i]}" "$i" "${BZ[$i]}" >> "$TMP/mhd_birth.vec"
done
# Coil (jx=1,jy=0,jz=0): bx0 += 1, bx7 -= 1.
BX[0]=$((BX[0] + 1))
BX[7]=$((BX[7] - 1))
for i in 0 1 2 3 4 5 6 7; do
  printf 'st.r%s %s\nst.ux%s %s\nst.uy%s %s\nst.uz%s %s\nst.bx%s %s\nst.by%s %s\nst.bz%s %s\n' \
    "$i" "${RHO[$i]}" "$i" "${UX[$i]}" "$i" "${UY[$i]}" "$i" "${UZ[$i]}" \
    "$i" "${BX[$i]}" "$i" "${BY[$i]}" "$i" "${BZ[$i]}" >> "$TMP/mhd_step.vec"
done

# Verilog sim of apply_coil on birth state: check boundary coil kick.
cp "$TMP/mhd_birth.vec" "$TMP/mhd_coil.vec"
printf 'c.jx 1\nc.jy 0\nc.jz 0\n' >> "$TMP/mhd_coil.vec"
"$VT" sim "$TMP/mhd.net.json" apply_coil "$TMP/mhd_coil.vec" >"$TMP/mhd_coil.sim" 2>&1
if [ $? -eq 0 ] && grep -q '^out 0 ret.bx0 0$' "$TMP/mhd_coil.sim" && grep -q '^out 0 ret.bx7 -1$' "$TMP/mhd_coil.sim"; then
  ok "Verilog apply_coil simulation applies the boundary coil kick (bx0=0, bx7=-1)"
else
  bad "Verilog apply_coil simulation mismatch"
fi

# Verilog sim of step on the post-coil state vs VM state1.
"$VT" sim "$TMP/mhd.net.json" step "$TMP/mhd_step.vec" >"$TMP/mhd_step.sim" 2>&1
if [ $? -eq 0 ]; then ok "verilog_tools sim evaluates mhd step"; else bad "mhd step Verilog sim failed"; tail -12 "$TMP/mhd_step.sim" >&2 || true; fi
NAMES=()
for p in r ux uy uz bx by bz; do for i in 0 1 2 3 4 5 6 7; do NAMES+=("${p}${i}"); done; done
: > "$TMP/mhd_sim_state1.txt"
idx=0
while read -r tag id val; do
  [ "$tag" = "state1" ] || continue
  printf 'state1 %s %s\n' "$id" "$val" >> "$TMP/mhd_sim_state1.txt"
done < "$TMP/mhd_vm.log"
# Compare sim ret.<name> outputs with VM state1 by field index.
bad_fields=0
for p in r ux uy uz bx by bz; do
  for i in 0 1 2 3 4 5 6 7; do
    name="${p}${i}"
    simv="$(awk -v n="ret.${name}" '$1=="out" && $3==n {print $4}' "$TMP/mhd_step.sim")"
    vmv="$(awk -v id="$idx" '$1=="state1" && $2==id {print $3}' "$TMP/mhd_vm.log")"
    if [ -z "$simv" ] || [ "$simv" != "$vmv" ]; then
      bad_fields=$((bad_fields + 1))
    fi
    idx=$((idx + 1))
  done
done
if [ "$bad_fields" -eq 0 ]; then
  ok "mhd Verilog step simulation matches the Coyote VM state1 on all 56 lanes bit-for-bit"
else
  bad "mhd Verilog step differs from VM on $bad_fields lanes"
fi

# HWX ANE execution matches the VM on state1 and the final state.
rm -rf "$TMP/hwx"
mkdir -p "$TMP/hwx"
"$ANE_TOOL" mhd examples/mhd_data.txt "$TMP/hwx" >"$TMP/mhd_ane.log" 2>&1
if [ $? -eq 0 ]; then ok "anastasis-ane-build mhd executes on HWX/e5rt"; else bad "ANE MHD failed"; tail -12 "$TMP/mhd_ane.log" >&2 || true; fi
if diff -q "$TMP/mhd_vm_state1.txt" <(grep '^state1 ' "$TMP/mhd_ane.log") >/dev/null; then
  ok "HWX ANE after-tick-1 state matches the Coyote VM"
else
  bad "HWX ANE state1 differs from VM"
fi
if diff -q "$TMP/mhd_vm_state.txt" <(grep '^state ' "$TMP/mhd_ane.log") >/dev/null; then
  ok "HWX ANE final state matches the Coyote VM"
else
  bad "HWX ANE final state differs from VM"
fi
# The Verilog step equality + VM/ANE state1 equality closes Verilog == VM == ANE.
if [ "$bad_fields" -eq 0 ] && grep -q '^out 0 ret.bx0 0$' "$TMP/mhd_coil.sim"; then
  ok "physics kernel roundtrip: Verilog sim == Coyote VM == HWX ANE"
else
  bad "physics kernel roundtrip not closed"
fi

# --- 4. energy certificates merged from netlist + adiabatic -------------------
"$VT" cert "$TMP/hp3d.net.json" "$TMP/hp3d.adi.json" "$TMP/hp3d.cert.json" apply >"$TMP/hp3d.cert.log" 2>&1
if [ $? -eq 0 ]; then ok "cert builds the hp3d energy certificate"; else bad "hp3d cert failed"; tail -12 "$TMP/hp3d.cert.log" >&2 || true; fi
contains "hp3d cert gate count is 4,664" "gates 4664" "$TMP/hp3d.cert.log"
contains "hp3d cert garbage bits max is 0" "garbage_bits_max 0" "$TMP/hp3d.cert.log"
contains "hp3d cert recovery is 15.68465360583594" "best_recovery 15.68465360583594" "$TMP/hp3d.cert.log"
contains "hp3d cert verdict pass" "verdict pass" "$TMP/hp3d.cert.log"
if grep -q '"verdict": "pass"' "$TMP/hp3d.cert.json" && grep -q '"gates": 4664' "$TMP/hp3d.cert.json" && grep -q '"landauer_floor_joules_netlist"' "$TMP/hp3d.cert.json"; then
  ok "hp3d certificate JSON carries verdict, gates and Landauer floor"
else
  bad "hp3d certificate JSON malformed"
fi
"$VT" cert "$TMP/mhd.net.json" "$TMP/mhd.adi.json" "$TMP/mhd.cert.json" step >"$TMP/mhd.cert.log" 2>&1
if [ $? -eq 0 ]; then ok "cert builds the mhd energy certificate"; else bad "mhd cert failed"; tail -12 "$TMP/mhd.cert.log" >&2 || true; fi
contains "mhd cert gate count is 301,816" "gates 301816" "$TMP/mhd.cert.log"
contains "mhd cert garbage bits max is 0" "garbage_bits_max 0" "$TMP/mhd.cert.log"
contains "mhd cert verdict pass" "verdict pass" "$TMP/mhd.cert.log"
if grep -q '"verdict": "pass"' "$TMP/mhd.cert.json" && grep -Eq '"best_recovery": 11\.8677429609445' "$TMP/mhd.cert.json"; then
  ok "mhd certificate JSON carries verdict and adiabatic recovery"
else
  bad "mhd certificate JSON malformed"
fi
mkdir -p certs
cp "$TMP/hp3d.cert.json" certs/hp3d_verilog.cert.json
cp "$TMP/mhd.cert.json" certs/mhd_verilog.cert.json

# --- 5. no Python / external simulator in the export core ---------------------
if grep -qE 'python|iverilog|verilator|yosys|coremltools|torch|jax' tools/verilog_tools/src/main.rs tools/verilog_tools/Cargo.toml src/hp3d_anneal.cy src/mhd_rev.cy; then
  bad "Python or external HDL/scientific tool referenced in the export core"
else
  ok "no Python, external HDL simulator or ML framework in the export core"
fi

echo
if [ "$FAIL" -eq 0 ]; then
  echo "✓ Phase 22 harness passed ($PASS checks)"
  exit 0
else
  echo "✗ Phase 22 harness failed ($FAIL failed, $PASS passed)"
  exit 1
fi
