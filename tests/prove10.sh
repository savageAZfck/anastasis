#!/usr/bin/env bash
# ANASTASIS — Phase 10 proof harness (off-lattice continuous protein MD).
#
# Proves, fail-closed, that:
#   1. the PDB importer extracts one model's C-alpha trace and rejects bad input;
#   2. quantization to milli-angstrom is exact and byte-reproducible;
#   3. the emitted model is byte-identical to the committed model;
#   4. the reversible kernel contains no float, multiplier, or divider;
#   5. the simulation is deterministic and recovers the input bit-exactly;
#   6. the force field does real work (energy falls, the structure moves);
#   7. revcheck proves inv∘f = id and rev_emit lowers it with zero garbage;
#   8. therm reports garbage_bits 0 and a zero Landauer floor;
#   9. certify --check holds all fifteen claims;
#  10. the rewound PDB is coordinate-for-coordinate the input structure;
#  11. the host tape verifies offline and tampering is rejected;
#  12. no Python or external scientific library is used anywhere.
#
# Any failed check makes the whole run exit non-zero.
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

COYOTE="${COYOTE:-}"
if [ -z "$COYOTE" ]; then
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
export PATH="$(dirname "$COYOTE"):$PATH"

PDB="examples/pdb/1L2Y.pdb"
INPUT="examples/offlattice_1l2y.input"
MODEL="src/offlattice.cy"
CERT="certs/offlattice.cert.json"
TAPE="tapes/offlattice.tape"
FOLDED="docs/offlattice_folded.pdb"
REWOUND="docs/offlattice_rewound.pdb"

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis10.XXXXXX")"
cleanup() { rm -rf "$TMP"; rm -f import_pdb_job.txt gen_offlattice_job.txt export_job.txt; }
trap cleanup EXIT
mkdir -p "$TMP/regen"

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

sha() { shasum -a 256 "$1" | awk '{print $1}'; }

echo "anastasis — Phase 10 harness (off-lattice continuous protein MD)"
echo "engine: $COYOTE"
echo

# --- 1. tools typecheck -----------------------------------------------------
for f in tools/import_pdb.cy tools/gen_offlattice.cy tools/export_pdb.cy \
         tools/tape_offlattice.cy; do
  ok_if "$f typechecks" "$COYOTE" check "$f"
done

# --- 2. CLI reports the release --------------------------------------------
if ./bin/anastasis version >"$TMP/version.log" 2>&1; then
  ok "anastasis version runs"
else
  bad "anastasis version failed"
fi
contains "CLI is version 0.15.1" "anastasis 0.15.1" "$TMP/version.log"
contains "CLI exposes the off-lattice model" "src/offlattice.cy" "$TMP/version.log"

# --- 3. the input is a real experimental structure ------------------------
if [ -f "$PDB" ]; then
  ok "the experimental PDB is present"
else
  bad "the experimental PDB is missing"
fi
contains "the PDB is 1L2Y" "1L2Y" "$PDB"
ca_count="$(awk '/^MODEL/{m++} m<=1 && /^ATOM/ && substr($0,13,4) ~ /CA/ {n++} END{print n+0}' "$PDB")"
if [ "$ca_count" -eq 20 ]; then
  ok "model 1 has 20 C-alpha atoms"
else
  bad "model 1 has $ca_count C-alpha atoms (expected 20)"
fi
# off-lattice means the coordinates are not multiples of the 3.8 A lattice step
on_lattice="$(awk '
  /^coord / { for (i = 3; i <= 5; i++) if ($i % 3800 == 0) n++ }
  END { print n + 0 }
' "$INPUT")"
if [ "$on_lattice" -eq 0 ]; then
  ok "no coordinate lies on the discrete 3.8 A lattice"
else
  bad "$on_lattice coordinates are still on the discrete lattice"
fi

# --- 4. import is exact and reproducible ----------------------------------
if ./bin/anastasis import-pdb "$PDB" --out "$TMP/regen/offlattice.cy" \
     --input "$TMP/regen/offlattice.input" --steps 2000 >"$TMP/import.log" 2>&1; then
  ok "anastasis import-pdb runs"
else
  bad "anastasis import-pdb failed"
  tail -24 "$TMP/import.log" >&2 || true
fi
contains "the importer reads model 1" "model 1" "$TMP/import.log"
contains "the importer reads chain A" "chain A" "$TMP/import.log"
contains "the importer finds 20 residues" "residues 20" "$TMP/import.log"
contains "the importer reads the real sequence" "sequence NLYIQWLKDGGPSSGRPPPS" "$TMP/import.log"
contains "the importer reports milli-angstrom scale" "scale_milli 1000" "$TMP/import.log"
contains "the importer reports zero lattice coordinates" "lattice_coordinates 0" "$TMP/import.log"
contains "the importer reports success" "result ok" "$TMP/import.log"
if cmp -s "$INPUT" "$TMP/regen/offlattice.input"; then
  ok "examples/offlattice_1l2y.input is byte-identical to a fresh import"
else
  bad "the committed normalized input does not match a fresh import"
fi
if cmp -s "$MODEL" "$TMP/regen/offlattice.cy"; then
  ok "src/offlattice.cy is byte-identical to the generator output"
else
  bad "src/offlattice.cy does not match the generator output"
fi
contains "the normalized input declares milli-angstrom" "scale_milli 1000" "$INPUT"
contains "the normalized input carries the real sequence" "seq NLYIQWLKDGGPSSGRPPPS" "$INPUT"

# --- 5. importer rejections are fail-closed -------------------------------
reject() {
  local label="$1" needle="$2" log="$3"
  if [ -s "$log" ]; then
    if grep -qF -- "$needle" "$log"; then ok "$label"; else bad "$label (missing: $needle)"; fi
  else
    bad "$label (no log)"
  fi
}

if ./bin/anastasis import-pdb "$TMP/does_not_exist.pdb" --out "$TMP/x.cy" >"$TMP/missing.log" 2>&1; then
  bad "a missing PDB was accepted"
else
  ok "a missing PDB is rejected (non-zero exit)"
fi

awk '
  /^ATOM/ && substr($0,13,4) ~ /CA/ && !done {
    $0 = substr($0,1,17) "UNK" substr($0,21)
    done = 1
  }
  { print }
' "$PDB" > "$TMP/unknown.pdb"
if ./bin/anastasis import-pdb "$TMP/unknown.pdb" --out "$TMP/u.cy" --input "$TMP/u.input" >"$TMP/unknown.log" 2>&1; then
  bad "an unknown residue was accepted"
else
  ok "an unknown residue is rejected (non-zero exit)"
fi
reject "the unknown residue is named" "unknown_residue" "$TMP/unknown.log"

awk '/^MODEL/{m++} m<=1' "$PDB" | awk '
  /^ATOM/ && substr($0,13,4) ~ /CA/ {
    n++
    if (n == 2) { $0 = substr($0,1,22) "   1" substr($0,27) }
  }
  { print }
' > "$TMP/order.pdb"
if ./bin/anastasis import-pdb "$TMP/order.pdb" --out "$TMP/o.cy" --input "$TMP/o.input" >"$TMP/order.log" 2>&1; then
  bad "non-monotonic residue numbers were accepted"
else
  ok "non-monotonic residue numbers are rejected"
fi
reject "the ordering error is named" "nonmonotonic_residues" "$TMP/order.log"

if ./bin/anastasis import-pdb "$PDB" --out "$TMP/m.cy" --input "$TMP/m.input" --model 99 >"$TMP/model.log" 2>&1; then
  bad "a missing model was accepted"
else
  ok "a missing model is rejected"
fi
reject "the missing model is named" "model_not_found" "$TMP/model.log"

awk '/^MODEL/{m++} m<=1' "$PDB" | awk '/^ATOM/ && substr($0,13,4) ~ /CA/ {n++; if (n==1) print}' > "$TMP/short.pdb"
if ./bin/anastasis import-pdb "$TMP/short.pdb" --out "$TMP/s.cy" --input "$TMP/s.input" >"$TMP/short.log" 2>&1; then
  bad "a one-residue chain was accepted"
else
  ok "a one-residue chain is rejected"
fi
reject "the short chain is named" "too_few_residues" "$TMP/short.log"

awk '/^ATOM/ && substr($0,13,4) ~ /CA/ && !done {
  $0 = substr($0,1,30) "  ABC.DE" substr($0,39)
  done = 1
}
{ print }
' "$PDB" > "$TMP/badcoord.pdb"
if ./bin/anastasis import-pdb "$TMP/badcoord.pdb" --out "$TMP/bc.cy" --input "$TMP/bc.input" >"$TMP/badcoord.log" 2>&1; then
  bad "a garbage coordinate was accepted"
else
  ok "a garbage coordinate is rejected (non-zero exit)"
fi
reject "the garbage coordinate is named" "bad_coordinate" "$TMP/badcoord.log"

if ./bin/anastasis import-pdb "$PDB" --out "$TMP/c.cy" --input "$TMP/c.input" --chain B >"$TMP/chain.log" 2>&1; then
  bad "a missing chain was accepted"
else
  ok "a missing chain is rejected"
fi
reject "the missing chain is named" "too_few_residues" "$TMP/chain.log"

printf '>short\nACDE\n' > "$TMP/short.fasta"
if ./bin/anastasis import-pdb "$PDB" --out "$TMP/f.cy" --input "$TMP/f.input" --fasta "$TMP/short.fasta" >"$TMP/fasta.log" 2>&1; then
  bad "a mismatched FASTA override was accepted"
else
  ok "a mismatched FASTA override is rejected"
fi
reject "the FASTA mismatch is named" "fasta_length_mismatch" "$TMP/fasta.log"

printf '>bad\nACD-X\n' > "$TMP/bad.fasta"
if ./bin/anastasis import-pdb "$PDB" --out "$TMP/g.cy" --input "$TMP/g.input" --fasta "$TMP/bad.fasta" >"$TMP/badfasta.log" 2>&1; then
  bad "an invalid FASTA override was accepted"
else
  ok "an invalid FASTA override is rejected"
fi
reject "the invalid FASTA is named" "invalid_fasta" "$TMP/badfasta.log"

# --- 6. the kernel is integer-only ----------------------------------------
ok_if "the emitted model typechecks" "$COYOTE" check "$MODEL"
awk '/^rev host fn step/{on=1} on{print} /^}/{if(on){exit}}' "$MODEL" > "$TMP/kernel.txt"
if [ -s "$TMP/kernel.txt" ]; then
  ok "the reversible step was extracted"
else
  bad "the reversible step was not found"
fi
# scan code only: comments legitimately contain '//', not operators
sed 's://.*$::' "$TMP/kernel.txt" > "$TMP/kernel_code.txt"
for pat in '\*' '/' 'sqrt' 'float' 'ashr'; do
  if grep -q -- "$pat" "$TMP/kernel_code.txt"; then
    bad "the reversible kernel contains forbidden token: $pat"
  else
    ok "the reversible kernel contains no '$pat'"
  fi
done
if grep -qE '\b(min|max|clamp|cap|bound)\b' "$TMP/kernel_code.txt"; then
  bad "the reversible kernel contains a clamp or bound"
else
  ok "the reversible kernel contains no clamp or bound"
fi
if grep -q '^rev host fn step' "$MODEL"; then
  ok "the step is declared reversible"
else
  bad "the step is not declared reversible"
fi

# --- 7. deterministic simulation and bit-exact recovery -------------------
"$COYOTE" run "$MODEL" --cpu >"$TMP/run1.log" 2>&1
"$COYOTE" run "$MODEL" --cpu >"$TMP/run2.log" 2>&1
if cmp -s "$TMP/run1.log" "$TMP/run2.log"; then
  ok "the simulation is byte-for-byte deterministic"
else
  bad "the simulation is not deterministic"
fi
contains "the simulation reports 20 residues" "residues 20" "$TMP/run1.log"
contains "the simulation has 19 covalent bonds" "bonds 19" "$TMP/run1.log"
contains "the simulation has 18 bond-angle restraints" "angles 18" "$TMP/run1.log"
contains "the simulation has 17 dihedral restraints" "dihedrals 17" "$TMP/run1.log"
contains "the simulation has 33 nonbonded contacts" "contacts 33" "$TMP/run1.log"
contains "the forward run recovers bit-exactly" "recovered 1" "$TMP/run1.log"

e0="$(awk '$1 == "energy_start" { print $2; exit }' "$TMP/run1.log")"
e1="$(awk '$1 == "energy_end" { print $2; exit }' "$TMP/run1.log")"
if [ -n "$e0" ] && [ -n "$e1" ] && [ "$e1" -lt "$e0" ]; then
  ok "the force field lowers the energy ($e0 -> $e1)"
else
  bad "the force field did not lower the energy ($e0 -> $e1)"
fi

# folded must differ from the input, rewound must equal it exactly
awk '/^folded_coord/{print $3, $4, $5}' "$TMP/run1.log" > "$TMP/folded.xyz"
awk '/^rewound_coord/{print $3, $4, $5}' "$TMP/run1.log" > "$TMP/rewound.xyz"
awk '/^coord /{print $3, $4, $5}' "$INPUT" > "$TMP/input.xyz"
if cmp -s "$TMP/rewound.xyz" "$TMP/input.xyz"; then
  ok "the rewound conformation is the input structure, bit for bit"
else
  bad "the rewound conformation differs from the input structure"
fi
if cmp -s "$TMP/folded.xyz" "$TMP/input.xyz"; then
  bad "the folded conformation is identical to the input (no motion)"
else
  moved="$(paste "$TMP/folded.xyz" "$TMP/input.xyz" | awk '$1!=$4||$2!=$5||$3!=$6{n++} END{print n+0}')"
  if [ "$moved" -eq 20 ]; then
    ok "all 20 atoms moved under the force field"
  else
    bad "only $moved atoms moved under the force field"
  fi
fi
awk '
  { x[NR]=$1; y[NR]=$2; z[NR]=$3 }
  END {
    bad=0
    for (i=2; i<=NR; i++) {
      dx=x[i]-x[i-1]; dy=y[i]-y[i-1]; dz=z[i]-z[i-1]
      d=sqrt(dx*dx+dy*dy+dz*dz)
      if (d < 3300 || d > 4400) bad=1
    }
    exit bad
  }
' "$TMP/folded.xyz"
if [ $? -eq 0 ]; then
  ok "every covalent bond stays within 3.3-4.4 A"
else
  bad "a covalent bond left the 3.3-4.4 A band"
fi

# --- 8. revcheck, therm, rev_emit -----------------------------------------
"$COYOTE" revcheck "$MODEL" >"$TMP/revcheck.log" 2>&1
contains "the inverse is exact: max|Δ| 0.000000" "max|Δ| 0.000000" "$TMP/revcheck.log"
if grep -q 'inv∘f = id' "$TMP/revcheck.log"; then
  ok "revcheck proves inv∘f = id"
else
  bad "revcheck did not prove inv∘f = id"
fi

"$COYOTE" therm "$MODEL" >"$TMP/therm.log" 2>&1
contains "the netlist has zero garbage bits" "garbage 0 bits" "$TMP/therm.log"
contains "the Landauer floor is 0 J at 300 K" "Landauer 0.000e0 J" "$TMP/therm.log"

"$COYOTE" rev_emit "$MODEL" -o /dev/null >"$TMP/emit.log" 2>&1
if grep -q 'step gates=' "$TMP/emit.log" 2>/dev/null; then
  ok "rev_emit lowered the step to gates"
else
  bad "rev_emit did not report a lowered step"
  tail -10 "$TMP/emit.log" >&2 || true
fi
if grep -q 'garbage=0' "$TMP/emit.log" 2>/dev/null; then
  ok "the lowered netlist has zero maximum garbage"
else
  bad "the lowered netlist reports garbage"
fi
if grep -qE 'step gates=[1-9][0-9]*' "$TMP/emit.log" 2>/dev/null; then
  ok "the lowered netlist is non-empty"
else
  bad "the lowered netlist is empty"
fi

# --- 9. the certificate holds every claim ---------------------------------
if "$COYOTE" certify --check "$CERT" >"$TMP/cert.log" 2>&1; then
  ok "certify --check accepts the certificate"
else
  bad "certify --check rejected the certificate"
  tail -20 "$TMP/cert.log" >&2 || true
fi
contains "certificate verifies" "certificate verified" "$TMP/cert.log"
for claim in compiles differential_privacy encrypted_reversible gate_reversible \
             legacy_port lineage_carrying model_artifact noninterference parity \
             replay_determinism reversible reversible_training session_types \
             thermodynamic_budget translation_validation; do
  if grep -q "\"$claim\"" "$CERT"; then
    ok "certificate carries claim: $claim"
  else
    bad "certificate is missing claim: $claim"
  fi
done

# --- 10. PDB export reproduces the experimental coordinates ---------------
if ./bin/anastasis export-offlattice --pdb "$TMP/folded.pdb" \
     --input "$INPUT" --source 1L2Y >"$TMP/export.log" 2>&1; then
  ok "anastasis export-offlattice runs"
else
  bad "anastasis export-offlattice failed"
  tail -24 "$TMP/export.log" >&2 || true
fi
REW="$TMP/rewound.pdb"
contains "export reports the rewound structure matches" "rewound_matches input_structure" "$TMP/export.log"
contains "export reports the folded structure moved" "folded_moved from the input structure" "$TMP/export.log"
contains "export reports all atoms moved" "moved_atoms 20" "$TMP/export.log"
if [ -f "$TMP/folded.pdb" ] && [ -f "$REW" ]; then
  ok "export wrote both folded and rewound PDB files"
else
  bad "export did not write both PDB files"
fi
contains "the folded PDB has a HEADER" "HEADER" "$TMP/folded.pdb"
contains "the folded PDB terminates with END" "END" "$TMP/folded.pdb"
if [ "$(grep -c '^ATOM' "$TMP/folded.pdb")" -eq 20 ]; then
  ok "the folded PDB has 20 C-alpha atoms"
else
  bad "the folded PDB does not have 20 C-alpha atoms"
fi
if [ "$(grep -c '^CONECT' "$TMP/folded.pdb")" -eq 19 ]; then
  ok "the folded PDB has 19 sequential CONECT bonds"
else
  bad "the folded PDB does not have 19 CONECT bonds"
fi
if cmp -s "$TMP/folded.pdb" "$REW"; then
  bad "folded and rewound structures are identical"
else
  ok "the folded structure differs from the rewound input"
fi

# rewound coordinates must equal the input PDB's model-1 C-alpha columns
awk '/^MODEL/{m++} m<=1 && /^ATOM/ && substr($0,13,4) ~ /CA/ {print substr($0,31,24)}' "$PDB" > "$TMP/pdb_in.xyz"
awk '/^ATOM/ {print substr($0,31,24)}' "$REW" > "$TMP/pdb_out.xyz"
if cmp -s "$TMP/pdb_in.xyz" "$TMP/pdb_out.xyz"; then
  ok "the rewound PDB coordinates are exactly the input PDB coordinates"
else
  bad "the rewound PDB coordinates differ from the input PDB"
fi
pdb_sha="$(sed -n 's/^REMARK   4 CERTIFICATE SHA256 //p' "$TMP/folded.pdb" | head -1)"
if [ "$pdb_sha" = "$(sha "$CERT")" ]; then
  ok "the PDB binds the certificate by SHA-256"
else
  bad "the PDB certificate digest is wrong ($pdb_sha)"
fi

# --- 11. the host tape verifies offline, and tampering is rejected --------
if ./bin/anastasis verify "$TAPE" >"$TMP/verify.log" 2>&1; then
  ok "anastasis verify accepts the off-lattice tape"
else
  bad "anastasis verify rejected the off-lattice tape"
  tail -24 "$TMP/verify.log" >&2 || true
fi
for claim in "program hash matches" "certificate hash matches" \
             "every claim in" "recovered the initial conformation bit-exactly" \
             "digest reproduced"; do
  if grep -q "$claim" "$TMP/verify.log"; then
    ok "host verifier checked: $claim"
  else
    bad "host verifier did not report: $claim"
  fi
done

tamper() {
  local label="$1" sedexpr="$2" out="$TMP/tampered.tape"
  sed "$sedexpr" "$TAPE" > "$out"
  if ./bin/anastasis verify "$out" >"$TMP/tamper.log" 2>&1; then
    bad "$label was accepted"
  else
    ok "$label is rejected"
  fi
}
tamper "a changed trajectory digest" \
  's/"value": "[0-9a-f]\{64\}"/"value": "0000000000000000000000000000000000000000000000000000000000000000"/'
tamper "a changed program hash" \
  's/"program_sha256": "[0-9a-f]\{64\}"/"program_sha256": "0000000000000000000000000000000000000000000000000000000000000000"/'
tamper "a changed certificate hash" \
  's/"certificate_sha256": "[0-9a-f]\{64\}"/"certificate_sha256": "0000000000000000000000000000000000000000000000000000000000000000"/'

# --- 12. no Python, no external scientific stack ---------------------------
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
printf '\033[32m✓ %d checks passed — off-lattice proteins simulate and rewind bit-exactly\033[0m\n' "$PASS"
