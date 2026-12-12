#!/usr/bin/env bash
# ANASTASIS — Phase 9 proof harness (real protein ingestion, PDB, host tape).
#
# Proves, fail-closed, that:
#   1. the FASTA importer validates input and rejects anything invalid;
#   2. the emitted Trp-cage model is byte-reproducible from the FASTA;
#   3. the model is bit-exactly reversible (inv∘f = id, Δ0);
#   4. it lowers to a zero-garbage, zero-Landauer reversible netlist;
#   5. certify --check holds all fifteen claims;
#   6. the PDB exporter writes a folded structure and a bit-exact rewound
#      extended chain, deterministically, bound to the certificate;
#   7. the host tape verifies offline and any tampering is rejected;
#   8. a 42-residue sequence emits a correct two-word model;
#   9. no Python or external scientific library is used anywhere.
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

TRP_FASTA="examples/trp_cage_1l2y.fasta"
AMY_FASTA="examples/amyloid_beta_42.fasta"
MODEL="src/trp_cage.cy"
CERT="certs/trp_cage.cert.json"
ENC="certs/trp_cage.enc.json"
TAPE="tapes/trp_cage.tape"
FOLDED="docs/trp_cage_folded.pdb"
REWOUND="docs/trp_cage_rewound.pdb"

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis9.XXXXXX")"
cleanup() { rm -rf "$TMP"; rm -f import_job.txt export_job.txt; }
trap cleanup EXIT
mkdir -p "$TMP/regen"

PASS=0
FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

# ok_if <label> <command...>
ok_if() {
  local label="$1"; shift
  if "$@" >/dev/null 2>&1; then ok "$label"; else bad "$label"; fi
}

# contains <label> <needle> <file>
contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -12 "$3" >&2 || true; fi
}

sha() { shasum -a 256 "$1" | awk '{print $1}'; }

echo "anastasis — Phase 9 harness (protein ingestion, PDB, host tape)"
echo "engine: $COYOTE"
echo

# --- 1. tools typecheck -----------------------------------------------------
for f in tools/import_fasta.cy tools/export_pdb.cy tools/tape_host.cy; do
  ok_if "$f typechecks" "$COYOTE" check "$f"
done

# --- 2. CLI reports the release --------------------------------------------
if ./bin/anastasis version >"$TMP/version.log" 2>&1; then
  ok "anastasis version runs"
else
  bad "anastasis version failed"
fi
if grep -qE '^anastasis [0-9]+\.[0-9]+\.[0-9]+$' "$TMP/version.log"; then
  ok "CLI reports a semantic version"
else
  bad "CLI does not report a semantic version"
fi
contains "CLI exposes the protein model" "src/trp_cage.cy" "$TMP/version.log"

# --- 3. the benchmark FASTAs are the real sequences ------------------------
trp_hdr="$(head -1 "$TRP_FASTA")"
trp_seq="$(tail -1 "$TRP_FASTA")"
if [ "$trp_hdr" = ">1L2Y|Trp-cage miniprotein (20 residues)" ] && [ "$trp_seq" = "NLYIQWLKDGGPSSGRPPPS" ]; then
  ok "trp-cage FASTA is the real 20-residue 1L2Y sequence"
else
  bad "trp-cage FASTA header or sequence is wrong"
fi
amy_hdr="$(head -1 "$AMY_FASTA")"
amy_seq="$(tail -1 "$AMY_FASTA")"
if [ "$amy_hdr" = ">1IYT|Amyloid-beta 1-42 (42 residues)" ] && [ "$amy_seq" = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA" ]; then
  ok "amyloid-beta FASTA is the real 42-residue 1IYT sequence"
else
  bad "amyloid-beta FASTA header or sequence is wrong"
fi

# --- 4. import is validated and rejects bad input, fail-closed -------------
printf '>bad\nACD-X\n' > "$TMP/bad.fasta"
if ./bin/anastasis import "$TMP/bad.fasta" --out "$TMP/bad.cy" >"$TMP/bad.log" 2>&1; then
  bad "an invalid residue was accepted"
else
  ok "an invalid residue is rejected (non-zero exit)"
fi
contains "invalid input reports the offending residue" "invalid_residue" "$TMP/bad.log"

printf '>empty\n' > "$TMP/empty.fasta"
if ./bin/anastasis import "$TMP/empty.fasta" --out "$TMP/empty.cy" >"$TMP/empty.log" 2>&1; then
  bad "an empty sequence was accepted"
else
  ok "an empty sequence is rejected (non-zero exit)"
fi
contains "empty input is named" "empty_sequence" "$TMP/empty.log"

if ./bin/anastasis import "$TMP/does_not_exist.fasta" --out "$TMP/x.cy" >"$TMP/missing.log" 2>&1; then
  bad "a missing FASTA was accepted"
else
  ok "a missing FASTA is rejected (non-zero exit)"
fi

printf 'ACDE\n' > "$TMP/noheader.fasta"
if ./bin/anastasis import "$TMP/noheader.fasta" --out "$TMP/nh.cy" >"$TMP/noheader.log" 2>&1; then
  bad "a headerless sequence was accepted"
else
  ok "a headerless sequence is rejected (non-zero exit)"
fi
contains "headerless input is named" "missing_header" "$TMP/noheader.log"

printf '>one\nACDE\n>two\nFGHI\n' > "$TMP/multi.fasta"
if ./bin/anastasis import "$TMP/multi.fasta" --out "$TMP/multi.cy" >"$TMP/multi.log" 2>&1; then
  bad "a multi-record FASTA was accepted"
else
  ok "a multi-record FASTA is rejected (non-zero exit)"
fi
contains "multi-record input is named" "multiple_records" "$TMP/multi.log"

# --- 5. the committed model is byte-reproducible from the FASTA ------------
printf '%s\n%s\n%s\n%s\n' "$TRP_FASTA" "$TMP/regen/trp_cage.cy" "100000" "123456789" > import_job.txt
if "$COYOTE" run tools/import_fasta.cy --cpu >"$TMP/import.log" 2>&1; then
  ok "the importer runs"
else
  bad "the importer failed"
  tail -20 "$TMP/import.log" >&2 || true
fi
rm -f import_job.txt
contains "Trp-cage imports as 20 residues" "length 20" "$TMP/import.log"
contains "Trp-cage HP bitmask is correct" "hp_bitmask 01110110000000000000" "$TMP/import.log"
contains "Trp-cage has 5 hydrophobic residues" "hydrophobic 5" "$TMP/import.log"
contains "Trp-cage has 15 polar residues" "polar 15" "$TMP/import.log"
contains "the importer reports success" "result ok" "$TMP/import.log"
if cmp -s "$MODEL" "$TMP/regen/trp_cage.cy"; then
  ok "src/trp_cage.cy is byte-identical to importer output"
else
  bad "src/trp_cage.cy does not match the importer output"
fi

# --- 6. the model is deterministic and recovers bit-exactly ----------------
ok_if "the emitted model typechecks" "$COYOTE" check "$MODEL"
"$COYOTE" run "$MODEL" --cpu >"$TMP/run1.log" 2>&1
"$COYOTE" run "$MODEL" --cpu >"$TMP/run2.log" 2>&1
if cmp -s "$TMP/run1.log" "$TMP/run2.log"; then
  ok "the fold is byte-for-byte deterministic"
else
  bad "the fold is not deterministic"
fi
contains "the fold recovers the initial conformation" "recovered 1" "$TMP/run1.log"
contains "the fold reports 20 residues" "residues 20" "$TMP/run1.log"
contains "the fold reaches the committed best energy" "best_energy -2" "$TMP/run1.log"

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

"$COYOTE" rev_emit "$MODEL" -o "$TMP/trp.net.json" >"$TMP/emit.log" 2>&1
if grep -q '"verdict":"pass"\|"verdict": "pass"' "$TMP/trp.net.json"; then
  ok "rev_emit verdict is pass"
else
  bad "rev_emit verdict is not pass"
fi
if grep -q '"garbage_bits_max":0\|"garbage_bits_max": 0' "$TMP/trp.net.json"; then
  ok "the lowered netlist has zero maximum garbage"
else
  bad "the lowered netlist reports garbage"
fi

# --- 7. the encrypted claim -------------------------------------------------
contains "enc_rev is faithful" '"faithful":true' "$ENC"
contains "enc_rev has inverse labels" '"inverse_labels":true' "$ENC"
contains "enc_rev has zero label collisions" '"valid_label_collisions":0' "$ENC"
contains "enc_rev holds" '"held":true' "$ENC"

# --- 8. the certificate holds every claim ----------------------------------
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

# --- 9. PDB export: folded + bit-exact rewound chain -----------------------
if ./bin/anastasis export --pdb "$TMP/folded.pdb" >"$TMP/export.log" 2>&1; then
  ok "anastasis export --pdb runs"
else
  bad "anastasis export --pdb failed"
  tail -20 "$TMP/export.log" >&2 || true
fi
REW="$TMP/rewound.pdb"
contains "export reports the rewound chain matches" "rewound_matches initial_extended_chain" "$TMP/export.log"
if [ -f "$TMP/folded.pdb" ] && [ -f "$REW" ]; then
  ok "export wrote both folded and rewound PDB files"
else
  bad "export did not write both PDB files"
fi
contains "folded PDB has a HEADER" "HEADER" "$TMP/folded.pdb"
contains "folded PDB terminates with END" "END" "$TMP/folded.pdb"
if [ "$(grep -c '^ATOM' "$TMP/folded.pdb")" -eq 20 ]; then
  ok "folded PDB has 20 C-alpha atoms"
else
  bad "folded PDB does not have 20 C-alpha atoms"
fi
if [ "$(grep -c '^CONECT' "$TMP/folded.pdb")" -eq 19 ]; then
  ok "folded PDB has 19 sequential CONECT bonds"
else
  bad "folded PDB does not have 19 CONECT bonds"
fi

# every rewound C-alpha must sit at (i-1)*3.8 A on the x axis, y = z = 0
if awk '
  /^ATOM/ {
    i = $2 + 0
    want = sprintf("%.3f", (i - 1) * 3.8)
    if ($7 != want || $8 != "0.000" || $9 != "0.000") { bad = 1 }
    n++
  }
  END { if (n != 20 || bad) exit 1 }
' "$REW"; then
  ok "the rewound chain is exactly the extended (i·3.8, 0, 0) conformation"
else
  bad "the rewound chain is not the extended conformation"
fi
if cmp -s "$TMP/folded.pdb" "$REW"; then
  bad "folded and rewound structures are identical"
else
  ok "the folded structure differs from the rewound chain"
fi
if cmp -s "$TMP/folded.pdb" "$FOLDED"; then
  ok "the committed folded PDB is byte-identical to a fresh export"
else
  bad "the committed folded PDB does not match a fresh export"
fi
pdb_sha="$(sed -n 's/^REMARK   4 CERTIFICATE SHA256 //p' "$TMP/folded.pdb" | head -1)"
if [ "$pdb_sha" = "$(sha "$CERT")" ]; then
  ok "the PDB binds the certificate by SHA-256"
else
  bad "the PDB certificate digest is wrong ($pdb_sha)"
fi

# --- 10. the host tape verifies offline, and tampering is rejected ---------
if ./bin/anastasis verify "$TAPE" >"$TMP/verify.log" 2>&1; then
  ok "anastasis verify accepts the host tape"
else
  bad "anastasis verify rejected the host tape"
  tail -20 "$TMP/verify.log" >&2 || true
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

# --- 11. a 42-residue sequence emits a correct two-word model --------------
if ./bin/anastasis import "$AMY_FASTA" --out "$TMP/amy.cy" --steps 2000 >"$TMP/amy.log" 2>&1; then
  ok "amyloid-beta imports"
else
  bad "amyloid-beta import failed"
  tail -20 "$TMP/amy.log" >&2 || true
fi
contains "amyloid-beta imports as 42 residues" "length 42" "$TMP/amy.log"
contains "amyloid-beta HP bitmask is correct" \
  "hp_bitmask 010100000101000011111001000001110111001111" "$TMP/amy.log"
if grep -q 'w1: i64' "$TMP/amy.cy"; then
  ok "42 residues emit a two-word packed conformation"
else
  bad "42 residues did not emit a second word"
fi
ok_if "the two-word model typechecks" "$COYOTE" check "$TMP/amy.cy"
"$COYOTE" run "$TMP/amy.cy" --cpu >"$TMP/amy.run" 2>&1
contains "the two-word fold recovers bit-exactly" "recovered 1" "$TMP/amy.run"
"$COYOTE" revcheck "$TMP/amy.cy" >"$TMP/amy.rev" 2>&1
contains "the two-word inverse is exact" "max|Δ| 0.000000" "$TMP/amy.rev"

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
printf '\033[32m✓ %d checks passed — real proteins ingest, fold, export, and rewind bit-exactly\033[0m\n' "$PASS"
