#!/bin/sh
# tools/gen_safetensors.sh — pack tensor data into safetensors files.
#
# Reads examples/offlattice_tensor_data.txt (emitted by the Coyote generator
# tools/gen_offlattice_tensor.cy) and writes four I64 safetensors files:
#
#   models/offlattice_rest.safetensors   rest  I64 [N,3]  row-major
#   models/offlattice_pairs.safetensors  pairs I64 [N,2]  row-major
#   models/offlattice_types.safetensors  types I64 [N]
#   models/offlattice_gains.safetensors  gains I64 [4]
#
# Safetensors layout: u64 little-endian JSON-header length, the JSON header,
# then raw row-major little-endian i64 payloads.
#
# Pure POSIX sh. No Python: Coyote `write_file` is UTF-8 text and cannot
# emit raw payload bytes >= 0x80, so the (mechanical, value-free) byte
# emission lives here; every number comes from the Coyote-generated data
# file, and prove11.sh verifies the payloads value-for-value.
set -eu

ROOT="$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)"
cd "$ROOT"

# Arguments: $1 = data file (default: the 20-residue tensor data)
#            $2 = file prefix  (default: offlattice_)
#            $3 = output dir   (default: models)
DATA="${1:-examples/offlattice_tensor_data.txt}"
PREFIX="${2:-offlattice_}"
OUT="${3:-models}"
mkdir -p "$OUT"

if [ ! -f "$DATA" ]; then
    echo "error: $DATA not found; run gen11 first" >&2
    exit 1
fi

N_TERMS=$(awk '$1 == "n_terms" { print $2 }' "$DATA")
if [ -z "$N_TERMS" ]; then
    echo "error: n_terms missing in $DATA" >&2
    exit 1
fi

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis-pkg.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT

# emit_i64 VALUE FILE — append VALUE as 8 little-endian two's-complement bytes.
emit_i64() {
    _v=$1
    _f=$2
    _i=0
    while [ "$_i" -lt 8 ]; do
        _b=$(( _v & 255 ))
        printf "\\$(printf '%03o' "$_b")" >> "$_f"
        _v=$(( _v >> 8 ))
        _i=$(( _i + 1 ))
    done
}

# write_safetensors OUTFILE JSON BINFILE — header length + JSON + payload.
write_safetensors() {
    _out=$1
    _json=$2
    _bin=$3
    : > "$_out"
    _len=$(printf '%s' "$_json" | wc -c | tr -d ' ')
    emit_i64 "$_len" "$_out"
    printf '%s' "$_json" >> "$_out"
    cat "$_bin" >> "$_out"
}

# --- rest: I64 [N,3] -----------------------------------------------------------
: > "$TMP/rest.bin"
awk '$1 == "rest" { print $3, $4, $5 }' "$DATA" > "$TMP/rest.txt"
while read -r x y z; do
    emit_i64 "$x" "$TMP/rest.bin"
    emit_i64 "$y" "$TMP/rest.bin"
    emit_i64 "$z" "$TMP/rest.bin"
done < "$TMP/rest.txt"
_rest_bytes=$(( N_TERMS * 3 * 8 ))
_rest_json="{\"__metadata__\":{\"format\":\"safetensors\"},\"rest\":{\"dtype\":\"I64\",\"shape\":[$N_TERMS,3],\"data_offsets\":[0,$_rest_bytes]}}"
write_safetensors "$OUT/${PREFIX}rest.safetensors" "$_rest_json" "$TMP/rest.bin"

# --- pairs: I64 [N,2] ----------------------------------------------------------
: > "$TMP/pairs.bin"
awk '$1 == "pairs" { print $3, $4 }' "$DATA" > "$TMP/pairs.txt"
while read -r a b; do
    emit_i64 "$a" "$TMP/pairs.bin"
    emit_i64 "$b" "$TMP/pairs.bin"
done < "$TMP/pairs.txt"
_pairs_bytes=$(( N_TERMS * 2 * 8 ))
_pairs_json="{\"__metadata__\":{\"format\":\"safetensors\"},\"pairs\":{\"dtype\":\"I64\",\"shape\":[$N_TERMS,2],\"data_offsets\":[0,$_pairs_bytes]}}"
write_safetensors "$OUT/${PREFIX}pairs.safetensors" "$_pairs_json" "$TMP/pairs.bin"

# --- types: I64 [N] ------------------------------------------------------------
: > "$TMP/types.bin"
awk '$1 == "ttype" { print $3 }' "$DATA" > "$TMP/types.txt"
while read -r t; do
    emit_i64 "$t" "$TMP/types.bin"
done < "$TMP/types.txt"
_types_bytes=$(( N_TERMS * 8 ))
_types_json="{\"__metadata__\":{\"format\":\"safetensors\"},\"types\":{\"dtype\":\"I64\",\"shape\":[$N_TERMS],\"data_offsets\":[0,$_types_bytes]}}"
write_safetensors "$OUT/${PREFIX}types.safetensors" "$_types_json" "$TMP/types.bin"

# --- gains: I64 [4] ------------------------------------------------------------
: > "$TMP/gains.bin"
awk '$1 == "gains" { for (i = 2; i <= NF; i++) print $i }' "$DATA" > "$TMP/gains.txt"
while read -r g; do
    emit_i64 "$g" "$TMP/gains.bin"
done < "$TMP/gains.txt"
_gains_json='{"__metadata__":{"format":"safetensors"},"gains":{"dtype":"I64","shape":[4],"data_offsets":[0,32]}}'
write_safetensors "$OUT/${PREFIX}gains.safetensors" "$_gains_json" "$TMP/gains.bin"

echo "wrote $OUT/${PREFIX}rest.safetensors"
echo "wrote $OUT/${PREFIX}pairs.safetensors"
echo "wrote $OUT/${PREFIX}types.safetensors"
echo "wrote $OUT/${PREFIX}gains.safetensors"
