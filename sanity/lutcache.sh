#!/usr/bin/env bash
# ----------------------------------------------------------------------------
# TROLL Look-Up-Table (LUT) cache test
#
# Exercises the LUT cache (CACHE_LUT in include/troll_defines.hpp). The cache
# is supposed to be reproducible: the file name only depends on the inputs and
# on the model version, and identical inputs must give a byte-identical file
# wherever TROLL_CACHE_DIR points. Changing an input must change the cache.
#
#   1. TROLL is compiled by the caller (make check-lut). This script only
#      verifies at runtime that the cache is actually used (CACHE_LUT on).
#   2. one 1-day run computes the LUTs and writes a cache file in
#      $TROLL_CACHE_DIR (the file name is a hash of the inputs + version)
#   3. a second identical run loads the LUTs from the cache (no recomputation)
#   4. the same run with another TROLL_CACHE_DIR produces the same file name
#      and a bit-identical cache file
#   5. changing one input (Cair) changes the cache file name and its content
#
# All runs use a copy of example/global_inputs.txt derived with sed (never the
# original file), 1 day long (LUTs are computed at initialisation). The cache
# directories live under the output directory: nothing is written to the user's
# OS cache (~/.cache/troll/...) and the repository stays clean.
#
# Usage:  sanity/lutcache.sh --troll PATH [--out DIR] [--cachedirs DIR_A DIR_B]
#
# --troll     path to the TROLL executable (built with CACHE_LUT)
# --out       working and output directory (default: <cwd>/sanity_runs/lut)
# --cachedirs two directories used as $TROLL_CACHE_DIR
#             (default: <out>/cache-dirs/a and <out>/cache-dirs/b)
# ----------------------------------------------------------------------------
set -euo pipefail

SANITY="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SANITY/.." && pwd)"
EX="$ROOT/example"

TROLL_EXE=""
OUT=""
CACHE_A=""
CACHE_B=""

NBITER=1  # LUTs are computed at initialisation, one day is enough
CAIR=370  # perturbed value; example/global_inputs.txt has Cair 375

usage() { sed -n '3,29p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

while [ $# -gt 0 ]; do
    case "$1" in
        --troll) TROLL_EXE="$2"; shift 2 ;;
        --out) OUT="$2"; shift 2 ;;
        --cachedirs) CACHE_A="$2"; CACHE_B="$3"; shift 3 ;;
        -h|--help) usage 0 ;;
        *) echo "Unknown option: $1"; usage 1 ;;
    esac
done

[ -n "$TROLL_EXE" ] && [ -x "$TROLL_EXE" ] || { echo "Give the TROLL executable with --troll PATH"; exit 2; }
[ -n "$OUT" ] || OUT="$(pwd)/sanity_runs/lut"
rm -rf "$OUT"; mkdir -p "$OUT"
[ -n "$CACHE_A" ] || CACHE_A="$OUT/cache-dirs/a"
[ -n "$CACHE_B" ] || CACHE_B="$OUT/cache-dirs/b"

# --- inputs: sed-derived copies, never the originals -------------------------
IN="$OUT/global_inputs.txt"
sed -E -e "s/^nbiter[[:space:]]+[0-9]+/nbiter\t$NBITER/" \
    "$EX/global_inputs.txt" > "$IN"
# perturbed copy for step 5: only Cair differs from $IN
IN_CAIR="$OUT/global_inputs_cair${CAIR}.txt"
sed -E -e "s/^Cair[[:space:]]+[0-9]+/Cair\t$CAIR/" "$IN" > "$IN_CAIR"

# --- helpers -----------------------------------------------------------------
run_troll() { # $1 input file, $2 output prefix, $3 TROLL_CACHE_DIR, $4 log file
    local input="$1" outpre="$2" cachedir="$3" log="$4"
    TROLL_CACHE_DIR="$cachedir" "$TROLL_EXE" -i"$input" -s"$EX/species.txt" \
        -m"$EX/daily_climate.txt" -d"$EX/halfhourly_climate.txt" -p"$EX/soil.txt" \
        -o"$outpre" > "$log" 2>&1 \
        || { echo "TROLL failed, see $log"; tail -20 "$log"; exit 1; }
}
lut_name() { grep -oE 'lut_[0-9a-f]{16}\.bin' "$1" | head -1; }
fail() { echo "FAIL: $1"; exit 1; }
sha256() { if command -v sha256sum >/dev/null 2>&1; then sha256sum "$@"; else shasum -a 256 "$@"; fi; }

echo "=== LUT cache test ==="
echo "run dir : $OUT"
echo "inputs  : $IN (nbiter=$NBITER, _NONRANDOM kept as in the example)"
echo "cache  A: $CACHE_A"
echo "cache  B: $CACHE_B"
echo

# --- Step 1/5: TROLL must have been built with CACHE_LUT ---------------------
# 'make check-lut' builds TROLL first (cmake DEPENDS); CACHE_LUT is verified
# for real in step 2, where the first run must write a cache file.
echo "Step 1/5: TROLL built with CACHE_LUT (built by 'make check-lut'): $TROLL_EXE"

# --- Step 2/5: first run computes the LUTs and writes the cache --------------
echo
echo "Step 2/5: 1-day run with TROLL_CACHE_DIR=$CACHE_A writes the cache"
run_troll "$IN" "$OUT/run-a" "$CACHE_A" "$OUT/troll-a.log"
grep -q "Writing LUT cache file:" "$OUT/troll-a.log" \
    || fail "no 'Writing LUT cache file:' in the log — is CACHE_LUT defined in include/troll_defines.hpp?"
LUT_A="$(lut_name "$OUT/troll-a.log")"
[ -n "$LUT_A" ] || fail "could not find the cache file name in the log"
[ -f "$CACHE_A/$LUT_A" ] || fail "cache file $CACHE_A/$LUT_A was not created"
echo "  wrote $CACHE_A/$LUT_A"

# --- Step 3/5: a second identical run loads the LUTs from the cache ----------
echo
echo "Step 3/5: second identical run loads the LUTs from the cache"
run_troll "$IN" "$OUT/run-a2" "$CACHE_A" "$OUT/troll-a2.log"
grep -q "Loaded LUTs from cache:" "$OUT/troll-a2.log" \
    || fail "second run did not load the LUTs (no 'Loaded LUTs from cache:' in the log)"
if grep -q "Writing LUT cache file:" "$OUT/troll-a2.log"; then
    fail "second run recomputed the LUTs instead of loading the cache"
fi
echo "  loaded $CACHE_A/$LUT_A"

# --- Step 4/5: another cache dir gives the same name and bit-identical file --
echo
echo "Step 4/5: same run with TROLL_CACHE_DIR=$CACHE_B → bit-identical cache file"
run_troll "$IN" "$OUT/run-b" "$CACHE_B" "$OUT/troll-b.log"
LUT_B="$(lut_name "$OUT/troll-b.log")"
if [ "$LUT_B" != "$LUT_A" ]; then
    fail "cache file name changed with the cache directory: $LUT_A vs $LUT_B"
fi
if ! cmp -s "$CACHE_A/$LUT_A" "$CACHE_B/$LUT_B"; then
    fail "cache files differ between cache directories (expected bit-identical)"
fi
echo "  $CACHE_B/$LUT_B identical to $CACHE_B/$LUT_B"
#echo "  $(sha256 "$CACHE_A/$LUT_A")"
#echo "  $(sha256 "$CACHE_A/$LUT_B")"

# --- Step 5/5: changing an input changes the cache ---------------------------
echo
echo "Step 5/5: changing Cair ($(awk '$1 == "Cair" {print $2}' "$IN") → $CAIR) changes the cache"
run_troll "$IN_CAIR" "$OUT/run-c" "$CACHE_B" "$OUT/troll-c.log"
LUT_C="$(lut_name "$OUT/troll-c.log")"
if [ "$LUT_C" = "$LUT_A" ]; then
    fail "cache file name did not change with Cair"
fi
if cmp -s "$CACHE_B/$LUT_A" "$CACHE_B/$LUT_C"; then
    fail "cache content identical after changing Cair (expected different LUTs)"
fi
echo "  $CACHE_B/$LUT_C differs from $CACHE_B/$LUT_A"
echo
echo "All LUT cache checks passed."
