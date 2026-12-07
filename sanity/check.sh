#!/usr/bin/env bash
# ----------------------------------------------------------------------------
# TROLL regression test
#
# Runs the current build on a test case and compares its outputs with the
# reference outputs stored in sanity/golden/<case>/.
#
#   bitwise   (default)  every output file must be byte-identical to the
#                        reference (SHA-256 of each file). Use on the pinned
#                        CI platform: a change meant to leave results
#                        unchanged must pass this.
#   tolerance            stand-level files only, numeric fields compared with
#                        a relative tolerance (default 1e-4) and an absolute
#                        floor (default 1e-6). Use on other platforms (macOS,
#                        other compilers), where fused multiply-add changes
#                        the last digits.
#
# Usage:  sanity/check.sh --troll PATH [--case example|stand] [--mode bitwise|tolerance]
#                         [--rtol X] [--atol X] [--out DIR] [--update-golden] [--build-info STR]
#
# --update-golden rewrites sanity/golden/<case>/ from this build. Only do this
# in a pull request that changes results on purpose, and say so in the PR.
# ----------------------------------------------------------------------------
set -euo pipefail

SANITY="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SANITY/.." && pwd)"
EX="$ROOT/example"

TROLL_EXE=""
CASE="example"
MODE="bitwise"
RTOL="1e-4"
ATOL="1e-6"
OUT=""
UPDATE=false
BUILD_INFO=""
# stand-level files compared in tolerance mode
TOL_FILES='_(sumstats|water_balance|LAIprofile|LAIdynamics|litterfall)\.txt$'
# reference files kept in full (for tolerance mode and for diagnosing a bitwise failure)
KEEP_MAX_KB=128

usage() { sed -n '3,22p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

while [ $# -gt 0 ]; do
    case "$1" in
        --troll) TROLL_EXE="$2"; shift 2 ;;
        --case) CASE="$2"; shift 2 ;;
        --mode) MODE="$2"; shift 2 ;;
        --rtol) RTOL="$2"; shift 2 ;;
        --atol) ATOL="$2"; shift 2 ;;
        --out) OUT="$2"; shift 2 ;;
        --update-golden) UPDATE=true; shift ;;
        --build-info) BUILD_INFO="$2"; shift 2 ;;
        -h|--help) usage 0 ;;
        *) echo "Unknown option: $1"; usage 1 ;;
    esac
done

[ -n "$TROLL_EXE" ] && [ -x "$TROLL_EXE" ] || { echo "Give the TROLL executable with --troll PATH"; exit 2; }
case "$MODE" in bitwise|tolerance) ;; *) echo "--mode must be bitwise or tolerance"; exit 2 ;; esac

# --- test cases --------------------------------------------------------------
# example : the example configuration from bare ground, 200 x 200 m, 100 days
# stand   : an established 1 ha stand (712 trees >= 10 cm dbh, 88 t/ha AGB)
#           restarted from an inventory, example parameters, 365 days
case "$CASE" in
    example) NBITER=100; SIDE=200; EXTRA=() ;;
    stand)
        NBITER=365; SIDE=100
        FX="$SANITY/fixtures/stand_1ha" ;;
    *) echo "Unknown case: $CASE (example or stand)"; exit 2 ;;
esac
GOLDEN="$SANITY/golden/${CASE}_n${NBITER}"

[ -n "$OUT" ] || OUT="$(pwd)/sanity_runs/$CASE"
rm -rf "$OUT"; mkdir -p "$OUT"

sed -E -e "s/^nbiter[[:space:]]+[0-9]+/nbiter	$NBITER/" \
       -e "s/^cols[[:space:]]+[0-9]+/cols	$SIDE/" \
       -e "s/^rows[[:space:]]+[0-9]+/rows	$SIDE/" \
       "$EX/global_inputs.txt" > "$OUT/global_inputs.txt"
if [ "$CASE" = stand ]; then
    gzip -dc "$FX/forest.txt.gz" > "$OUT/forest.txt"
    EXTRA=(-f"$OUT/forest.txt" -w"$FX/SWC3D.txt")
fi

echo "=== TROLL regression test: case $CASE ($NBITER days), mode $([ "$UPDATE" = true ] && echo update-golden || echo "$MODE") ==="
mkdir -p "$OUT/run"
"$TROLL_EXE" -i"$OUT/global_inputs.txt" -s"$EX/species.txt" -m"$EX/daily_climate.txt" \
    -d"$EX/halfhourly_climate.txt" -p"$EX/soil.txt" ${EXTRA[@]+"${EXTRA[@]}"} \
    -o"$OUT/run/run" > "$OUT/troll.log" 2>&1 || { echo "TROLL failed, see $OUT/troll.log"; tail -20 "$OUT/troll.log"; exit 1; }
rm -f "$OUT/forest.txt"
# run time is the only line expected to change between identical runs
sed -i.bak '/Average computation time/d' "$OUT/run/run_info.txt" && rm -f "$OUT/run/run_info.txt.bak"

sha() { if command -v sha256sum >/dev/null 2>&1; then sha256sum "$@"; else shasum -a 256 "$@"; fi; }
checksums() { (cd "$1" && sha *.txt | LC_ALL=C sort -k2); }

if [ "$UPDATE" = true ]; then
    rm -rf "$GOLDEN"; mkdir -p "$GOLDEN"
    checksums "$OUT/run" > "$GOLDEN/SHA256SUMS"
    for f in "$OUT"/run/*.txt; do
        [ "$(wc -c < "$f")" -le $((KEEP_MAX_KB * 1024)) ] && cp "$f" "$GOLDEN/"
    done
    {
        echo "Reference outputs for case $CASE ($NBITER days)"
        echo "commit:   $(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo unknown)$(git -C "$ROOT" diff --quiet HEAD -- src include 2>/dev/null || echo ' (+ uncommitted changes)')"
        echo "date:     $(date -u +%Y-%m-%d)"
        echo "platform: $(uname -sm)$( [ -r /etc/os-release ] && . /etc/os-release && echo ", $PRETTY_NAME")"
        echo "build:    ${BUILD_INFO:-not given}"
        echo "SHA256SUMS covers all $(wc -l < "$GOLDEN/SHA256SUMS" | tr -d ' ') output files; files up to $KEEP_MAX_KB KB are stored in full."
    } > "$GOLDEN/README"
    echo "Reference updated: ${GOLDEN#$ROOT/} ($(du -sk "$GOLDEN" | cut -f1) KB). Commit it with the change that explains it."
    exit 0
fi

[ -f "$GOLDEN/SHA256SUMS" ] || { echo "No reference in ${GOLDEN#$ROOT/}: run with --update-golden first"; exit 2; }

if [ "$MODE" = bitwise ]; then
    checksums "$OUT/run" > "$OUT/SHA256SUMS"
    fail=0
    while read -r h name; do
        new=$(awk -v n="$name" '$2 == n {print $1}' "$OUT/SHA256SUMS")
        if [ -z "$new" ]; then echo "$name [MISSING]"; fail=$((fail + 1))
        elif [ "$new" != "$h" ]; then echo "$name [DIFF]"; fail=$((fail + 1))
        fi
    done < "$GOLDEN/SHA256SUMS"
    while read -r h name; do
        grep -q " $name\$" "$GOLDEN/SHA256SUMS" || { echo "$name [NEW: not in reference]"; fail=$((fail + 1)); }
    done < "$OUT/SHA256SUMS"
    total=$(wc -l < "$GOLDEN/SHA256SUMS" | tr -d ' ')
    echo "-----------------------------------"
    if [ $fail -eq 0 ]; then
        echo "All $total files are identical to the reference."
        exit 0
    fi
    echo "$fail of $total files differ from the reference (bitwise)."
    echo
    echo "Size of the differences in the stand-level files:"
    python3 "$SANITY/compare.py" "$GOLDEN" "$OUT/run" --reference-only --include "$TOL_FILES" \
        --rtol "$RTOL" --atol "$ATOL" --max-report 2 || true
    echo
    echo "If this change is meant to alter results, regenerate the reference (make golden) and say so in the PR."
    echo "On a platform other than the CI one (e.g. macOS), use: make check-tolerance"
    exit 1
fi

# tolerance mode
python3 "$SANITY/compare.py" "$GOLDEN" "$OUT/run" --reference-only --include "$TOL_FILES" \
    --rtol "$RTOL" --atol "$ATOL"
