#!/bin/bash
# fastga_shared.sh pair <TGT> <QRY> | self <ACC>
# Align with FastGA-shared (tool/fastga-joint-index) using the indexes that ALREADY EXIST
# (genome/<ACC>/<ACC>.gix + .1gdb, built by fastga_index.sh).  Passing .gix paths hands straight
# to the alignment driver (FastGA-shared-core) and builds NO index: neither a joint v4 index nor
# anything under .fastga-shared/.  If a .gix is missing this FAILS rather than silently building.
# Output rules copied from fastga_pair.sh / fastga_self.sh: write .tmp, bgzip -t, rename; a
# timeout or nonzero status is a failure and is logged, never an empty file.
set -uo pipefail
MODE=$1; R=/scratch/10779/shuocao2374/VGP
J=/scratch/10779/shuocao2374/tool/fastga-joint-index/build
BGZIP=/work2/10779/shuocao2374/stampede3/miniconda3/bin/bgzip
T=${FASTGA_THREADS:-32}; LIMIT=${FASTGA_TIMEOUT:-28800}
export PATH=$J:$PATH
if [[ $MODE == pair ]]; then
  A=$2; Q=$3; OUT=$R/raw/${A}_vs_${Q}.paf.gz; ARGS=("$R/genome/$A/$A.gix" "$R/genome/$Q/$Q.gix"); NEED="$A $Q"
else
  A=$2; OUT=$R/raw_self/${A}.self.paf.gz; ARGS=("$R/genome/$A/$A.gix"); NEED="$A"
fi
[[ -s $OUT && $(stat -c %s "$OUT") -gt 28 ]] && exit 0
# C-tier tasks (-T48) against genomes in raw_fill/defer.list die with "Out of memory (Allocating cache)" after
# reading the whole index; refuse them at once. They are collected in raw_fill/r2/giant.cmd.
if [[ $MODE == pair && $T -eq 48 && -s $R/raw_fill/defer.list ]] && printf '%s\n' "$2" "$3" | grep -qxFf "$R/raw_fill/defer.list"; then echo "DEFERRED: $2 $3" >&2; exit 1; fi
for x in $NEED; do [[ -s $R/genome/$x/$x.gix && -s $R/genome/$x/$x.1gdb ]] || { echo "FAIL: no prebuilt index for $x" >&2; exit 1; }; done
mkdir -p "$(dirname "$OUT")" "$R/fastga_shared_logs"
LOG=$R/fastga_shared_logs/$(basename "$OUT" .paf.gz).log
mkdir -p "${FASTGA_TMPBASE:-/tmp}"; scratch=$(mktemp -d "${FASTGA_TMPBASE:-/tmp}/fgsh.XXXXXX"); TMP=$OUT.tmp.$$
trap 'rm -f "$TMP"; rm -rf -- "$scratch"' EXIT
timeout -k 30 "$LIMIT" "$J/FastGA-shared" -T"$T" -P"$scratch" -pafx "${ARGS[@]}" 2> "$LOG" | "$BGZIP" -c > "$TMP"
rc=("${PIPESTATUS[@]}")
if [[ ${rc[0]} -eq 124 || ${rc[0]} -eq 137 ]]; then printf '%s\t%s\ttimeout_%ss\t%s\n' "$MODE" "$NEED" "$LIMIT" "$(date '+%F %T')" >> $R/fastga_shared_logs/timeouts.tsv; echo "FAIL: timeout $NEED" >&2; exit 1; fi
[[ ${rc[0]} -eq 0 && ${rc[1]} -eq 0 ]] || { echo "FAIL: $MODE $NEED rc=${rc[*]} (see $LOG)" >&2; exit 1; }
[[ $(stat -c %s "$TMP") -gt 28 ]] || { echo "FAIL: empty PAF $NEED" >&2; exit 1; }
"$BGZIP" -t "$TMP" 2>/dev/null || { echo "FAIL: truncated bgzf $NEED" >&2; exit 1; }
mv -f "$TMP" "$OUT"; rm -f "$LOG"
