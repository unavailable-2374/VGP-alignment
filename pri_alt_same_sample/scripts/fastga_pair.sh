#!/bin/bash
# fastga_pair.sh <TARGET_ACC> <QUERY_ACC>
#
# Align one ordered pair with FastGA against the PREBUILT indexes and write
#     fastga/<TARGET>_vs_<QUERY>.paf.gz
#
# FastGA runs with -k, so any index it has to build is KEPT beside the genome and
# every later pair reuses it -- indexing is what dominates FastGA's runtime.
# Prebuilding via fastga_index.sh is still the recommended stage 1: with 112 tasks
# per node, a cold start would have dozens of tasks racing to build the SAME
# genome's index at once (duplicated work, and concurrent writers to one .gix).
# A missing index is therefore a warning, not an error -- the run still succeeds.
#
# Output is written to a .tmp and renamed only after bgzip -t passes, so an
# interrupted job can never leave a truncated .paf.gz that the [ -s ] guard
# would later mistake for finished work.
#
# EVERY RUN IS BOUNDED BY A TIMEOUT.  FastGA enters a single-threaded infinite
# loop on certain genome pairs: on 2026-09-08 four jobs had each finished 4799 of
# 4800 tasks and had been held for 34 hours by 14 stragglers, one worker thread
# spinning at 100% CPU with zero bytes of output and zero bytes of stderr.  The
# same pairs hung on 2026-08-10, 08-20, 08-24 and 09-07, so it is deterministic,
# not transient.  pylauncher waits for every task, so one such pair holds 24
# cores, and four of them held 24 NODES for a day and a half.
#
# The timeout does not fix FastGA; it bounds the damage and, just as important,
# RECORDS the pair in $OUTDIR/../fastga_timeouts.tsv instead of letting it
# disappear into a job that never ends.  14 pairs out of 613,536 is 0.002%, and
# knowing which 14 is worth more than hanging on them.  Raise FASTGA_TIMEOUT if
# legitimate large pairs start appearing in that file.

set -uo pipefail

TGT="${1:?usage: fastga_pair.sh <target_acc> <query_acc>}"
QRY="${2:?usage: fastga_pair.sh <target_acc> <query_acc>}"
ROOT="${VGP_ROOT:-/scratch/10779/shuocao2374/VGP}"
BIN="${FASTGA_BIN:-/home1/10779/shuocao2374/.cargo/bin}"
BGZIP="${BGZIP:-/work2/10779/shuocao2374/stampede3/miniconda3/bin/bgzip}"
THREADS="${FASTGA_THREADS:-24}"
OUTDIR="${FASTGA_OUT:-$ROOT/fastga}"

OUT="$OUTDIR/${TGT}_vs_${QRY}.paf.gz"
TMP="$OUT.tmp.$$"

log() { printf '[%s] %s_vs_%s %s\n' "$(date +%H:%M:%S)" "$TGT" "$QRY" "$*" >&2; }

[[ -s "$OUT" ]] && exit 0

for A in "$TGT" "$QRY"; do
    [[ -s "$ROOT/genome/$A/$A.fna.gz" ]] || { log "FAIL: no fasta for $A"; exit 1; }
    [[ -s "$ROOT/genome/$A/$A.gix" ]] || log "warn: no .gix for $A, FastGA will build it (-k keeps it)"
done

mkdir -p "$OUTDIR"
trap 'rm -f "$TMP"' EXIT

# -pafx: CIGAR with =/X, matching the existing wfmash-derived paf so the
# downstream paf_stats / cov_single / busco_match parsers need no change.
# -k: keep any .1gdb/.gix FastGA had to build, so the next pair touching this
# genome reuses it instead of paying the indexing cost again.
# -P must be a short node-local path. Two reasons: FastGA's scratch traffic would
# otherwise hammer the shared filesystem with 112 concurrent tasks per node, and
# pointing -P at a long path was observed to segfault the binary outright.
# Genomes are passed as bare roots (no extension) -- FastGA resolves .gix/.1gdb
# itself, and the explicit-.gix form is the one that crashed.
FGA_TMP="${FASTGA_TMP:-/tmp}"
# 4 h against a ~6 min mean and a 1.7 h chunk-wide span for 399 tasks: generous
# for the largest pairs (the biggest assembly here is 12.8 GB gzipped) while
# capping a hang at 4 h instead of forever.
TIMEOUT="${FASTGA_TIMEOUT:-14400}"
FAILLOG="${FASTGA_FAILLOG:-$ROOT/fastga_timeouts.tsv}"

timeout -k 30 "$TIMEOUT" \
    "$BIN/FastGA" -T"$THREADS" -k -P"$FGA_TMP" -pafx \
    "$ROOT/genome/$TGT/$TGT" "$ROOT/genome/$QRY/$QRY" \
    2> "$OUTDIR/${TGT}_vs_${QRY}.log" \
    | "$BGZIP" -c > "$TMP"
rc=("${PIPESTATUS[@]}")

if [[ "${rc[0]}" -eq 124 || "${rc[0]}" -eq 137 ]]; then
    # append-with-a-single-write so concurrent tasks on 6 nodes do not interleave
    printf '%s\t%s\t%s\t%s\n' "$TGT" "$QRY" "timeout_${TIMEOUT}s" "$(date '+%F %T')" \
        >> "$FAILLOG"
    log "FAIL: FastGA exceeded ${TIMEOUT}s and was killed (recorded in $FAILLOG)"
    exit 1
fi
[[ "${rc[0]}" -eq 0 ]] || { log "FAIL: FastGA rc=${rc[0]} (see .log)"; exit 1; }
[[ "${rc[1]}" -eq 0 ]] || { log "FAIL: bgzip rc=${rc[1]}"; exit 1; }
"$BGZIP" -t "$TMP" 2>/dev/null || { log "FAIL: truncated bgzf"; exit 1; }

mv -f "$TMP" "$OUT"
rm -f "$OUTDIR/${TGT}_vs_${QRY}.log"
exit 0
