#!/bin/bash
# sweepga_samplehap.sh <TGT> <QRY>  -- 1:1 filter of one same-sample hap1<->hap2 raw FastGA PAF.
# Same parameter set as the project's `cmaes` dataset (swg.cmd), so the numbers are comparable:
#   --scaffold-jump 70k --scaffold-overlap 0.2206 --scaffold-dist 50k --num-mappings 1:1
# (A 1:1-only run with defaults was tried and dropped: on GCA_963082865.1->GCA_963082875.1 it kept
# 213 records / 1.92 Mb of query vs 3,155 / 2.43 Mb here; the choice was to match cmaes.)
# Output goes to cmaes_samplehap/, NOT cmaes/: cmaes/ is the 581-distinct-species set and
# these pairs (same sample) must not leak into it.
# Written to .tmp and renamed after bgzip -t. A BGZF with no records is exactly 28 bytes and
# would look finished to a `-s` guard, so <=28 bytes is treated as a FAILURE here, not as output.
set -uo pipefail
T=$1; Q=$2; R=/scratch/10779/shuocao2374/VGP
IN=$R/raw/${T}_vs_${Q}.paf.gz; OUT=$R/cmaes_samplehap/${T}_vs_${Q}.paf.gz; TMP=$OUT.tmp.$$
[[ -s $OUT ]] && [[ $(stat -c %s "$OUT") -gt 28 ]] && exit 0
[[ $(stat -c %s "$IN" 2>/dev/null || echo 0) -gt 28 ]] || { echo "FAIL: no usable raw $IN" >&2; exit 1; }
trap 'rm -f "$TMP"' EXIT
sweepga -t "${SWG_THREADS:-8}" --scaffold-jump 70k --scaffold-overlap 0.2206 --scaffold-dist 50k \
    --num-mappings 1:1 "$IN" 2> "$R/cmaes_samplehap/logs/${T}_vs_${Q}.log" | bgzip -c -l 9 -@ 2 > "$TMP"
rc=("${PIPESTATUS[@]}")
[[ ${rc[0]} -eq 0 && ${rc[1]} -eq 0 ]] || { echo "FAIL: $T $Q rc=${rc[*]}" >&2; exit 1; }
[[ $(stat -c %s "$TMP") -gt 28 ]] || { echo "FAIL: $T $Q filtered result is empty" >&2; exit 1; }
bgzip -t "$TMP" || { echo "FAIL: truncated $T $Q" >&2; exit 1; }
mv -f "$TMP" "$OUT"; rm -f "$R/cmaes_samplehap/logs/${T}_vs_${Q}.log"
