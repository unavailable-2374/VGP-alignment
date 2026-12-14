#!/bin/bash
# fastga_index.sh <ACCESSION>
#
# Build the FastGA index for one genome, in place under genome/<ACC>/ :
#     <ACC>.1gdb    GDB header      (FAtoGDB)
#     <ACC>.1ano    annotation
#     .<ACC>.bps    packed bases    (hidden - keep it, FastGA needs it)
#     <ACC>.gix     k-mer index     (GIXmake)
#
# Build once, reuse across every pair -- indexing dominates FastGA's runtime, so
# the 613,536-pair stage must never rebuild these.
#
# GIXmake quirks this script works around:
#   * the 2-argument form emits <target>.gix.gix (double extension)
#   * naming a target outside the .1gdb's directory segfaults
#   -> only the 1-argument in-place form is safe: GIXmake <root>.1gdb
#
# Idempotent: exits 0 immediately if .gix and .1gdb are already present.

set -uo pipefail

ACC="${1:?usage: fastga_index.sh <ACCESSION>}"
ROOT="${VGP_ROOT:-/scratch/10779/shuocao2374/VGP}"
BIN="${FASTGA_BIN:-/home1/10779/shuocao2374/.cargo/bin}"
THREADS="${GIX_THREADS:-8}"

DIR="$ROOT/genome/$ACC"
FA="$DIR/$ACC.fna.gz"
GDB="$DIR/$ACC.1gdb"
GIX="$DIR/$ACC.gix"

log() { printf '[%s] %s %s\n' "$(date +%H:%M:%S)" "$ACC" "$*" >&2; }

[[ -s "$GIX" && -s "$GDB" ]] && exit 0
[[ -s "$FA" ]] || { log "FAIL: no fasta at $FA"; exit 1; }

# ------------------------------------------------------------------ GDB
# A half-written GDB from a killed job would be silently reused, so rebuild
# whenever the .gix is missing -- the GDB alone is cheap (seconds).
if [[ ! -s "$GDB" ]]; then
    rm -f "$GDB" "$DIR/$ACC.1ano" "$DIR/.$ACC.bps"
    "$BIN/FAtoGDB" "$FA" "$GDB" || { log "FAIL: FAtoGDB"; exit 1; }
    [[ -s "$GDB" ]] || { log "FAIL: FAtoGDB produced no .1gdb"; exit 1; }
fi

# ------------------------------------------------------------------ GIX
# In-place form only (see header). Writes $DIR/$ACC.gix next to the .1gdb.
rm -f "$GIX"
"$BIN/GIXmake" -T"$THREADS" "$GDB" || { log "FAIL: GIXmake"; rm -f "$GIX"; exit 1; }
[[ -s "$GIX" ]] || { log "FAIL: GIXmake produced no .gix"; exit 1; }

log "ok  gdb=$(du -h "$GDB" | cut -f1)  gix=$(du -h "$GIX" | cut -f1)"
exit 0
