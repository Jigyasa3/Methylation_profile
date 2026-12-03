#!/bin/bash
# MicrobeMod v1.5.1 annotate_rm (restriction-modification genes; prodigal gene calling), as in the smoke test:
#   MicrobeMod annotate_rm -f <genome.fasta> -o <prefix> -d <outdir> -t <threads>
# Usage: run_microbemod_annotate_rm.sh <genome.fasta> <outdir> <prefix> [threads=8]
# Needs: /tools/bin/MicrobeMod wrapper (DB /tools/db/microbemod) from rubinlab-tools.
set -euo pipefail
FNA=$1; OUT=$2; P=$3; T=${4:-8}
export PATH=/tools/bin:$PATH
[ -f "$OUT/.done" ] && { echo "annotate_rm already done: $OUT"; exit 0; }
rm -rf "$OUT"; mkdir -p "$OUT"
MicrobeMod annotate_rm -f "$FNA" -o "$P" -d "$OUT" -t "$T"
ls -la "$OUT"; head -20 "$OUT/$P.rm.genes.tsv" 2>/dev/null || true
touch "$OUT/.done"
