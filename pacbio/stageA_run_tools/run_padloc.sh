#!/bin/bash
# PADLOC 2.0.0 on a nucleotide FASTA (PADLOC runs prodigal itself), same command as the smoke test:
#   padloc --fna <genome.fasta> --outdir <outdir> --cpu <threads>
# No CRISPR-array input (--crispr needs CRISPRDetect, not installed; user chose to skip it 2026-10-08),
# so the output has no CRISPR_array rows.
# Usage: run_padloc.sh <genome.fasta> <outdir> [threads=8]
# Needs: bin/padloc wrapper (PADLOC_SIF, PADLOC_DB in ../env.sh).
set -euo pipefail
FNA=$1; OUT=$2; T=${3:-8}
source "$(dirname "$0")/../env.sh"   # tools and databases (edit ../env.sh)
[ -f "$OUT/.done" ] && { echo "padloc already done: $OUT"; exit 0; }
rm -rf "$OUT"; mkdir -p "$OUT"   # PADLOC needs the outdir to exist
padloc --fna "$FNA" --outdir "$OUT" --cpu "$T"
ls "$OUT"
csv=$(ls "$OUT"/*_padloc.csv 2>/dev/null || true)
if [ -n "$csv" ]; then echo "systems:"; tail -n +2 "$csv" | cut -d, -f1,3 | sort -u | cut -d, -f2 | sort | uniq -c
else echo "no *_padloc.csv written (PADLOC found no systems)"; fi
touch "$OUT/.done"
