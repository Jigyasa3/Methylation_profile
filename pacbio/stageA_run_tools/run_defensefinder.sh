#!/bin/bash
# DefenseFinder 3.0.0, plain MacSyFinder models (no -e/-g ML), same command as the rubinlab-tools smoke test:
#   defense-finder run -w <threads> -o <outdir> <genome.fasta>
# Usage: run_defensefinder.sh <genome.fasta> <outdir> [threads=8]
# Needs: bin/defense-finder wrapper (DEFENSEFINDER_ENV, DEFENSEFINDER_MODELS in ../env.sh).
set -euo pipefail
FNA=$1; OUT=$2; T=${3:-8}
source "$(dirname "$0")/../env.sh"   # tools and databases (edit ../env.sh)
[ -f "$OUT/.done" ] && { echo "defensefinder already done: $OUT"; exit 0; }
rm -rf "$OUT"   # remove a partial earlier attempt
defense-finder run -w "$T" -o "$OUT" "$FNA"
ls "$OUT"; cut -f2-4,8 "$OUT"/*_defense_finder_systems.tsv
touch "$OUT/.done"
