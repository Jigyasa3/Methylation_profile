#!/bin/bash
# Step 8c: MicrobeMod v1.5.1 call_methylation re-run with relaxed thresholds (step 5 used the defaults 10 / 0.9):
#   --min_strand_coverage   minimum per-strand coverage to call a site methylated (also gates motif discovery)
#   --percent_cutoff_streme fraction of methylated reads a site needs to be passed to motif discovery
# Everything else stays at MicrobeMod's defaults (6mA,5mC,4mC,5hmC; python motif caller; confidence 0.66;
# percent_methylation_cutoff 0.66), same input BAM/reference as step 5.
# Usage: run_microbemod_call_methylation_8c.sh <aligned.sorted.bam> <genome.fasta> <outdir> <prefix>
#            [min_strand_coverage=3] [percent_cutoff_streme=0.8] [threads=8]
# <outdir> may be a mount point: it is emptied, not removed. Skipped if .done exists with the same parameters;
# refuses to run if .done exists with different ones (use a new outdir for new parameters).
# Needs: bin/MicrobeMod wrapper (MICROBEMOD_ENV, MODKIT_ENV in ../env.sh).
set -euo pipefail
BAM=$1; FNA=$2; OUT=$3; P=$4; COV=${5:-3}; PCT=${6:-0.8}; T=${7:-8}
source "$(dirname "$0")/../env.sh"   # tools and databases (edit ../env.sh)
# PacBio change: PacBio (jasmine tags: 6mA genome-wide, 5mC only at CpG, no 4mC) -> -m 6mA only;
# nanopore -> MicrobeMod defaults, as in the original pipeline.
PLAT=$(detect_platform "$BAM"); MODS=$(microbemod_mod_types "$PLAT"); echo "platform: $PLAT -> --methylation_types $MODS"
PARAMS="min_strand_coverage=$COV percent_cutoff_streme=$PCT methylation_types=$MODS"
if [ -f "$OUT/.done" ]; then
  if [ "$(cat "$OUT/params.txt" 2>/dev/null)" = "$PARAMS" ]; then echo "call_methylation 8c already done: $OUT ($PARAMS)"; exit 0; fi
  echo "ERROR: $OUT/.done exists with different parameters ($(cat "$OUT/params.txt" 2>/dev/null)); not overwriting"; exit 1
fi
mkdir -p "$OUT"; find "$OUT" -mindepth 1 -maxdepth 1 ! -name logs -exec rm -rf {} +
echo "$PARAMS" > "$OUT/params.txt"
MicrobeMod call_methylation -b "$BAM" -r "$FNA" -o "$P" -d "$OUT" -t "$T" -m "$MODS" \
  --min_strand_coverage "$COV" --percent_cutoff_streme "$PCT"
ls -la "$OUT"
echo "== motifs =="; cat "$OUT/${P}_motifs.tsv" 2>/dev/null || true
echo "methylated sites: $(($(wc -l < "$OUT/${P}_methylated_sites.tsv") - 1))" 2>/dev/null || true
touch "$OUT/.done"
