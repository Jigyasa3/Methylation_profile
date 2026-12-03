#!/bin/bash
# MicrobeMod v1.5.1 call_methylation (modkit pileup + motif calling; defaults: 6mA,5mC,4mC,5hmC, python motif
# caller), as in the smoke test, on a BAM aligned with align_methylation_bam.sh (MM/ML tags kept):
#   MicrobeMod call_methylation -b <aligned.bam> -r <genome.fasta> -o <prefix> -d <outdir> -t <threads>
# Usage: run_microbemod_call_methylation.sh <aligned.sorted.bam> <genome.fasta> <outdir> <prefix> [threads=8]
# Needs: bin/MicrobeMod wrapper (MICROBEMOD_ENV, MODKIT_ENV in ../env.sh).
set -euo pipefail
BAM=$1; FNA=$2; OUT=$3; P=$4; T=${5:-8}
source "$(dirname "$0")/../env.sh"   # tools and databases (edit ../env.sh)
# PacBio change: PacBio (jasmine tags: 6mA genome-wide, 5mC only at CpG, no 4mC) -> -m 6mA only;
# nanopore -> MicrobeMod defaults, as in the original pipeline.
PLAT=$(detect_platform "$BAM"); MODS=$(microbemod_mod_types "$PLAT"); echo "platform: $PLAT -> --methylation_types $MODS"
[ -f "$OUT/.done" ] && { echo "call_methylation already done: $OUT"; exit 0; }
rm -rf "$OUT"; mkdir -p "$OUT"
MicrobeMod call_methylation -b "$BAM" -r "$FNA" -o "$P" -d "$OUT" -t "$T" -m "$MODS"
ls -la "$OUT"
echo "== motifs =="; cat "$OUT/${P}_motifs.tsv" 2>/dev/null || true
echo "methylated sites: $(($(wc -l < "$OUT/${P}_methylated_sites.tsv") - 1))" 2>/dev/null || true
touch "$OUT/.done"
