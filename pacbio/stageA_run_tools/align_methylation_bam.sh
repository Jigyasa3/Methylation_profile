#!/bin/bash
# Align an unaligned nanopore BAM (dorado, MM/ML modified-base tags) or PacBio HiFi BAM (jasmine MM/ML tags)
# to a reference, keeping the tags,
# so MicrobeMod call_methylation / modkit can use it.
#   samtools fastq -T MM,ML,MN  ->  minimap2 -ax map-ont -y  ->  samtools sort + index, flagstat, coverage
# PacBio change: PacBio input (detect_platform in env.sh) is aligned with -ax map-hifi instead of map-ont;
# the platform is written to <outdir>/platform.txt for the call_methylation steps. Nanopore is unchanged.
# Usage: align_methylation_bam.sh <unaligned.bam> <reference.fasta> <outdir> <prefix> [threads=8]
# Output: <outdir>/<prefix>.aligned.sorted.bam(.bai), <prefix>.flagstat.txt, <prefix>.coverage.tsv, .done
# Needs: minimap2, samtools on PATH.
set -euo pipefail
BAM=$1; REF=$2; OUT=$3; P=$4; T=${5:-8}
source "$(dirname "$0")/../env.sh"   # tools and databases (edit ../env.sh)
mkdir -p "$OUT"
[ -f "$OUT/.done" ] && { echo "alignment already done: $OUT"; exit 0; }
PLAT=$(detect_platform "$BAM"); case $PLAT in pacbio) PRESET=map-hifi;; ont) PRESET=map-ont;;
  *) echo "ERROR: unknown platform $PLAT"; exit 1;; esac
echo "platform: $PLAT -> minimap2 -ax $PRESET"; echo "$PLAT" > "$OUT/platform.txt"
echo "minimap2 $(minimap2 --version), $(samtools --version | head -1)"
echo "unaligned reads with MM tag (first 1000): $(samtools view "$BAM" | head -1000 | grep -c $'\tMM:Z:' || true)/1000"
rm -rf "$OUT/sort_tmp"; mkdir -p "$OUT/sort_tmp"
samtools fastq -@ 2 -T MM,ML,MN "$BAM" \
  | minimap2 -ax "$PRESET" -y -t "$T" "$REF" - \
  | samtools sort -@ 4 -m 2G -T "$OUT/sort_tmp/s" -o "$OUT/$P.aligned.sorted.bam.part" -
mv "$OUT/$P.aligned.sorted.bam.part" "$OUT/$P.aligned.sorted.bam"
rm -rf "$OUT/sort_tmp"
samtools index "$OUT/$P.aligned.sorted.bam"
samtools flagstat "$OUT/$P.aligned.sorted.bam" > "$OUT/$P.flagstat.txt"
samtools coverage "$OUT/$P.aligned.sorted.bam" > "$OUT/$P.coverage.tsv"
echo "aligned reads with MM tag (first 1000 mapped): $(samtools view -F 4 "$OUT/$P.aligned.sorted.bam" | head -1000 | grep -c $'\tMM:Z:' || true)/1000"
head -8 "$OUT/$P.flagstat.txt"
touch "$OUT/.done"
