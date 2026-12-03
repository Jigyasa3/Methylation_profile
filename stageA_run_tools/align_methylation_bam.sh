#!/bin/bash
# Align an unaligned nanopore BAM (dorado, MM/ML modified-base tags) to a reference, keeping the tags,
# so MicrobeMod call_methylation / modkit can use it.
#   samtools fastq -T MM,ML,MN  ->  minimap2 -ax map-ont -y  ->  samtools sort + index, flagstat, coverage
# Usage: align_methylation_bam.sh <unaligned.bam> <reference.fasta> <outdir> <prefix> [threads=8]
# Output: <outdir>/<prefix>.aligned.sorted.bam(.bai), <prefix>.flagstat.txt, <prefix>.coverage.tsv, .done
# Needs: /tools/metag/bin (minimap2, samtools) from rubinlab-tools.
set -euo pipefail
BAM=$1; REF=$2; OUT=$3; P=$4; T=${5:-8}
export PATH=/tools/metag/bin:$PATH
mkdir -p "$OUT"
[ -f "$OUT/.done" ] && { echo "alignment already done: $OUT"; exit 0; }
echo "minimap2 $(minimap2 --version), $(samtools --version | head -1)"
echo "unaligned reads with MM tag (first 1000): $(samtools view "$BAM" | head -1000 | grep -c $'\tMM:Z:' || true)/1000"
rm -rf "$OUT/sort_tmp"; mkdir -p "$OUT/sort_tmp"
samtools fastq -@ 2 -T MM,ML,MN "$BAM" \
  | minimap2 -ax map-ont -y -t "$T" "$REF" - \
  | samtools sort -@ 4 -m 2G -T "$OUT/sort_tmp/s" -o "$OUT/$P.aligned.sorted.bam.part" -
mv "$OUT/$P.aligned.sorted.bam.part" "$OUT/$P.aligned.sorted.bam"
rm -rf "$OUT/sort_tmp"
samtools index "$OUT/$P.aligned.sorted.bam"
samtools flagstat "$OUT/$P.aligned.sorted.bam" > "$OUT/$P.flagstat.txt"
samtools coverage "$OUT/$P.aligned.sorted.bam" > "$OUT/$P.coverage.tsv"
echo "aligned reads with MM tag (first 1000 mapped): $(samtools view -F 4 "$OUT/$P.aligned.sorted.bam" | head -1000 | grep -c $'\tMM:Z:' || true)/1000"
head -8 "$OUT/$P.flagstat.txt"
touch "$OUT/.done"
