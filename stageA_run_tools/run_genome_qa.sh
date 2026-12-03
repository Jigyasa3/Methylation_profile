#!/bin/bash
# Genome quality assessment of the reference used for the homology searches (pipeline step "1q", after the
# alignment, since the read checks use its BAM). Report only: the reference is never changed.
#   1 assembly statistics   seqkit stats -a, QUAST (no reference)            -> <outdir>/quast/
#   2 completeness          CheckM2 predict                                  -> <outdir>/checkm2/
#   3 circularity           junction-spanning reads, end clipping, end overlap, dnaA position
#                           (prodigal + hmmsearch with KEGG K02313)          -> <outdir>/dnaA/
#   4 read support          coverage + clip hotspots in 1 kb windows (all primary alignments)
#   5 alignment quality     mapping summary, MAPQ, split reads, read length + clipping (all alignments)
# Checks 3-4 and the report: genome_qa.py (Python standard library + samtools, minimap2).
# Every output stays in <outdir>: <prefix>_genome_qa_report.txt, _genome_qa_summary.tsv, _contigs.tsv, and
#   1_assembly/ (seqkit, QUAST)  2_checkm2/ (CheckM2)  3_circularity/ (dnaA)  4_read_support/ (coverage windows,
#   flagged regions)  5_alignment/ (mapping summary, read length + clipping)
# Usage: run_genome_qa.sh <genome.fasta> <aligned.sorted.bam> <outdir> <prefix> [threads=8]
# Tools from PATH (env.sh is sourced when it is next to this script): seqkit, quast, checkm2, prodigal, hmmsearch,
# samtools, minimap2, python3. Overridable: CHECKM2DB, DNAA_HMM, DNAA_THRESHOLD, PY.
# Retry-safe: skipped when <outdir>/.done exists (delete it to rerun).
set -euo pipefail
FNA=$1; BAM=$2; OUT=$3; P=$4; T=${5:-8}
HERE=$(cd "$(dirname "$0")" && pwd)
[ -f "$HERE/env.sh" ] && source "$HERE/env.sh"
PY=${PY:-python3}
CHECKM2DB=${CHECKM2DB:-/tools/db/checkm2/CheckM2_database/uniref100.KO.1.dmnd}   # CheckM2 1.0.1 DB
DNAA_HMM=${DNAA_HMM:-/tools/db/kofam/profiles/K02313.hmm}   # KEGG KOfam dnaA profile
DNAA_THRESHOLD=${DNAA_THRESHOLD:-129.33}   # KEGG ko_list adaptive threshold for K02313 (dnaA)
[ -f "$OUT/.done" ] && { echo "genome QA already done: $OUT"; exit 0; }
mkdir -p "$OUT"

echo "-- 1 assembly statistics $(date -u +%T)"
mkdir -p "$OUT/1_assembly"; rm -rf "$OUT/1_assembly/quast"
seqkit stats -a -T "$FNA" > "$OUT/1_assembly/${P}_seqkit_stats.tsv"
quast "$FNA" -o "$OUT/1_assembly/quast" -t "$T" --min-contig 0 > "$OUT/1_assembly/quast.log" 2>&1 \
  || echo "WARNING: QUAST failed (see $OUT/1_assembly/quast.log)"

echo "-- 2 CheckM2 $(date -u +%T)"
rm -rf "$OUT/2_checkm2"; mkdir -p "$OUT/2_checkm2"
# the CheckM2 container needs the genome under a bound path: copy it into the output folder
# temp files on node-local disk (multiprocessing cleanup fails on NFS). The DIAMOND binary in the CheckM2 1.0.1
# container needs AVX2: run it on a node whose CPU has AVX2 (otherwise "Illegal instruction").
mkdir -p "$OUT/2_checkm2/input"; cp -L "$FNA" "$OUT/2_checkm2/input/$P.fasta"
CM2TMP=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/checkm2.XXXXXX")
TMPDIR=$CM2TMP checkm2 predict -i "$OUT/2_checkm2/input/$P.fasta" -o "$OUT/2_checkm2/checkm2" -x fasta -t "$T" \
  --database_path "$CHECKM2DB" --tmpdir "$CM2TMP" > "$OUT/2_checkm2/checkm2.log" 2>&1 \
  || echo "WARNING: CheckM2 failed (see $OUT/2_checkm2/checkm2.log)"
rm -rf "$OUT/2_checkm2/input" "$CM2TMP"
[ -f "$OUT/2_checkm2/checkm2/quality_report.tsv" ] || echo "WARNING: no CheckM2 report; the QA report will say 'not run'"

echo "-- 3a dnaA $(date -u +%T)"
mkdir -p "$OUT/3_circularity"
prodigal -i "$FNA" -a "$OUT/3_circularity/$P.faa" -o /dev/null -p single -q
hmmsearch --cpu "$T" --tblout "$OUT/3_circularity/${P}_K02313.tblout" -T "$DNAA_THRESHOLD" "$DNAA_HMM" "$OUT/3_circularity/$P.faa" > /dev/null

echo "-- 3b-5 circularity, read support, alignment quality, report $(date -u +%T)"
$PY "$HERE/genome_qa.py" --ref "$FNA" --bam "$BAM" --outdir "$OUT" --prefix "$P" --threads "$T" \
  --seqkit-stats "$OUT/1_assembly/${P}_seqkit_stats.tsv" --quast-report "$OUT/1_assembly/quast/report.tsv" \
  --checkm2-report "$OUT/2_checkm2/checkm2/quality_report.tsv" \
  --dnaa-tblout "$OUT/3_circularity/${P}_K02313.tblout" --proteins "$OUT/3_circularity/$P.faa" --dnaa-threshold "$DNAA_THRESHOLD"
touch "$OUT/.done"
