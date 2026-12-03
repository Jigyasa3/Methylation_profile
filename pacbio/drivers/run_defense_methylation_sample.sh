#!/bin/bash
# Runs the defense + methylation pipeline on one sample folder of the camouflage-plasmid-project volume
# (e.g. /camo/JMH, /camo/DIK), using the provider's assembly and unaligned methylation BAM:
#   reference = <sample>/*_results/*/*_1_reference.fasta     reads = <sample>/*_bam/*.bam
# Steps (each skipped if already done, so the Job can be retried):
#   1 align_methylation_bam.sh            -> analysis/alignment/
#   1q run_genome_qa.sh (report only)     -> analysis/genome_qa/  (added 2026-11-09: assembly stats, CheckM2,
#      circularity, read support of the reference used for the homology searches)
#   2 run_defensefinder.sh   (plain)      -> analysis/defensefinder/
#   3 run_padloc.sh          (no CRISPR)  -> analysis/padloc/
#   4 run_microbemod_annotate_rm.sh       -> analysis/microbemod_annotate_rm/
#   5 run_microbemod_call_methylation.sh  -> analysis/microbemod_call_methylation/
# pacbio/ pipeline additions: the platform is detected from the BAM (env.sh detect_platform).
#   ont:    steps 1-5 exactly as above (original pipeline).
#   pacbio: step 1 uses minimap2 map-hifi, step 5 MicrobeMod -m 6mA only, and
#   5k pacbio/run_smrtlink_basemods.sh  -> analysis/smrtlink_basemods/  (SMRT Link ipdSummary + pbmotifmaker
#      on the HiFi kinetics; ipdSummary --maxCoverage from env MAXCOV, default 1000)
# Usage: run_defense_methylation_sample.sh <sample_dir> [threads=8]     Log: <sample>/analysis/logs/
set -euo pipefail
S=${1%/}; T=${2:-8}; HERE=$(cd "$(dirname "$0")" && pwd)
shopt -s nullglob
refs=("$S"/*_results/*/*_1_reference.fasta); bams=("$S"/*_bam/*.bam)
[ ${#refs[@]} = 1 ] || { echo "ERROR: need exactly 1 reference fasta in $S/*_results/*/, found ${#refs[@]}"; exit 1; }
[ ${#bams[@]} = 1 ] || { echo "ERROR: need exactly 1 BAM in $S/*_bam/, found ${#bams[@]}"; exit 1; }
REF=${refs[0]}; BAM=${bams[0]}; P=$(basename "$(dirname "$REF")")
A=$S/analysis; mkdir -p "$A/logs"
exec > >(tee -a "$A/logs/run-$(date -u +%Y%m%dT%H%M%SZ).log") 2>&1
echo "== sample $S ($P) on $(hostname), $(date -u)"
echo "reference: $REF ($(grep -c '^>' "$REF") contigs)"; echo "reads:     $BAM"
source "$HERE/../env.sh"; PLAT=$(detect_platform "$BAM"); echo "platform: $PLAT"
step() { echo; echo "===== $1  $(date -u +%T)"; shift; "$@"; echo "===== done $(date -u +%T)"; }
step "1 alignment"        bash "$SC/stageA_run_tools/align_methylation_bam.sh" "$BAM" "$REF" "$A/alignment" "$P" "$T"
step "1q genome QA"        bash "$SC/stageA_run_tools/run_genome_qa.sh" "$REF" "$A/alignment/$P.aligned.sorted.bam" \
                               "$A/genome_qa" "$P" "$T"
step "2 DefenseFinder"    bash "$SC/stageA_run_tools/run_defensefinder.sh" "$REF" "$A/defensefinder" "$T"
step "3 PADLOC"           bash "$SC/stageA_run_tools/run_padloc.sh" "$REF" "$A/padloc" "$T"
step "4 annotate_rm"      bash "$SC/stageA_run_tools/run_microbemod_annotate_rm.sh" "$REF" "$A/microbemod_annotate_rm" "$P" "$T"
step "5 call_methylation" bash "$SC/stageA_run_tools/run_microbemod_call_methylation.sh" "$A/alignment/$P.aligned.sorted.bam" "$REF" \
                               "$A/microbemod_call_methylation" "$P" "$T"
if [ "$PLAT" = pacbio ]; then
  step "5k SMRT Link basemods" bash "$SC/stageA_run_tools/run_smrtlink_basemods.sh" "$BAM" "$REF" \
                               "$A/smrtlink_basemods" "$P" "$T" "${MAXCOV:-1000}"
fi
echo; echo "ALL STEPS DONE for $S"; du -sh "$A"/*
