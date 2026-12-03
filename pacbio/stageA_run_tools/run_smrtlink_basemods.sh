#!/bin/bash
# PacBio only - step 5k: SMRT Link 26.2 base modification + motif analysis from HiFi kinetics
# (BAM made with ccs --keep-kinetics / jasmine --keep-kinetics: fi/fp/ri/rp tags).
#   ccs-kinetics-bystrandify  HiFi read -> one pseudo-read per strand with ip/pw tags (what ipdSummary reads)
#   pbmm2 align --preset HIFI --sort, pbindex
#   ipdSummary --identify m6A,m4C --pvalue 0.05 --methylFraction --maxCoverage 1000  -> basemods.gff/.csv
#   pbmotifmaker find + reprocess at two Qmod cut-offs: 13 (p<0.05, the methods' site threshold) and 100 (default)
#   site tables at score >= 13 (p<0.05): m6A + modified_base (the methods' evaluation set) and m4C separately
# The bystrandified reads must NOT be used for MicrobeMod: their 'rev' reads are reverse-complemented but keep the
# original MM/ML tags, so the 6mA positions on them are wrong. MicrobeMod uses the minimap2 BAM of step 1.
# Usage: run_smrtlink_basemods.sh <hifi_kinetics.bam> <reference.fasta> <outdir> <prefix> [threads=8] [maxCoverage=1000]
# Output: <outdir>/<prefix>.basemods.gff/.csv(.gz), <prefix>.motifs_score{13,100}.csv/.gff,
#         <prefix>.sites_p0.05_m6A_modified_base.tsv, <prefix>.sites_p0.05_m4C.tsv, .done; per-substep markers in .steps/
# Retry-safe: each sub-step leaves .steps/<name>.done and is skipped on a rerun.
set -euo pipefail
BAM=$1; REF=$2; OUT=$3; P=$4; T=${5:-8}; MAXCOV=${6:-1000}
source "$(dirname "$0")/../env.sh"
S=$SMRT_BIN; M=$OUT/.steps; mkdir -p "$M"
[ -f "$OUT/.done" ] && { echo "SMRT Link basemods already done: $OUT"; exit 0; }
PARAMS="identify=m6A,m4C pvalue=0.05 methylFraction maxCoverage=$MAXCOV motif_min_scores=13,100"
echo "$PARAMS" > "$OUT/params.txt"
echo "SMRT Tools: $($S/pbmm2 --version | head -1), ipdSummary $($S/ipdSummary --version 2>&1 | tail -1), $($S/pbmotifmaker --version | head -1)"
sub() {   # sub <name> <cmd...>: run once, leave a marker
  local id=$1; shift
  [ -f "$M/$id.done" ] && { echo "-- $id already done"; return; }
  echo "-- $id  $(date -u +%T)"; "$@"; date -u +%FT%TZ > "$M/$id.done"
}
BYS=$OUT/$P.bystrand.bam; ALN=$OUT/$P.bystrand.aligned.bam

[ -f "$REF.fai" ] || $S/samtools faidx "$REF"
sub bystrandify $S/ccs-kinetics-bystrandify -j "$T" --log-level INFO "$BAM" "$BYS"
align() {
  $S/pbmm2 align --preset HIFI --sort -j "$T" -J 4 --log-level INFO "$REF" "$BYS" "$ALN.part.bam"
  mv "$ALN.part.bam" "$ALN"; mv "$ALN.part.bam.bai" "$ALN.bai"
  [ -f "$ALN.part.bam.pbi" ] && mv "$ALN.part.bam.pbi" "$ALN.pbi"
  [ -f "$ALN.pbi" ] || $S/pbindex "$ALN"
  $S/samtools flagstat -@ "$T" "$ALN" > "$OUT/$P.bystrand.flagstat.txt"
  $S/samtools coverage "$ALN" > "$OUT/$P.bystrand.coverage.tsv"
  rm -f "$BYS" "$BYS.pbi"   # unaligned bystrand BAM: as large as the input, not needed once aligned
}
sub align align
sub ipdsummary $S/ipdSummary "$ALN" --reference "$REF" --identify m6A,m4C --pvalue 0.05 --methylFraction \
      --maxCoverage "$MAXCOV" -j "$T" --gff "$OUT/$P.basemods.gff" --csv "$OUT/$P.basemods.csv"
sub gzip_csv gzip -f "$OUT/$P.basemods.csv"   # one row per reference base and strand

for SC_ in 13 100; do
  sub motifs_score$SC_ $S/pbmotifmaker find --min-score "$SC_" -j "$T" "$REF" "$OUT/$P.basemods.gff" \
        "$OUT/$P.motifs_score$SC_.csv"
  sub reprocess_score$SC_ $S/pbmotifmaker reprocess -j "$T" "$REF" "$OUT/$P.basemods.gff" \
        "$OUT/$P.motifs_score$SC_.csv" "$OUT/$P.motifs_score$SC_.gff"
done

# site tables at p<0.05 (score = -10 log10 p >= 13); ipdSummary already applied --pvalue 0.05
sites() {
  local hdr="seqid\tstart\tend\tstrand\ttype\tscore\tcoverage\tcontext\tIPDRatio\tidentificationQv\tfrac\tfracLow\tfracUp"
  for want in m6A_modified_base m4C; do
    case $want in m6A_modified_base) re='^(m6A|modified_base)$';; m4C) re='^m4C$';; esac
    { echo -e "$hdr"
      awk -F'\t' -v re="$re" '!/^#/ && $3 ~ re && $6 >= 13 {
        delete a; n = split($9, kv, ";"); for (i = 1; i <= n; i++) { split(kv[i], x, "="); a[x[1]] = x[2] }
        print $1"\t"$4"\t"$5"\t"$7"\t"$3"\t"$6"\t"a["coverage"]"\t"a["context"]"\t"a["IPDRatio"]"\t"a["identificationQv"]"\t"a["frac"]"\t"a["fracLow"]"\t"a["fracUp"] }' \
        "$OUT/$P.basemods.gff"; } > "$OUT/$P.sites_p0.05_$want.tsv"
    echo "sites p<0.05 $want: $(($(wc -l < "$OUT/$P.sites_p0.05_$want.tsv") - 1))"
  done
}
sub sites sites

echo "== motifs (score >= 100) =="; cat "$OUT/$P.motifs_score100.csv"
echo "== motifs (score >= 13) =="; cat "$OUT/$P.motifs_score13.csv"
touch "$OUT/.done"
