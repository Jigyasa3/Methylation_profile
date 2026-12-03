#!/bin/bash
# Step 8c downstream: steps 8, 12, 13 of RUN_ORDER.md on a step-8c call_methylation folder - the only steps that read
# call_methylation output. Everything else they need comes from the sample's existing outputs (none of which
# depends on call_methylation): step 4 annotate_rm, step 10 per-protein table, the provider reference.
#   8  combine_MicrobeMod_motifs_with_RM_genes.py   -> <8c dir>/downstream/microbemod_combined/<prefix>_MicrobeMod_*
#   12 plot_motif_presence.R + plot_motif_by_source.R -> <8c dir>/downstream/motif_plots/<prefix>_motif_*_heatmap.png (+ data)
#   13 crosscheck_plotted_motifs.py                 -> <8c dir>/downstream/motif_plots/<prefix>_motif_crosscheck.tsv
# Then compare_8c_downstream_vs_step5.py            -> <8c dir>/downstream/<prefix>_downstream_vs_step5.tsv
# pacbio/ pipeline: on PacBio data (analysis/alignment/platform.txt) the heatmaps and crosscheck also get
# the PB-obs source from step 8p (analysis/pacbio_combined/<step5_prefix>_PBkinetics_*), as in driver B.
# Nothing outside <8c dir>/downstream/ is written. Retry-safe: downstream/.steps/<step>.done markers; a rerun step
# clears the markers after it. Env DOWN overrides the output folder (default <8c dir>/downstream), e.g. a writable
# subPath mount of that same folder when /camo is mounted read-only.
# Usage: run_8c_downstream.sh <sample_dir> <8c_dir> <prefix> <step5_prefix> [plot row label=<prefix>]
#   e.g. run_8c_downstream.sh /camo/JMH /camo/JMH/analysis/microbemod_call_methylation_cov3_pct0.8 JMH_cov3_pct0.8 JMH \
#          'Limnospira platensis UTEX3086 (JMH, cov3/pct0.8)'
set -euo pipefail
S=${1%/}; C=${2%/}; P=$3; P5=$4; LABEL=${5:-$P}
source "$(dirname "$0")/../env.sh"   # sets SC, R, PY, PATH, databases (edit ../env.sh)
shopt -s nullglob
one() { [ $# = 1 ] && [ -f "$1" ] || { echo "ERROR: expected exactly one file, got: $*"; exit 1; }; echo "$1"; }
A=$S/analysis; D=${DOWN:-$C/downstream}; M=$D/.steps
MC=$D/microbemod_combined; PLT=$D/motif_plots
mkdir -p "$M" "$MC" "$PLT"
[ -f "$C/.done" ] || { echo "ERROR: $C/.done missing - run step 8c first"; exit 1; }
for s in 10 8 12 13; do [ -f "$A/.motif_steps/$s.done" ] || { echo "ERROR: step $s not done for $S"; exit 1; }; done
REF=$(one "$S"/*_results/*/*_1_reference.fasta)
N=$(basename "$(dirname "$REF")")      # MicrobeMod prefix
MMA=$A/microbemod_annotate_rm; PER=$A/rebase_motifs/${P5}_defensefinder_padloc_rebase_motifs_per_protein.csv
PBO=; if [ "$(cat "$A/alignment/platform.txt" 2>/dev/null)" = pacbio ]; then
  PBO=$A/pacbio_combined/${P5}_PBkinetics_RM_genes_with_observed_motifs.tsv
  [ -f "$PBO" ] || { echo "ERROR: $PBO missing - run step 8p first"; exit 1; }
fi
echo "== 8c downstream: sample $S, 8c run $C ($(cat "$C/params.txt")), prefix $P, label '$LABEL', $(date -u)"
cd /tmp   # R must not drop Rplots.pdf anywhere on the volume

STEPS=(8 12 13 compare)
step() {
  local id=$1; shift
  if [ -f "$M/$id.done" ]; then echo; echo "===== step $id already done ($(cat "$M/$id.done")) - skipped"; return; fi
  local later=0
  for s in "${STEPS[@]}"; do [ $later = 1 ] && rm -f "$M/$s.done"; [ "$s" = "$id" ] && later=1; done
  echo; echo "===== step $id  $(date -u +%T)"
  "$@"
  date -u +%FT%TZ > "$M/$id.done"; echo "===== step $id done $(date -u +%T)"
}

step 8  $PY $SC/stageB_postprocess/combine_MicrobeMod_motifs_with_RM_genes.py \
          --motifs "$C/${N}_motifs.tsv" --rm-genes "$MMA/$N.rm.genes.tsv" --sites "$C/${N}_methylated_sites.tsv" \
          --genome "$REF" --outdir "$MC" --prefix "${P}_MicrobeMod"
OBS=$MC/${P}_MicrobeMod_RM_genes_with_observed_motifs.tsv; MWG=$MC/${P}_MicrobeMod_motifs_with_RM_genes.tsv
plots() {   # no ECOR strains: the two ECOR file arguments are left empty
  $R $SC/stageC_motifs_plots/plot_motif_presence.R  "$OBS" "$MMA/$N.rm.genes.tsv" "$PER" "$MWG" "$PLT/$P" "" "" "$LABEL" "$PBO"
  $R $SC/stageC_motifs_plots/plot_motif_by_source.R "$OBS" "$MMA/$N.rm.genes.tsv" "$PER" "$MWG" "$PLT/$P" "" "" "$LABEL" "$PBO"
}
step 12 plots
step 13 $PY $SC/stageC_motifs_plots/crosscheck_plotted_motifs.py --observed "$OBS" --mm-rm-genes "$MMA/$N.rm.genes.tsv" \
          --padloc "$PER" --motifs-with-genes "$MWG" ${PBO:+--pb-observed "$PBO"} \
          --plotted "$PLT/${P}_motif_by_source_plotted_data.csv" --out "$PLT/${P}_motif_crosscheck.tsv"
O5=$A/microbemod_combined/${P5}_MicrobeMod; L5=$A/motif_plots/$P5
step compare $PY -I $SC/stageB_postprocess/compare_8c_downstream_vs_step5.py \
          --old-mwg "${O5}_motifs_with_RM_genes.tsv" --new-mwg "$MWG" \
          --old-obs "${O5}_RM_genes_with_observed_motifs.tsv" --new-obs "$OBS" \
          --old-plotted "${L5}_motif_by_source_plotted_data.csv" --new-plotted "$PLT/${P}_motif_by_source_plotted_data.csv" \
          --old-crosscheck "${L5}_motif_crosscheck.tsv" --new-crosscheck "$PLT/${P}_motif_crosscheck.tsv" \
          --out "$D/${P}_downstream_vs_step5.tsv"

echo; echo "ALL 8c DOWNSTREAM STEPS DONE"
for d in "$MC" "$PLT" "$D"; do echo "-- $d"; ls -la "$d"; done
