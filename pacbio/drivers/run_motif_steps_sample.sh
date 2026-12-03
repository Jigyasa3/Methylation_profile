#!/bin/bash
# Steps 5b-15 of RUN_ORDER.md on one sample folder of the camouflage-plasmid-project volume (e.g. /camo/JMH),
# after steps 1-5 (run_defense_methylation_sample.sh). Step 8b is NOT run.
#   5b remap_defensefinder_ids.py                         -> analysis/defensefinder_remapped/
#   6  filter_padloc_complete_systems.R                   -> analysis/padloc_filter/
#   7  compare_DefenseFinder_vs_PADLOC_defense_types.py   -> analysis/defense_comparison/
#   8  combine_MicrobeMod_motifs_with_RM_genes.py         -> analysis/microbemod_combined/
#   9  rebase_motif_assignment.py (BLASTP vs REBASE)      -> analysis/rebase_motifs/
#   10 defensefinder_padloc_rebase_motif_filter.R         -> analysis/rebase_motifs/
#   11 compare_tools_vs_microbemod_motifs.py              -> analysis/rebase_motifs/<prefix>_tools_vs_microbemod_motifs.tsv
#   12 plot_motif_presence.R + plot_motif_by_source.R     -> analysis/motif_plots/ (2 PNGs + plotted data)
#   13 crosscheck_plotted_motifs.py                       -> analysis/motif_plots/<prefix>_motif_crosscheck.tsv
#   14 check_no_motif_proteins.py                         -> analysis/rebase_motifs/<prefix>_no_motif_diagnosis.tsv
#   15 check_typeii_singleton_status.py (sanity checks)   -> analysis/rebase_motifs/<prefix>_sanity_check_report.txt
#   17 motif_methylation_evidence.py (side step, added 2026-11-09)  -> analysis/rebase_motifs/<prefix>_motif_methylation_evidence.tsv
#      per-site methylation at every REBASE / plotted motif, no motif-calling thresholds (PacBio kinetics + MicrobeMod modkit pileup)
#   18 plot_dna_defense_presence.R (side step, added 2026-11-09) -> analysis/motif_plots/<prefix>_dna_defense_presence_heatmap.png (+ data)
#   19 rm_domains.py --enzyme mtase + plot_rm_domains.R (side step, added 2026-11-09) -> analysis/mtase_domains/
#   20 rm_domains.py --enzyme rease + plot_rm_domains.R (side step)                      -> analysis/rease_domains/
#   21 rm_systems.py + plot_rm_systems.R (last step, side step, added 2026-11-09) -> analysis/rm_systems/
#      every MTase/REase of steps 19-20 that has other R-M proteins (tool systems + R-M neighbours <= 3 genes):
#      domains + per-piece REBASE BLASTP of ALL proteins of the system, gene map with motifs (one figure)
#      domain architecture of every DNA MTase / restriction endonuclease (Pfam 37 + MicrobeMod HMMs), multi-domain
#      enzymes, BLASTP of each domain / unannotated stretch against REBASE (best hit + best motif hit), one figure,
#      and the per-site methylation evidence of each piece's best motif hit. Pfam: env PFAM_HMM.
#      complete Pt-Dnd, Pt-Ssp, BREX, Vsr/VSPR, Hachiman, DdmDE systems called by PADLOC (step 6) / DefenseFinder (5b)
# Steps 7-15 use the 5b DefenseFinder files, so every tool shares the PADLOC/MicrobeMod gene ids.
# pacbio/ pipeline additions, PacBio only (platform from analysis/alignment/platform.txt; nanopore runs
# exactly the original steps):
#   8p pacbio/pbmotifs_with_RM_genes.py (SMRT Link motifs, Qmod 100 and 13) -> analysis/pacbio_combined/
#   12 heatmaps get the PB-obs source (Qmod 100 motifs); a second set with the Qmod 13 motifs -> motif_plots_pb13/
#   13 crosscheck includes PB-obs (both sets)
#   16 pacbio/compare_pacbio_vs_microbemod_motifs.py -> analysis/pacbio_combined/<prefix>_pacbio_vs_microbemod_motifs.tsv
# Retry-safe: a finished step leaves analysis/.motif_steps/<step>.done and is skipped. When a step runs, the
# markers of all later steps are removed so they rerun on its output - except after the side steps 7, 13, 14, 15,
# which nothing downstream reads. To rerun one step: delete its marker and start the Job again.
# Usage: run_motif_steps_sample.sh <sample_dir> <prefix> [threads=8] [plot row label=<prefix>] [exclude motifs]
# [exclude motifs]: comma-separated motifs never drawn on the heatmaps (e.g. RC), passed to steps 12-13 as
#   --exclude=...; motifs seen only in the methylation data are otherwise plotted as "Unassigned". Changing it
#   does not reset step markers: delete analysis/.motif_steps/12.done to redraw.
#   Log: <sample>/analysis/logs/motif-steps-*.log
set -euo pipefail
S=${1%/}; P=$2; T=${3:-8}; LABEL=${4:-$P}; EXCLUDE=${5:-}
source "$(dirname "$0")/../env.sh"   # sets SC, R, PY, PATH, databases (edit ../env.sh)
shopt -s nullglob
one() { [ $# = 1 ] && [ -f "$1" ] || { echo "ERROR: expected exactly one file, got: $*"; exit 1; }; echo "$1"; }

A=$S/analysis; M=$A/.motif_steps; mkdir -p "$A/logs" "$M"
exec > >(tee -a "$A/logs/motif-steps-$(date -u +%Y%m%dT%H%M%SZ).log") 2>&1
for d in alignment defensefinder padloc microbemod_annotate_rm microbemod_call_methylation; do
  [ -f "$A/$d/.done" ] || { echo "ERROR: $A/$d/.done missing - run steps 1-5 first"; exit 1; }
done
PLAT=$(cat "$A/alignment/platform.txt" 2>/dev/null || echo ont); echo "platform: $PLAT"
SB=$A/smrtlink_basemods; PBC=$A/pacbio_combined; PLT13=$A/motif_plots_pb13
if [ "$PLAT" = pacbio ]; then
  [ -f "$SB/.done" ] || { echo "ERROR: $SB/.done missing - run step 5k (SMRT Link basemods) first"; exit 1; }
fi
REF=$(one "$S"/*_results/*/*_1_reference.fasta)
N=$(basename "$(dirname "$REF")")      # MicrobeMod prefix
G=$(basename "$REF" .fasta)            # DefenseFinder prefix
PLG=$(basename "$REF")                 # PADLOC prefix
DF=$A/defensefinder; PL=$A/padloc; MMA=$A/microbemod_annotate_rm; MMC=$A/microbemod_call_methylation
DFR=$A/defensefinder_remapped; PF=$A/padloc_filter; DC=$A/defense_comparison
MC=$A/microbemod_combined; RM=$A/rebase_motifs; PLT=$A/motif_plots
echo "== sample $S (prefix $P, label '$LABEL', exclude '${EXCLUDE:-none}') on $(hostname), $(date -u)"
echo "reference: $REF ($(grep -c '^>' "$REF") contigs)"

STEPS=(5b 6 7 8 8p 9 10 11 12 13 14 15 16 17 18 19 20 21); SIDE=" 7 13 14 15 16 17 18 19 20 21 "
step() {
  local id=$1; shift
  if [ -f "$M/$id.done" ]; then echo; echo "===== step $id already done ($(cat "$M/$id.done")) - skipped"; return; fi
  if [[ $SIDE != *" $id "* ]]; then
    local later=0
    for s in "${STEPS[@]}"; do [ $later = 1 ] && rm -f "$M/$s.done"; [ "$s" = "$id" ] && later=1; done
  fi
  echo; echo "===== step $id  $(date -u +%T)"
  "$@"
  date -u +%FT%TZ > "$M/$id.done"; echo "===== step $id done $(date -u +%T)"
}

step 5b $PY $SC/stageB_postprocess/remap_defensefinder_ids.py --df-dir "$DF" --ref-faa "$MMA/$N.faa" \
          --padloc-gff "$PL/${PLG}_prodigal.gff" --outdir "$DFR" --prefix "$P"
mkdir -p "$PF" "$DC" "$MC" "$RM" "$PLT"
step 6  $R $SC/stageB_postprocess/filter_padloc_complete_systems.R \
          "$PL/${PLG}_padloc.csv" "$PF/${P}_padloc_complete_systems_filtered.csv" 5
step 7  $PY $SC/stageB_postprocess/compare_DefenseFinder_vs_PADLOC_defense_types.py \
          "$DFR/${G}_defense_finder_systems.tsv" "$PL/${PLG}_padloc.csv" "$DC" "$P"
step 8  $PY $SC/stageB_postprocess/combine_MicrobeMod_motifs_with_RM_genes.py \
          --motifs "$MMC/${N}_motifs.tsv" --rm-genes "$MMA/$N.rm.genes.tsv" --sites "$MMC/${N}_methylated_sites.tsv" \
          --genome "$REF" --outdir "$MC" --prefix "${P}_MicrobeMod"
PBO=; PBO13=   # PB-obs tables (pacbio only); empty -> the plots get the original three sources
if [ "$PLAT" = pacbio ]; then
  PBO=$PBC/${P}_PBkinetics_RM_genes_with_observed_motifs.tsv
  PBO13=$PBC/${P}_PBkinetics_score13_RM_genes_with_observed_motifs.tsv
  pb_combine() {
    $PY $SC/stageB_postprocess/pbmotifs_with_RM_genes.py --motifs "$SB/$N.motifs_score100.csv" --rm-genes "$MMA/$N.rm.genes.tsv" \
      --outdir "$PBC" --prefix "${P}_PBkinetics"
    $PY $SC/stageB_postprocess/pbmotifs_with_RM_genes.py --motifs "$SB/$N.motifs_score13.csv" --rm-genes "$MMA/$N.rm.genes.tsv" \
      --outdir "$PBC" --prefix "${P}_PBkinetics_score13"
  }
  step 8p pb_combine
fi
step 9  $PY $SC/stageC_motifs_plots/rebase_motif_assignment.py \
          --padloc-csv "$PL/${PLG}_padloc.csv" --padloc-faa "$PL/${PLG}_prodigal.faa" \
          --df-genes "$DFR/${G}_defense_finder_genes.tsv" --df-prt "$DFR/$G.prt" \
          --rebase-db "$REBASE_DB" \
          --outdir "$RM" --prefix "$P" --threads "$T"
PER=$RM/${P}_defensefinder_padloc_rebase_motifs_per_protein.csv
step 10 $R $SC/stageC_motifs_plots/defensefinder_padloc_rebase_motif_filter.R \
          "$PF/${P}_padloc_complete_systems_filtered.csv" "$DFR/${G}_defense_finder_genes.tsv" \
          "$RM/${P}_rebase_blastp_hits.tsv" "$RM/$P"
step 11 $PY $SC/stageC_motifs_plots/compare_tools_vs_microbemod_motifs.py \
          --tool-motifs "$PER" \
          --padloc-faa "$PL/${PLG}_prodigal.faa" --df-prt "$DFR/$G.prt" --df-genes "$DFR/${G}_defense_finder_genes.tsv" \
          --mm-rm-genes "$MMA/$N.rm.genes.tsv" --mm-faa "$MMA/$N.faa" \
          --out "$RM/${P}_tools_vs_microbemod_motifs.tsv"
OBS=$MC/${P}_MicrobeMod_RM_genes_with_observed_motifs.tsv; MWG=$MC/${P}_MicrobeMod_motifs_with_RM_genes.tsv
plots() {   # no ECOR strains here: the two ECOR file arguments are left empty; 9th = PB-obs (pacbio only)
  $R $SC/stageC_motifs_plots/plot_motif_presence.R  "$OBS" "$MMA/$N.rm.genes.tsv" "$PER" "$MWG" "$PLT/$P" "" "" "$LABEL" "$PBO" ${EXCLUDE:+"--exclude=$EXCLUDE"}
  $R $SC/stageC_motifs_plots/plot_motif_by_source.R "$OBS" "$MMA/$N.rm.genes.tsv" "$PER" "$MWG" "$PLT/$P" "" "" "$LABEL" "$PBO" ${EXCLUDE:+"--exclude=$EXCLUDE"}
  if [ "$PLAT" = pacbio ]; then   # same plots with the Qmod >= 13 (p < 0.05) motif set
    mkdir -p "$PLT13"
    $R $SC/stageC_motifs_plots/plot_motif_presence.R  "$OBS" "$MMA/$N.rm.genes.tsv" "$PER" "$MWG" "$PLT13/$P" "" "" "$LABEL (PacBio Qmod>=13)" "$PBO13" ${EXCLUDE:+"--exclude=$EXCLUDE"}
    $R $SC/stageC_motifs_plots/plot_motif_by_source.R "$OBS" "$MMA/$N.rm.genes.tsv" "$PER" "$MWG" "$PLT13/$P" "" "" "$LABEL (PacBio Qmod>=13)" "$PBO13" ${EXCLUDE:+"--exclude=$EXCLUDE"}
  fi
}
step 12 plots
crosscheck() {
  $PY $SC/stageC_motifs_plots/crosscheck_plotted_motifs.py --observed "$OBS" --mm-rm-genes "$MMA/$N.rm.genes.tsv" \
    --padloc "$PER" --motifs-with-genes "$MWG" ${PBO:+--pb-observed "$PBO"} \
    ${EXCLUDE:+"--exclude=$EXCLUDE"} --plotted "$PLT/${P}_motif_by_source_plotted_data.csv" --out "$PLT/${P}_motif_crosscheck.tsv"
  if [ "$PLAT" = pacbio ]; then
    $PY $SC/stageC_motifs_plots/crosscheck_plotted_motifs.py --observed "$OBS" --mm-rm-genes "$MMA/$N.rm.genes.tsv" \
      --padloc "$PER" --motifs-with-genes "$MWG" --pb-observed "$PBO13" \
      ${EXCLUDE:+"--exclude=$EXCLUDE"} --plotted "$PLT13/${P}_motif_by_source_plotted_data.csv" --out "$PLT13/${P}_motif_crosscheck.tsv"
  fi
}
step 13 crosscheck
step 14 $PY $SC/stageC_motifs_plots/check_no_motif_proteins.py --hits "$RM/${P}_rebase_blastp_hits.tsv" --per-protein "$PER" \
          --out "$RM/${P}_no_motif_diagnosis.tsv" --max-target-seqs 500
step 15 $PY -I $SC/stageC_motifs_plots/check_typeii_singleton_status.py \
          --padloc-csv "$PL/${PLG}_padloc.csv" --padloc-filtered "$PF/${P}_padloc_complete_systems_filtered.csv" \
          --padloc-faa "$PL/${PLG}_prodigal.faa" \
          --df-genes "$DFR/${G}_defense_finder_genes.tsv" --df-systems "$DFR/${G}_defense_finder_systems.tsv" \
          --df-prt "$DFR/$G.prt" --df-id-map "$DFR/${P}_defensefinder_id_map.tsv" \
          --mm-rm-genes "$MMA/$N.rm.genes.tsv" --mm-faa "$MMA/$N.faa" \
          --query-faa "$RM/${P}_query_proteins.faa" --hits "$RM/${P}_rebase_blastp_hits.tsv" --per-protein "$PER" \
          --outdir "$RM" --prefix "$P"
if [ "$PLAT" = pacbio ]; then
  step 16 $PY $SC/stageB_postprocess/compare_pacbio_vs_microbemod_motifs.py \
            --pb100 "$PBC/${P}_PBkinetics_motifs_with_RM_genes.tsv" --pb13 "$PBC/${P}_PBkinetics_score13_motifs_with_RM_genes.tsv" \
            --mm-motifs "$MWG" --mm-rm-genes "$MMA/$N.rm.genes.tsv" --per-protein "$PER" \
            --out "$PBC/${P}_pacbio_vs_microbemod_motifs.tsv"
fi

step 17 $PY $SC/stageC_motifs_plots/motif_methylation_evidence.py --genome "$REF" --per-protein "$PER" \
          --plotted "$PLT/${P}_motif_by_source_plotted_data.csv" --modkit-bed "$MMC/${N}_low.bed" \
          ${PBO:+--pb-csv "$SB/$N.basemods.csv.gz"} \
          --out "$RM/${P}_motif_methylation_evidence.tsv"

step 18 $R $SC/stageC_motifs_plots/plot_dna_defense_presence.R "$PF/${P}_padloc_complete_systems_filtered.csv" \
          "$DFR/${G}_defense_finder_systems.tsv" "$DFR/${G}_defense_finder_genes.tsv" "$PLT/$P" "$LABEL"

rm_domains() {   # steps 19 (mtase) and 20 (rease): side steps, nothing reads their output
  local E=$1 O=$A/$1_domains PFAM=${PFAM_HMM:-}
  local WHAT; [ "$E" = mtase ] && WHAT="DNA methyltransferases" || WHAT="restriction endonucleases"
  [ -f "$PFAM" ] || { echo "WARNING: Pfam HMM not found ($PFAM): $E domains skipped (set PFAM_HMM, delete the marker)"; return 0; }
  $PY $SC/stageC_motifs_plots/rm_domains.py --enzyme "$E" --proteins "$MMA/$N.faa" --mm-rm-genes "$MMA/$N.rm.genes.tsv" \
    --mm-resolved-hits "$MMA/$N.resolved.hits" --padloc-csv "$PL/${PLG}_padloc.csv" \
    --df-genes "$DFR/${G}_defense_finder_genes.tsv" --pfam "$PFAM" --rebase-db "$REBASE_DB" \
    --outdir "$O" --prefix "$P" --threads "$T"
  $R $SC/stageC_motifs_plots/plot_rm_domains.R "$O/${P}_${E}_proteins.tsv" "$O/${P}_${E}_pieces_rebase.tsv" \
    "$O/${P}_${E}_domains.png" "$LABEL: $WHAT"
  # per-site methylation evidence for each piece's best motif-bearing REBASE hit (motif_methylation_evidence.py)
  $PY $SC/stageC_motifs_plots/motif_methylation_evidence.py --genome "$REF" --mtase-pieces "$O/${P}_${E}_pieces_rebase.tsv" \
    --modkit-bed "$MMC/${N}_low.bed" ${PBO:+--pb-csv "$SB/$N.basemods.csv.gz"} --control-motifs "" \
    --out "$O/${P}_${E}_motif_methylation_evidence.tsv"
}
step 19 rm_domains mtase
step 20 rm_domains rease
rm_systems() {   # step 21: last step; reads steps 19-20 output
  local O=$A/rm_systems PFAM=${PFAM_HMM:-}
  [ -f "$PFAM" ] || { echo "WARNING: Pfam HMM not found ($PFAM): step 21 skipped (set PFAM_HMM, delete 21.done)"; return 0; }
  [ -f "$A/mtase_domains/${P}_mtase_proteins.tsv" ] && [ -f "$A/rease_domains/${P}_rease_proteins.tsv" ] \
    || { echo "WARNING: step 19/20 output missing: step 21 skipped"; return 0; }
  $PY $SC/stageC_motifs_plots/rm_systems.py --proteins "$MMA/$N.faa" --mm-rm-genes "$MMA/$N.rm.genes.tsv" \
    --mm-resolved-hits "$MMA/$N.resolved.hits" --padloc-csv "$PL/${PLG}_padloc.csv" \
    --df-genes "$DFR/${G}_defense_finder_genes.tsv" --mtase-proteins "$A/mtase_domains/${P}_mtase_proteins.tsv" \
    --rease-proteins "$A/rease_domains/${P}_rease_proteins.tsv" --pfam "$PFAM" --rebase-db "$REBASE_DB" \
    --outdir "$O" --prefix "$P" --threads "$T"
  $R $SC/stageC_motifs_plots/plot_rm_systems.R "$O/${P}_rm_systems_genes.tsv" "$O/${P}_rm_systems_pieces_rebase.tsv" \
    "$O/${P}_rm_systems.png" "$LABEL: R-M systems (all proteins, domains, REBASE motifs)"
}
step 21 rm_systems

echo; echo "ALL STEPS 5b-15 DONE for $S"
for d in "$DFR" "$PF" "$DC" "$MC" "$RM" "$PLT"; do echo "-- $d"; ls -la "$d"; done
if [ "$PLAT" = pacbio ]; then for d in "$PBC" "$PLT13"; do echo "-- $d"; ls -la "$d"; done; fi
