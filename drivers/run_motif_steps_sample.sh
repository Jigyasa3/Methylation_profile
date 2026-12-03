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
# Steps 7-15 use the 5b DefenseFinder files, so every tool shares the PADLOC/MicrobeMod gene ids.
# Retry-safe: a finished step leaves analysis/.motif_steps/<step>.done and is skipped. When a step runs, the
# markers of all later steps are removed so they rerun on its output - except after the side steps 7, 13, 14, 15,
# which nothing downstream reads. To rerun one step: delete its marker and start the Job again.
# Usage: run_motif_steps_sample.sh <sample_dir> <prefix> [threads=8] [plot row label=<prefix>]
#   Log: <sample>/analysis/logs/motif-steps-*.log
set -euo pipefail
S=${1%/}; P=$2; T=${3:-8}; LABEL=${4:-$P}; SC=/camo/scripts
R=/tools/padloc/bin/Rscript; PY=/tools/microbemod/bin/python; export PATH=/tools/microbemod/bin:$PATH
shopt -s nullglob
one() { [ $# = 1 ] && [ -f "$1" ] || { echo "ERROR: expected exactly one file, got: $*"; exit 1; }; echo "$1"; }

A=$S/analysis; M=$A/.motif_steps; mkdir -p "$A/logs" "$M"
exec > >(tee -a "$A/logs/motif-steps-$(date -u +%Y%m%dT%H%M%SZ).log") 2>&1
for d in alignment defensefinder padloc microbemod_annotate_rm microbemod_call_methylation; do
  [ -f "$A/$d/.done" ] || { echo "ERROR: $A/$d/.done missing - run steps 1-5 first"; exit 1; }
done
REF=$(one "$S"/*_results/*/*_1_reference.fasta)
N=$(basename "$(dirname "$REF")")      # MicrobeMod prefix
G=$(basename "$REF" .fasta)            # DefenseFinder prefix
PLG=$(basename "$REF")                 # PADLOC prefix
DF=$A/defensefinder; PL=$A/padloc; MMA=$A/microbemod_annotate_rm; MMC=$A/microbemod_call_methylation
DFR=$A/defensefinder_remapped; PF=$A/padloc_filter; DC=$A/defense_comparison
MC=$A/microbemod_combined; RM=$A/rebase_motifs; PLT=$A/motif_plots
echo "== sample $S (prefix $P, label '$LABEL') on $(hostname), $(date -u)"
echo "reference: $REF ($(grep -c '^>' "$REF") contigs)"

STEPS=(5b 6 7 8 9 10 11 12 13 14 15); SIDE=" 7 13 14 15 "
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

step 5b $PY $SC/remap_defensefinder_ids.py --df-dir "$DF" --ref-faa "$MMA/$N.faa" \
          --padloc-gff "$PL/${PLG}_prodigal.gff" --outdir "$DFR" --prefix "$P"
mkdir -p "$PF" "$DC" "$MC" "$RM" "$PLT"
step 6  $R /camo/smoke_test_ecoli_MG1655/defense_comparison/scripts/filter_padloc_complete_systems.R \
          "$PL/${PLG}_padloc.csv" "$PF/${P}_padloc_complete_systems_filtered.csv" 5
step 7  $PY $SC/compare_DefenseFinder_vs_PADLOC_defense_types.py \
          "$DFR/${G}_defense_finder_systems.tsv" "$PL/${PLG}_padloc.csv" "$DC" "$P"
step 8  $PY $SC/microbemod-combine/combine_MicrobeMod_motifs_with_RM_genes.py \
          --motifs "$MMC/${N}_motifs.tsv" --rm-genes "$MMA/$N.rm.genes.tsv" --sites "$MMC/${N}_methylated_sites.tsv" \
          --genome "$REF" --outdir "$MC" --prefix "${P}_MicrobeMod"
step 9  $PY $SC/rebase_motif_assignment.py \
          --padloc-csv "$PL/${PLG}_padloc.csv" --padloc-faa "$PL/${PLG}_prodigal.faa" \
          --df-genes "$DFR/${G}_defense_finder_genes.tsv" --df-prt "$DFR/$G.prt" \
          --rebase-db /tools/db/microbemod/rebase_blast/all_rebase_proteins.faa \
          --outdir "$RM" --prefix "$P" --threads "$T"
PER=$RM/${P}_defensefinder_padloc_rebase_motifs_per_protein.csv
step 10 $R $SC/defensefinder_padloc_rebase_motif_filter.R \
          "$PF/${P}_padloc_complete_systems_filtered.csv" "$DFR/${G}_defense_finder_genes.tsv" \
          "$RM/${P}_rebase_blastp_hits.tsv" "$RM/$P"
step 11 $PY $SC/compare_tools_vs_microbemod_motifs.py \
          --tool-motifs "$PER" \
          --padloc-faa "$PL/${PLG}_prodigal.faa" --df-prt "$DFR/$G.prt" --df-genes "$DFR/${G}_defense_finder_genes.tsv" \
          --mm-rm-genes "$MMA/$N.rm.genes.tsv" --mm-faa "$MMA/$N.faa" \
          --out "$RM/${P}_tools_vs_microbemod_motifs.tsv"
OBS=$MC/${P}_MicrobeMod_RM_genes_with_observed_motifs.tsv; MWG=$MC/${P}_MicrobeMod_motifs_with_RM_genes.tsv
plots() {   # no ECOR strains here: the two ECOR file arguments are left empty
  $R $SC/plot_motif_presence.R  "$OBS" "$MMA/$N.rm.genes.tsv" "$PER" "$MWG" "$PLT/$P" "" "" "$LABEL"
  $R $SC/plot_motif_by_source.R "$OBS" "$MMA/$N.rm.genes.tsv" "$PER" "$MWG" "$PLT/$P" "" "" "$LABEL"
}
step 12 plots
step 13 $PY $SC/crosscheck_plotted_motifs.py --observed "$OBS" --mm-rm-genes "$MMA/$N.rm.genes.tsv" \
          --padloc "$PER" --motifs-with-genes "$MWG" \
          --plotted "$PLT/${P}_motif_by_source_plotted_data.csv" --out "$PLT/${P}_motif_crosscheck.tsv"
step 14 $PY $SC/check_no_motif_proteins.py --hits "$RM/${P}_rebase_blastp_hits.tsv" --per-protein "$PER" \
          --out "$RM/${P}_no_motif_diagnosis.tsv" --max-target-seqs 500
step 15 $PY -I $SC/check_typeii_singleton_status.py \
          --padloc-csv "$PL/${PLG}_padloc.csv" --padloc-filtered "$PF/${P}_padloc_complete_systems_filtered.csv" \
          --padloc-faa "$PL/${PLG}_prodigal.faa" \
          --df-genes "$DFR/${G}_defense_finder_genes.tsv" --df-systems "$DFR/${G}_defense_finder_systems.tsv" \
          --df-prt "$DFR/$G.prt" --df-id-map "$DFR/${P}_defensefinder_id_map.tsv" \
          --mm-rm-genes "$MMA/$N.rm.genes.tsv" --mm-faa "$MMA/$N.faa" \
          --query-faa "$RM/${P}_query_proteins.faa" --hits "$RM/${P}_rebase_blastp_hits.tsv" --per-protein "$PER" \
          --outdir "$RM" --prefix "$P"

echo; echo "ALL STEPS 5b-15 DONE for $S"
for d in "$DFR" "$PF" "$DC" "$MC" "$RM" "$PLT"; do echo "-- $d"; ls -la "$d"; done
