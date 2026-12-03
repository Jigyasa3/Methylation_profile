#!/usr/bin/env Rscript
# Assign REBASE motifs to the motif-informative R-M proteins called by PADLOC *and* DefenseFinder.
# Supersedes padloc_rebase_motif_filter.R (PADLOC only); same filtering and summary logic, with a
# DefenseFinder arm added and the two tools merged on protein id.
#
# Motif-informative proteins (the subunit that determines the recognition site):
#   PADLOC (protein.name)        DefenseFinder (gene_name profile)      kept because
#   Specificity_I                RM__Type_I_S_*                         Type I S sets the motif
#   REase_II, MTase_II           RM_Type_II__Type_II_REase*/_MTases_*   Type II R and M share the site
#   MTase_II (VSPR)              -                                      Dcm-like orphan MTase
#   MTase_III                    RM_Type_III__Type_III_MTases_*         Type III Mod sets the motif
#   REase_MTase_IIG              RM_Type_IIG__*                         single-chain Type IIG
#   mREase_IV                    RM_Type_IV__*                          Type IV: the MODIFIED site it
#                                                                       cuts (motif_kind=restriction_target)
#   PglX/PglXI, DrmMI/DrmMII     PglX/PglXI, DrmMI/DrmMII               BREX / DISARM methyltransferases
# Type I MTase and REase subunits are deliberately excluded: they are similar across enzymes with
# different specificities and pull in unrelated motifs.
#
# BLAST hits: only those flagged passes_filter in the step-3 hits table (e<=1e-5, id>50%, qcov>=50%).
# Per protein: assignment = distinct non-empty motifs, best hit first; category keep (1 motif) /
# check (>=2) / no_motif (0); confidence high if the best motif-bearing hit is >=90% id and >=80% cov.
#
# Usage: Rscript defensefinder_padloc_rebase_motif_filter.R \
#          <padloc_complete_filtered.csv> <defense_finder_genes.tsv> <rebase_blastp_hits.tsv> <out_prefix>
# Writes <out_prefix>_defensefinder_padloc_motif_informative.csv,
#        <out_prefix>_defensefinder_padloc_rebase_motifs_hits.csv,
#        <out_prefix>_defensefinder_padloc_rebase_motifs_per_protein.csv
suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("usage: defensefinder_padloc_rebase_motif_filter.R <padloc_complete_filtered.csv> <defense_finder_genes.tsv> <rebase_blastp_hits.tsv> <out_prefix>")
padloc_file <- args[1]; df_file <- args[2]; hits_file <- args[3]; out_prefix <- args[4]
high_pid <- 90; high_qcov <- 80

# ---- PADLOC arm -------------------------------------------------------------
padloc <- read.csv(padloc_file, stringsAsFactors = FALSE) %>%
  select(system.number, accession_master, seqid, system, target.name, protein.name, relative.position) %>%
  unique() %>%
  mutate(padloc_informative = case_when(
    system == "RM_type_I"   & protein.name == "Specificity_I"               ~ TRUE,
    system == "RM_type_II"  & protein.name %in% c("REase_II", "MTase_II")   ~ TRUE,
    system == "VSPR"        & protein.name == "MTase_II"                    ~ TRUE,
    system == "RM_type_III" & protein.name == "MTase_III"                   ~ TRUE,
    system == "RM_type_IIG" & protein.name == "REase_MTase_IIG"             ~ TRUE,
    system == "RM_type_IV"  & protein.name == "mREase_IV"                   ~ TRUE,
    str_detect(system, "^brex_")   & protein.name %in% c("PglX", "PglXI")   ~ TRUE,
    str_detect(system, "^disarm_") & protein.name %in% c("DrmMI", "DrmMII") ~ TRUE,
    TRUE ~ FALSE),
    padloc_type_iv = system == "RM_type_IV")

# ---- DefenseFinder arm ------------------------------------------------------
# DefenseFinder profile names are structured, so the same biology is selected by pattern.
dfg <- read.delim(df_file, stringsAsFactors = FALSE) %>%
  select(replicon, hit_id, gene_name, type, subtype, sys_id, any_of(c("hit_pos", "sys_wholeness"))) %>%
  unique() %>%
  mutate(df_informative = str_detect(gene_name, "RM__Type_I_S_") |
                          str_detect(gene_name, "RM_Type_II__Type_II_(REase|MTases)") |
                          str_detect(gene_name, "RM_Type_III__Type_III_MTases") |
                          str_detect(gene_name, "RM_Type_IIG__") |
                          str_detect(gene_name, "RM_Type_IV__") |
                          str_detect(gene_name, "Pgl(X|XI)\\b|PglX") |
                          str_detect(gene_name, "DrmM(I|II)\\b|DrmM"),
         df_type_iv = str_detect(gene_name, "RM_Type_IV__"))

cat("PADLOC proteins:", nrow(padloc), "- motif-informative:", sum(padloc$padloc_informative), "\n")
cat("DefenseFinder proteins:", nrow(dfg), "- motif-informative:", sum(dfg$df_informative), "\n")

# ---- merge the two tools on protein id --------------------------------------
all_proteins <- full_join(
  padloc %>% rename(protein_id = target.name,
                    padloc_system = system, padloc_protein = protein.name,
                    padloc_position = relative.position),
  dfg %>% rename(protein_id = hit_id, df_gene_name = gene_name,
                 df_type = type, df_subtype = subtype),
  by = "protein_id"
) %>%
  mutate(padloc_informative = coalesce(padloc_informative, FALSE),
         df_informative     = coalesce(df_informative, FALSE),
         in_padloc = !is.na(padloc_system), in_df = !is.na(df_gene_name),
         found_by = case_when(in_padloc & in_df ~ "both", in_padloc ~ "padloc", TRUE ~ "defensefinder"),
         motif_informative = padloc_informative | df_informative,
         informative_by = case_when(
           padloc_informative & df_informative ~ "both",
           padloc_informative ~ "padloc",
           df_informative ~ "defensefinder",
           TRUE ~ ""),
         is_type_iv = coalesce(padloc_type_iv, FALSE) | coalesce(df_type_iv, FALSE),
         seqid = coalesce(seqid, replicon))

write.csv(all_proteins %>% select(-padloc_type_iv, -df_type_iv),
          paste0(out_prefix, "_defensefinder_padloc_motif_informative.csv"), row.names = FALSE)

informative <- all_proteins %>% filter(motif_informative)
cat("motif-informative after merging:", nrow(informative),
    "(", paste(names(table(informative$found_by)), table(informative$found_by), sep = "=", collapse = ", "), ")\n")
print(informative %>% select(protein_id, found_by, informative_by, padloc_system, padloc_protein,
                             df_subtype, df_gene_name) %>% as.data.frame(), right = FALSE)

# ---- REBASE hits ------------------------------------------------------------
blast <- read.delim(hits_file, stringsAsFactors = FALSE, na.strings = character(0)) %>%
  filter(as.character(passes_filter) %in% c("True", "TRUE", "true")) %>%
  # step-3 writes "<id>|<tool>" only when the two gene callers disagreed on the sequence
  mutate(protein_id = sub("\\|.*$", "", qseqid))
cat("passing BLAST hits:", nrow(blast), "for", n_distinct(blast$protein_id), "proteins\n")

hits <- informative %>%
  left_join(blast, by = "protein_id", relationship = "one-to-many") %>%
  mutate(rebase_motif = coalesce(rebase_motif, ""),
         motif_kind = case_when(rebase_motif == "" ~ "",
                                is_type_iv ~ "restriction_target",
                                TRUE ~ coalesce(na_if(motif_kind, ""), "methylation"))) %>%
  arrange(protein_id, desc(bitscore))
write.csv(hits, paste0(out_prefix, "_defensefinder_padloc_rebase_motifs_hits.csv"), row.names = FALSE)

per_protein <- hits %>%
  group_by(protein_id, found_by, informative_by, seqid, system.number, accession_master,
           padloc_system, padloc_protein, padloc_position, df_type, df_subtype, df_gene_name) %>%
  summarise(
    n_hits_passing    = sum(!is.na(sseqid)),
    n_hits_with_motif = sum(rebase_motif != ""),
    n_distinct_motifs = n_distinct(rebase_motif[rebase_motif != ""]),
    best_hit          = first(rebase_name),
    best_hit_pident   = first(pident),
    best_motif_hit    = first(rebase_name[rebase_motif != ""], default = ""),
    best_motif_pident = first(pident[rebase_motif != ""], default = NA),
    best_motif_qcov   = first(qcovs[rebase_motif != ""], default = NA),
    assignment        = paste(unique(rebase_motif[rebase_motif != ""]), collapse = "; "),
    assignment_hits   = paste(sprintf("%s (%s, %.1f%% id)", rebase_motif, rebase_name, pident)[rebase_motif != ""],
                              collapse = "; "),
    motif_kind        = { k <- unique(motif_kind[motif_kind != ""])
                          if (length(k) == 0) "" else if (length(k) == 1) k else "mixed" },
    .groups = "drop"
  ) %>%
  mutate(category   = case_when(n_distinct_motifs == 1 ~ "keep",
                                n_distinct_motifs >= 2 ~ "check",
                                TRUE ~ "no_motif"),
         confidence = case_when(n_hits_with_motif == 0 ~ "",
                                best_motif_pident >= high_pid & best_motif_qcov >= high_qcov ~ "high",
                                TRUE ~ "low")) %>%
  arrange(as.integer(sub(".*_", "", protein_id)))

out_file <- paste0(out_prefix, "_defensefinder_padloc_rebase_motifs_per_protein.csv")
write.csv(per_protein, out_file, row.names = FALSE)

cat("\nper-protein result:", nrow(per_protein), "proteins |",
    paste(names(table(per_protein$category)), table(per_protein$category), sep = "=", collapse = ", "), "\n")
print(as.data.frame(per_protein %>% select(protein_id, found_by, padloc_system, df_subtype,
                                           n_hits_passing, assignment, category, motif_kind,
                                           best_motif_hit, best_motif_pident, confidence)), right = FALSE)
cat("\nwrote", out_file, "\n")
