#!/usr/bin/env Rscript
# Plot 1: motifs annotated in E. coli K-12 MG1655, presence/absence, one strain row.
# Adapted from the lab heatmap script. Changes vs the original:
#   * input is the three MG1655 motif tables (see motif_sources_common.R), not the
#     rm_sites_distribution_*_padloc_wide.csv produced by count_motifs.py
#   * those tables carry no per-sequence count, so the tile is presence/absence, not a count gradient
#   * one strain (MG1655), so the host/phylogroup side strips are dropped (they were ECOR-only);
#     the ECOR join is kept in motif_sources_common.R and runs only when ECOR strains are present,
#     which also removes the need for patchwork (not installed in the PADLOC R env)
#   * PNG output (svglite, which ggsave needs for .svg, is not installed)
#   * the hachiman_type_I filter of the original is kept but guarded (no such row here)
#   * motifs observed in the methylation data with no matching R-M gene are plotted in the
#     "Unassigned (methylation only)" facet (2026-11-09; before: caption only). Likely crosstalk and
#     --exclude=M1,M2 motifs are named in the caption instead (see methylation_only_motifs())
# Usage: Rscript plot_motif_presence.R <observed.tsv> <rm.genes.tsv> <padloc_per_protein.csv> <motifs_with_RM_genes.tsv> <out_prefix> [ecor_metadata.txt] [ecor_phylogroups.tsv] [strain_label] [pb_observed.tsv] [--exclude=M1,M2]
#   pb_observed.tsv (local addition, PacBio only): *_PBkinetics_RM_genes_with_observed_motifs.tsv adds the
#   PB-obs source (motifs from the HiFi kinetics); omitted or empty -> the original three sources
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})
args <- commandArgs(trailingOnly = TRUE)
EXCLUDE_ARGS <- grep("^--exclude=", args, value = TRUE)   # --exclude=M1,M2: motifs never plotted
args <- args[!grepl("^--exclude=", args)]
if (length(args) < 5) stop("usage: plot_motif_presence.R <observed.tsv> <rm.genes.tsv> <padloc_per_protein.csv> <motifs_with_RM_genes.tsv> <out_prefix> [ecor_metadata.txt] [ecor_phylogroups.tsv] [strain_label]")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])),
                 "motif_sources_common.R"))

STRAIN <- if (length(args) >= 8 && nzchar(args[8])) args[8] else "E. coli K-12 MG1655"  # row label

PB_OBS <- if (length(args) >= 9 && nzchar(args[9])) args[9] else NULL
long0 <- read_motif_sources(args[1], args[2], args[3], pb_observed_file = PB_OBS)
EXCLUDE <- parse_exclude(EXCLUDE_ARGS)
meth_only <- methylation_only_motifs(long0, args[4], pb_motifs_file_for(PB_OBS), EXCLUDE)
long <- bind_rows(long0, meth_only$rows)
toplot <- summarise_motifs(long) %>% mutate(strain = STRAIN, present = "present")

# original filter: Hachiman is a non-specific defence system, its motif came from another organism
toplot <- toplot %>% filter(!grepl("hachiman", family, ignore.case = TRUE))

toplot <- join_ecor_metadata(toplot, "strain", if (length(args) >= 6) args[6] else NULL,
                             if (length(args) >= 7) args[7] else NULL)

fig_w <- fig_width(nrow(toplot))
cap_chars <- caption_chars(fig_w, 11 * 0.8)  # caption font size in pt
caveat <- methylation_only_motifs(long0, args[4], pb_motifs_file_for(PB_OBS), EXCLUDE, width = cap_chars)$caption
nomotif <- no_motif_caption(args[3], cap_chars)
for (x in c(caveat, nomotif)) if (!is.null(x)) cat(x, "\n")

cat("motifs:", nrow(toplot), "| families:", length(unique(toplot$family)), "\n")
print(as.data.frame(toplot %>% select(motif_label, family, sources, n_genes, genes)), right = FALSE)

toplot$family <- order_families(toplot$family)
# x order: by family, then motif, so the facets read left to right
x_levels <- toplot %>% arrange(family, motif_label) %>% pull(motif_label) %>% unique()
toplot$motif_label <- factor(toplot$motif_label, levels = x_levels)

p <- ggplot(toplot, aes(x = motif_label, y = strain)) +
  geom_tile(aes(fill = present), color = "white", linewidth = 0.5) +
  # Type IV motifs are the MODIFIED site the enzyme cuts, not a site anything methylates
  geom_text(data = subset(toplot, motif_kind == "restriction_target"),
            aes(label = motif_kind), size = 1.9, color = "white", show.legend = FALSE) +
  scale_fill_manual(values = c(present = "#B35806"), name = NULL,
                    labels = "motif annotated") +
  facet_grid(. ~ family, scales = "free_x", space = "free_x") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       caption = paste(c(paste0("Presence of each motif annotated by MicrobeMod (observed + REBASE)",
                                if (!is.null(PB_OBS)) ", PacBio kinetics (SMRT Link, observed)" else "",
                                " or PADLOC/DefenseFinder+REBASE."),
                         "No per-sequence counts: tiles are presence/absence.",
                         caveat, nomotif), collapse = "\n")) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x      = element_text(angle = 60, hjust = 0, vjust = 0),
    axis.text.y      = element_text(face = "bold"),
    panel.grid       = element_blank(),
    panel.spacing.x  = unit(0.15, "lines"),
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text       = element_text(face = "bold"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    plot.caption     = element_text(hjust = 0, color = "grey35"),
    plot.caption.position = "plot",
    legend.position  = "bottom"
  )

write.csv(toplot %>% select(strain, motif, motif_label, family, motif_kind, sources, n_sources, n_genes, genes),
          paste0(args[5], "_motif_presence_plotted_data.csv"), row.names = FALSE)
if (!is.null(meth_only$table)) {   # every methylation-only motif and what was done with it
  write.csv(meth_only$table, paste0(args[5], "_methylation_only_motifs.csv"), row.names = FALSE)
  print(as.data.frame(meth_only$table %>% select(source, Motif, type, sites, status)), right = FALSE)
}
np <- not_plotted_table(args[3])
if (!is.null(np)) {
  write.csv(np, paste0(args[5], "_proteins_not_plotted.csv"), row.names = FALSE)
  cat("wrote", paste0(args[5], "_proteins_not_plotted.csv"), "\n")
}
# size from the content (see fig_width / fit_height in motif_sources_common.R)
save_png(p, paste0(args[5], "_motif_presence_heatmap.png"), width = fig_w, height = fit_height(p, fig_w))
