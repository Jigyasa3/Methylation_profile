#!/usr/bin/env Rscript
# Plot 2: same MG1655 motif row as plot_motif_presence.R, but each tile is coloured by WHICH
# source(s) annotated that motif (MicrobeMod observed / MicrobeMod REBASE / PADLOC+REBASE).
# One row, so a motif found by more than one source gets a combination colour; the legend lists
# every combination present. See motif_sources_common.R for the sources and motif normalisation.
# Motifs observed in the methylation data with no matching R-M gene are plotted in the "Unassigned
# (methylation only)" facet (2026-11-09); likely crosstalk and --exclude=M1,M2 motifs go in the caption
# (duplicate-motif rule: a motif seen as both 5mC and 6mA is kept as 5mC). See methylation_only_motifs().
# Usage: Rscript plot_motif_by_source.R <observed.tsv> <rm.genes.tsv> <padloc_per_protein.csv> <motifs_with_RM_genes.tsv> <out_prefix> [ecor_metadata.txt] [ecor_phylogroups.tsv] [strain_label] [pb_observed.tsv] [--exclude=M1,M2]
#   pb_observed.tsv (local addition, PacBio only): *_PBkinetics_RM_genes_with_observed_motifs.tsv adds the
#   PB-obs source (motifs from the HiFi kinetics); omitted or empty -> the original three sources
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})
args <- commandArgs(trailingOnly = TRUE)
EXCLUDE_ARGS <- grep("^--exclude=", args, value = TRUE)   # --exclude=M1,M2: motifs never plotted
args <- args[!grepl("^--exclude=", args)]
if (length(args) < 5) stop("usage: plot_motif_by_source.R <observed.tsv> <rm.genes.tsv> <padloc_per_protein.csv> <motifs_with_RM_genes.tsv> <out_prefix> [ecor_metadata.txt] [ecor_phylogroups.tsv] [strain_label]")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])),
                 "motif_sources_common.R"))

STRAIN <- if (length(args) >= 8 && nzchar(args[8])) args[8] else "E. coli K-12 MG1655"  # row label

PB_OBS <- if (length(args) >= 9 && nzchar(args[9])) args[9] else NULL
long0 <- read_motif_sources(args[1], args[2], args[3], pb_observed_file = PB_OBS)
EXCLUDE <- parse_exclude(EXCLUDE_ARGS)
meth_only <- methylation_only_motifs(long0, args[4], pb_motifs_file_for(PB_OBS), EXCLUDE)
long <- bind_rows(long0, meth_only$rows)
toplot <- summarise_motifs(long) %>% mutate(strain = STRAIN)
toplot <- toplot %>% filter(!grepl("hachiman", family, ignore.case = TRUE))
toplot <- join_ecor_metadata(toplot, "strain", if (length(args) >= 6) args[6] else NULL,
                             if (length(args) >= 7) args[7] else NULL)

fig_w <- fig_width(nrow(toplot))
cap_chars <- caption_chars(fig_w, 8)  # caption font size in pt
caveat <- methylation_only_motifs(long0, args[4], pb_motifs_file_for(PB_OBS), EXCLUDE, width = cap_chars)$caption
nomotif <- no_motif_caption(args[3], cap_chars)
for (x in c(caveat, nomotif)) if (!is.null(x)) cat(x, "\n")

# combination levels: most-supported first, so the legend reads from strongest to weakest evidence
combo_levels <- toplot %>% distinct(sources, n_sources) %>%
  arrange(desc(n_sources), sources) %>% pull(sources)
toplot$sources <- factor(toplot$sources, levels = combo_levels)

# local: 4 extra colours, since a 4th source (PB-obs) allows more combinations
palette_pool <- c("#1B7837", "#4C72B0", "#DD8452", "#8172B3", "#C44E52", "#937860", "#DA8BC3", "#55A868",
                  "#8C8C8C", "#CCB974", "#64B5CD", "#2F4F4F")
if (length(combo_levels) > length(palette_pool))
  stop("more source combinations (", length(combo_levels), ") than palette colours (", length(palette_pool), ")")
combo_colors <- setNames(palette_pool[seq_along(combo_levels)], combo_levels)
# record the colour actually drawn, so the cross-check can verify it rather than re-deriving it
toplot$fill_color <- unname(combo_colors[as.character(toplot$sources)])
stopifnot(!any(is.na(toplot$fill_color)))

cat("motifs:", nrow(toplot), "| source combinations:", length(combo_levels), "\n")
print(as.data.frame(toplot %>% select(motif_label, family, sources, n_sources, n_genes, genes)), right = FALSE)

toplot$family <- order_families(toplot$family)
x_levels <- toplot %>% arrange(family, desc(n_sources), motif_label) %>% pull(motif_label) %>% unique()
toplot$motif_label <- factor(toplot$motif_label, levels = x_levels)

# key: the original three sources, plus PB-obs only when its file was given
shown <- SOURCE_LABELS[names(SOURCE_LABELS) != "PB-obs" | !is.null(PB_OBS)]
src_key <- paste(sprintf("%s = %s", names(shown), shown), collapse = "\n")

p <- ggplot(toplot, aes(x = motif_label, y = strain)) +
  geom_tile(aes(fill = sources), color = "white", linewidth = 0.5) +
  geom_text(aes(label = n_genes,
                color = ifelse(n_sources >= 2, "white", "black")),
            size = 3, fontface = "bold", show.legend = FALSE) +
  # Type IV motifs are the MODIFIED site the enzyme cuts, not a site anything methylates - say so on
  # the tile (ggtext is not installed, so this cannot be a smaller second line on the axis label)
  geom_text(data = subset(toplot, motif_kind == "restriction_target"),
            aes(label = motif_kind, color = ifelse(n_sources >= 2, "white", "black")),
            size = 1.9, vjust = 2.6, show.legend = FALSE) +
  scale_fill_manual(values = combo_colors, name = "Annotated by", drop = FALSE) +
  scale_color_identity() +
  facet_grid(. ~ family, scales = "free_x", space = "free_x") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       caption = paste(c(src_key, "Tile number = R-M genes carrying that motif.", caveat, nomotif),
                       collapse = "\n")) +
  guides(fill = guide_legend(ncol = 1)) +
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
    plot.caption     = element_text(hjust = 0, color = "grey35", size = 8),
    plot.caption.position = "plot",
    legend.position  = "bottom",
    legend.box       = "vertical"
  )

write.csv(toplot %>% select(strain, motif, motif_label, family, motif_kind, sources, n_sources, fill_color, n_genes, genes),
          paste0(args[5], "_motif_by_source_plotted_data.csv"), row.names = FALSE)
if (!is.null(meth_only$table)) {   # every methylation-only motif and what was done with it
  write.csv(meth_only$table, paste0(args[5], "_methylation_only_motifs.csv"), row.names = FALSE)
  print(as.data.frame(meth_only$table %>% select(source, Motif, type, sites, status)), right = FALSE)
}
np <- not_plotted_table(args[3])
if (!is.null(np)) {
  write.csv(np, paste0(args[5], "_proteins_not_plotted.csv"), row.names = FALSE)
  cat("wrote", paste0(args[5], "_proteins_not_plotted.csv"), "\n")
  print(np, right = FALSE)
}
# size from the content (see fig_width / fit_height in motif_sources_common.R)
save_png(p, paste0(args[5], "_motif_by_source_heatmap.png"), width = fig_w, height = fit_height(p, fig_w))
