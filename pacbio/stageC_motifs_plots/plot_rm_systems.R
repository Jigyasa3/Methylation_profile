#!/usr/bin/env Rscript
# Gene map of every R-M system with >= 2 R-M proteins (added 2026-11-09; pipeline step 21, the last step).
# Input: <prefix>_rm_systems_genes.tsv and <prefix>_rm_systems_pieces_rebase.tsv from rm_systems.py.
# One panel per system, genome coordinates (kb). Genes are arrows (strand), labelled with protein and role; the
# domain pieces (overlapping domains merged; unannotated stretches >= 100 aa in white) are drawn on the genes,
# coloured by domain class; under each piece: its best REBASE BLASTP hit (% identity) and, in purple, the motif of
# its best motif-bearing hit (% identity). Labels are staggered on three rows to limit overlap. Genes inside a
# system's span that are not R-M proteins are drawn as dashed outlines (context only).
# Usage: Rscript plot_rm_systems.R <rm_systems_genes.tsv> <rm_systems_pieces_rebase.tsv> <out.png> [title]
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: plot_rm_systems.R <rm_systems_genes.tsv> <rm_systems_pieces_rebase.tsv> <out.png> [title]")
g <- read.delim(args[1], stringsAsFactors = FALSE)
pc <- read.delim(args[2], stringsAsFactors = FALSE, na.strings = c("", "NA"))
title <- if (length(args) >= 4) args[4] else "R-M systems: proteins, domains and REBASE motifs"
if (!nrow(g)) {   # nothing to draw: write a placeholder so the step still leaves a figure
  p <- ggplot() + annotate("text", x = 0, y = 0, label = "No MTase/REase with other R-M proteins") + theme_void()
  ggsave(args[3], p, width = 6, height = 2, dpi = 150, bg = "white"); quit(save = "no")
}
lv <- unique(g$system_name)
g <- g %>% mutate(system_name = factor(system_name, levels = lv), len = end - start + 1,
                  head = pmin(150, len / 4), id = sub(".*_", "", protein),
                  label = ifelse(member == "yes", sprintf("%s  %s (%d aa)", protein, role, length_aa), id))
# arrow polygons
arrow_poly <- function(r, h = 0.32) {
  if (r$strand == "+") {
    x <- c(r$start, r$end - r$head, r$end, r$end - r$head, r$start); y <- c(-h, -h, 0, h, h)
  } else {
    x <- c(r$end, r$start + r$head, r$start, r$start + r$head, r$end); y <- c(-h, -h, 0, h, h)
  }
  data.frame(system_name = r$system_name, protein = r$protein, member = r$member, x = x / 1000, y = y)
}
polys <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) arrow_poly(g[i, ])))
fill_of <- function(cl) case_when(
  cl == "unannotated" ~ "unannotated",
  grepl(" + ", cl, fixed = TRUE) ~ "mixed (overlapping domains)",
  cl == "MTase" ~ "MTase", cl == "REase" ~ "REase", cl == "specificity" ~ "specificity (TRD)",
  cl == "nuclease/helicase" ~ "nuclease / helicase (generic)", TRUE ~ "other")
cols <- c("MTase" = "#B35806", "REase" = "#B2182B", "specificity (TRD)" = "#542788",
          "nuclease / helicase (generic)" = "#2D6A9F", "mixed (overlapping domains)" = "#E08214",
          "other" = "#7F7F7F", "unannotated" = "white")
short <- function(x, n = 18) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "~"), x)
pc <- pc %>% mutate(system_name = factor(system_name, levels = lv), fill = fill_of(class),
                    x0 = genome_start / 1000, x1 = genome_end / 1000, mid = (x0 + x1) / 2) %>%
  arrange(system_name, genome_start) %>% group_by(system_name) %>%
  mutate(tier = (row_number() - 1) %% 3) %>% ungroup() %>%
  mutate(y_lab = -0.55 - 0.42 * tier,
         lab = paste0(ifelse(label == "unannotated", "unannot.", short(gsub("\\+", " + ", label), 22)), "\n",
                      ifelse(is.na(best_hit), "no REBASE hit", sprintf("%s %.0f%%", short(best_hit), best_pident))),
         mot = ifelse(is.na(motif), "", sprintf("%s %.0f%%", motif, motif_pident)))
gl <- g %>% mutate(x = (start + end) / 2000)

p <- ggplot() +
  geom_polygon(data = subset(polys, member == "no"), aes(x, y, group = protein), fill = "white", colour = "grey70",
               linewidth = 0.3, linetype = "dashed") +
  geom_polygon(data = subset(polys, member == "yes"), aes(x, y, group = protein), fill = "grey88", colour = "grey30", linewidth = 0.35) +
  geom_rect(data = pc, aes(xmin = x0, xmax = x1, ymin = -0.24, ymax = 0.24, fill = fill), colour = "grey20", linewidth = 0.25) +
  geom_text(data = subset(gl, member == "yes"), aes(x = x, y = 0.55, label = label), size = 2.7, fontface = "bold") +
  geom_text(data = subset(gl, member == "no"), aes(x = x, y = 0.45, label = label), size = 2.3, colour = "grey55") +
  geom_segment(data = pc, aes(x = mid, xend = mid, y = -0.25, yend = y_lab + 0.12), colour = "grey60", linewidth = 0.2) +
  geom_text(data = pc, aes(x = mid, y = y_lab, label = lab), size = 2.05, lineheight = 0.9, vjust = 1, colour = "grey15") +
  geom_text(data = pc, aes(x = mid, y = y_lab - 0.27, label = mot), size = 2.05, vjust = 1, colour = "#542788") +
  facet_wrap(~ system_name, ncol = 1, scales = "free_x") +
  scale_fill_manual(values = cols, name = "Domain class") +
  scale_y_continuous(limits = c(-1.75, 0.75), breaks = NULL) +
  labs(x = "genome position (kb)", y = NULL, title = title,
       caption = paste("Systems: proteins grouped by MicrobeMod / PADLOC / DefenseFinder, plus R-M neighbours (<= 3 genes, same strand);",
                       "dashed outlines: genes inside the system that are not R-M proteins.",
                       "\nDomains: Pfam 37 + MicrobeMod R-M HMMs, overlapping domains merged; unannotated stretches >= 100 aa in white.",
                       "Under each piece: best REBASE BLASTP hit (% identity); purple: motif of the best motif-bearing hit (% identity).")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 10),
        plot.caption = element_text(hjust = 0, colour = "grey35", size = 7.5), legend.position = "bottom",
        plot.background = element_rect(fill = "white", colour = NA))
w <- max(12, 2.3 * max(tapply(g$end, g$system, max) - tapply(g$start, g$system, min)) / 1000)
h <- 1.3 + 2.9 * length(lv)
if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(args[3], width = w, height = h, units = "in", res = 300, background = "white")
} else png(args[3], width = w, height = h, units = "in", res = 300)
print(p); invisible(dev.off())
message("wrote ", args[3])
