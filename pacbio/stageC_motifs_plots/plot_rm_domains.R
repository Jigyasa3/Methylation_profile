#!/usr/bin/env Rscript
# Domain architecture of every DNA methyltransferase (step 19) or restriction endonuclease (step 20), one figure
# (added 2026-11-09; generalised from plot_mtase_domains.R).
# Input: <prefix>_<e>_proteins.tsv and <prefix>_<e>_pieces_rebase.tsv from rm_domains.py --enzyme <e>.
# One panel per enzyme (multi-domain ones first), its own x axis (aa). Each piece = merged overlapping domains or an
# unannotated stretch >= 100 aa, coloured by domain class; above it the domain name(s), below it the best REBASE
# hit (top bitscore: name, % identity) and the best motif-bearing hit (motif, % identity).
# Usage: Rscript plot_rm_domains.R <proteins.tsv> <pieces_rebase.tsv> <out.png> [title]
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: plot_rm_domains.R <proteins.tsv> <pieces_rebase.tsv> <out.png> [title]")
prot <- read.delim(args[1], stringsAsFactors = FALSE)
pc <- read.delim(args[2], stringsAsFactors = FALSE, na.strings = c("", "NA"))
title <- if (length(args) >= 4) args[4] else "Domain architecture"

prot <- prot %>% arrange(desc(multi_domain == "yes"), suppressWarnings(as.integer(sub(".*_", "", protein))), protein) %>%
  mutate(panel = sprintf("%s (%d aa)%s", protein, length_aa, ifelse(multi_domain == "yes", "  - multi-domain", "")))
lv <- prot$panel
fill_of <- function(cl) case_when(
  cl == "unannotated" ~ "unannotated",
  grepl(" + ", cl, fixed = TRUE) ~ "mixed (overlapping domains)",
  cl == "MTase" ~ "MTase",
  cl == "REase" ~ "REase",
  cl == "specificity" ~ "specificity (TRD)",
  cl == "nuclease/helicase" ~ "nuclease / helicase (generic)",
  TRUE ~ "other")
cols <- c("MTase" = "#B35806", "REase" = "#B2182B", "specificity (TRD)" = "#542788",
          "nuclease / helicase (generic)" = "#2D6A9F", "mixed (overlapping domains)" = "#E08214",
          "other" = "#7F7F7F", "unannotated" = "white")
short <- function(x, n = 22) ifelse(is.na(x), NA, ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "~"), x))
pc <- pc %>% left_join(prot %>% select(protein, panel), by = "protein") %>%
  mutate(panel = factor(panel, levels = lv), fill = fill_of(class), mid = (start + end) / 2,
         dom_label = ifelse(label == "unannotated", "unannotated", gsub("\\+", " + ", label)),
         hit_label = ifelse(is.na(best_hit), "no REBASE hit",
                            sprintf("%s %.0f%%", short(best_hit), best_pident)),
         motif_label = ifelse(is.na(motif), "", sprintf("motif %s %.0f%%", motif, motif_pident)))
lens <- prot %>% mutate(panel = factor(panel, levels = lv))

p <- ggplot() +
  geom_segment(data = lens, aes(x = 1, xend = length_aa, y = 0, yend = 0), linewidth = 0.8, colour = "grey55") +
  geom_rect(data = pc, aes(xmin = start, xmax = end, ymin = -0.35, ymax = 0.35, fill = fill),
            colour = "grey20", linewidth = 0.3) +
  geom_text(data = pc, aes(x = mid, y = 0.62, label = dom_label), size = 2.5, fontface = "bold") +
  geom_text(data = pc, aes(x = mid, y = -0.62, label = hit_label), size = 2.2, colour = "grey20") +
  geom_text(data = pc, aes(x = mid, y = -0.95, label = motif_label), size = 2.2, colour = "#542788") +
  facet_wrap(~ panel, ncol = 1, scales = "free_x") +
  scale_fill_manual(values = cols, name = "Domain class", drop = TRUE) +
  scale_y_continuous(limits = c(-1.15, 0.85), breaks = NULL) +
  labs(x = "amino-acid position", y = NULL, title = title,
       caption = paste("Domains: Pfam 37 (gathering cut-offs) + MicrobeMod R-M HMMs; overlapping domains merged into one piece;",
                       "unannotated stretches >= 100 aa shown in white.",
                       "\nBelow each piece: best REBASE BLASTP hit of that piece (% identity), and in purple the best hit with a",
                       "recognition motif.")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
        plot.caption = element_text(hjust = 0, colour = "grey35", size = 7.5), legend.position = "bottom",
        plot.background = element_rect(fill = "white", colour = NA))
h <- 1.2 + 1.25 * length(lv)
if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(args[3], width = 12, height = h, units = "in", res = 300, background = "white")
} else png(args[3], width = 12, height = h, units = "in", res = 300)
print(p); invisible(dev.off())
message("wrote ", args[3])
