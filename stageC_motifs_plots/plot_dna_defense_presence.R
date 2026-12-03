#!/usr/bin/env Rscript
# DNA-modification-based defence systems: presence/absence of COMPLETE systems in one genome, from the
# PADLOC and DefenseFinder system calls (added 2026-11-09). One genome row, one tile per system, coloured by
# which tool(s) called it complete.
# A system counts only when the tool CALLED it (PADLOC row in the step-6 filtered CSV / DefenseFinder row in
# the step-5b systems.tsv); single HMM hits outside a called system never count. On top of that:
#   Pt-Dnd   DndA, B, C, D, E and F, G, H must all be among the genes of the called systems.
#            PADLOC: PT_DndABCDE + PT_DndFGH (two separate systems) -> both needed.
#            DefenseFinder: Dnd_ABCDEFGH (its DptF/G/H = DndF/G/H); Dnd_ABCDE alone lacks FGH.
#   Pt-Ssp   SspA, B, C, D and F, G, H. PADLOC: PT_SspABCD + PT_SspFGH. DefenseFinder: SspBCDE with
#            SspF, G, H among its genes; DefenseFinder has no SspA profile, so A is not required from it.
#   BREX     any subtype (PADLOC brex_type_I-VI; DefenseFinder BREX*)
#   Vsr/VSPR PADLOC VSPR (Vsr + DNA MTase); DefenseFinder has no Vsr model
#   Hachiman any subtype (PADLOC hachiman_*; DefenseFinder Hachiman*)
#   DdmDE    PADLOC DdmDE; DefenseFinder DdmDE
# Usage: Rscript plot_dna_defense_presence.R <padloc_complete_systems_filtered.csv> <df_systems.tsv> <df_genes.tsv> <out_prefix> [strain_label]
#   writes <out_prefix>_dna_defense_presence_heatmap.png and <out_prefix>_dna_defense_presence_plotted_data.csv
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("usage: plot_dna_defense_presence.R <padloc_filtered.csv> <df_systems.tsv> <df_genes.tsv> <out_prefix> [strain_label]")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])),
                 "motif_sources_common.R"))   # fig_width, caption_chars, wrap_caption, fit_height, save_png
STRAIN <- if (length(args) >= 5 && nzchar(args[5])) args[5] else basename(args[4])

# system -> regex on the PADLOC `system` column / DefenseFinder `subtype` (or `type`), and the component
# proteins each tool must contribute (NULL = the tool's own call is enough)
SYSTEMS <- list(
  "Pt-Dnd"   = list(pad = "^PT_Dnd(ABCDE|FGH)$", pad_need = c("^PT_DndABCDE$", "^PT_DndFGH$"),
                    df = "^Dnd_ABCDEFGH$", comp = paste0("Dnd", c("A", "B", "C", "D", "E", "F", "G", "H")),
                    df_comp = paste0("Dnd", c("A", "B", "C", "D", "E", "F", "G", "H"))),
  "Pt-Ssp"   = list(pad = "^PT_Ssp(ABCD|FGH)$", pad_need = c("^PT_SspABCD$", "^PT_SspFGH$"),
                    df = "^SspBCDE$", comp = paste0("Ssp", c("A", "B", "C", "D", "F", "G", "H")),
                    df_comp = paste0("Ssp", c("B", "C", "D", "F", "G", "H"))),
  "BREX"     = list(pad = "^brex_", df = "^BREX"),
  "Vsr/VSPR" = list(pad = "^VSPR$", df = NA),   # no DefenseFinder model
  "Hachiman" = list(pad = "^hachiman_", df = "^Hachiman"),
  "DdmDE"    = list(pad = "^DdmDE$", df = "^DdmDE$")
)

# component name as the PADLOC protein.name / DefenseFinder gene_name gives it -> DndA..H, SspA..H
norm_comp <- function(x) {
  x <- sub("^.*__", "", x)          # DefenseFinder: Dnd_ABCDEFGH__DptF -> DptF
  x <- sub("_[0-9]+$", "", x)       # SspD_2 -> SspD
  sub("^Dpt", "Dnd", x)             # DptF/G/H are DndF/G/H
}
collapse <- function(x) paste(sort(unique(x[!is.na(x) & x != ""])), collapse = ";")
tag <- function(a, b) if (length(a)) paste0(a, "#", b) else character()   # system#id; paste0 on empty gives "#"

pad <- read.csv(args[1], stringsAsFactors = FALSE)
dfs <- read.delim(args[2], stringsAsFactors = FALSE)
dfg <- read.delim(args[3], stringsAsFactors = FALSE)

pad_calls <- function(s) {
  hit <- pad %>% filter(grepl(s$pad, system))
  comps <- norm_comp(hit$protein.name)
  ok <- nrow(hit) > 0
  if (!is.null(s$pad_need)) ok <- ok && all(sapply(s$pad_need, function(r) any(grepl(r, hit$system))))
  if (!is.null(s$comp)) ok <- ok && all(s$comp %in% comps)
  list(present = ok,
       systems = collapse(tag(hit$system, hit$system.number)),
       genes = collapse(hit$target.name), comps = collapse(comps),
       missing = if (is.null(s$comp)) "" else collapse(setdiff(s$comp, comps)))
}
df_calls <- function(s) {
  if (is.na(s$df)) return(list(present = NA, systems = "no DefenseFinder model", genes = "", comps = "", missing = ""))
  sys <- dfs %>% filter(grepl(s$df, subtype) | grepl(s$df, type))
  g <- dfg %>% filter(sys_id %in% sys$sys_id)
  comps <- norm_comp(g$gene_name)
  ok <- nrow(sys) > 0
  if (!is.null(s$df_comp)) ok <- ok && all(s$df_comp %in% comps)
  list(present = ok, systems = collapse(tag(sys$subtype, sys$sys_id)),
       genes = collapse(g$hit_id), comps = collapse(comps),
       missing = if (is.null(s$df_comp)) "" else collapse(setdiff(s$df_comp, comps)))
}

STATUS <- c("PADLOC + DefenseFinder", "PADLOC only", "DefenseFinder only", "absent")
toplot <- bind_rows(lapply(names(SYSTEMS), function(nm) {
  p <- pad_calls(SYSTEMS[[nm]]); d <- df_calls(SYSTEMS[[nm]])
  dp <- isTRUE(d$present)
  data.frame(strain = STRAIN, system = nm,
             status = if (p$present && dp) STATUS[1] else if (p$present) STATUS[2] else if (dp) STATUS[3] else STATUS[4],
             padloc_complete = p$present, padloc_systems = p$systems, padloc_genes = p$genes,
             padloc_components = p$comps, padloc_missing_components = p$missing,
             defensefinder_complete = d$present, defensefinder_systems = d$systems, defensefinder_genes = d$genes,
             defensefinder_components = d$comps, defensefinder_missing_components = d$missing,
             stringsAsFactors = FALSE)
}))
print(as.data.frame(toplot %>% select(system, status, padloc_systems, defensefinder_systems)), right = FALSE)

toplot$system <- factor(toplot$system, levels = names(SYSTEMS))
toplot$status <- factor(toplot$status, levels = STATUS)
fig_w <- fig_width(nrow(toplot))
cap_w <- caption_chars(fig_w, 11 * 0.8)
caption <- paste(sapply(c(
  "Complete DNA-modification-based defence systems called by PADLOC (complete systems, step 6) and DefenseFinder (step 5b). Single HMM hits outside a called system are not counted.",
  "Pt-Dnd: DndA-E and DndF-H in called systems (PADLOC PT_DndABCDE + PT_DndFGH; DefenseFinder Dnd_ABCDEFGH).",
  "Pt-Ssp: SspA-D and SspF-H (PADLOC PT_SspABCD + PT_SspFGH; DefenseFinder SspBCDE incl. SspF-H, no SspA profile in DefenseFinder).",
  "BREX, Hachiman: any subtype. Vsr/VSPR: PADLOC only (no DefenseFinder model)."),
  wrap_caption, width = cap_w), collapse = "\n")

p <- ggplot(toplot, aes(x = system, y = strain)) +
  geom_tile(aes(fill = status), color = "white", linewidth = 0.5, show.legend = TRUE) +  # keys for unused levels too
  geom_text(data = subset(toplot, status == "absent"), aes(label = "absent"), size = 3, color = "grey45") +
  scale_fill_manual(values = c("PADLOC + DefenseFinder" = "#1B7837", "PADLOC only" = "#5AAE61",
                               "DefenseFinder only" = "#762A83", "absent" = "grey92"),
                    drop = FALSE, name = "Complete system called by") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, caption = caption) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x      = element_text(angle = 60, hjust = 0, vjust = 0, face = "bold"),
    axis.text.y      = element_text(face = "bold"),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    plot.caption     = element_text(hjust = 0, color = "grey35"),
    plot.caption.position = "plot",
    legend.position  = "bottom"
  ) +
  guides(fill = guide_legend(nrow = 2))

write.csv(toplot, paste0(args[4], "_dna_defense_presence_plotted_data.csv"), row.names = FALSE)
save_png(p, paste0(args[4], "_dna_defense_presence_heatmap.png"), width = fig_w, height = fit_height(p, fig_w))
