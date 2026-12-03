# Shared helpers for the MG1655 motif heatmaps (plot_motif_presence.R, plot_motif_by_source.R).
# Reads the motifs annotated by three sources and returns one long table.
#
# Sources
#   MM-obs     observed_motifs column of *_MicrobeMod_RM_genes_with_observed_motifs.tsv
#              = motifs actually seen in the nanopore methylation data
#   MM-REBASE  "Homolog motif" column of *.rm.genes.tsv (MicrobeMod BLASTP vs REBASE)
#   PAD+DF     assignment column of *_defensefinder_padloc_rebase_motifs_per_protein.csv
#              (motif-informative PADLOC *and* DefenseFinder proteins vs REBASE)
#   PB-obs     (local addition, PacBio only, optional) observed_motifs column of
#              *_PBkinetics_RM_genes_with_observed_motifs.tsv = motifs found by SMRT Link ipdSummary +
#              pbmotifmaker in the HiFi kinetics, linked to MicrobeMod R-M genes (pacbio/pbmotifs_with_RM_genes.py)
#
# Motif normalisation: N-runs are expanded (AACN6GTGC -> AACNNNNNNGTGC) before matching, so the same
# site written two ways is one motif. The axis label uses the compressed form (runs of >=4 N -> N<count>).
# IUPAC codes (W, Y, R, ...) are kept literal; no ambiguity expansion.
#
# PADLOC 'check' proteins carry several motifs. Only the first (best REBASE hit) is used by default,
# matching ecoli_MG1655_padloc_vs_microbemod_motifs.tsv, where the remainder were reported as
# padloc_check_alternatives and judged not real for this genome. padloc_all_motifs = TRUE includes them.
#
# Duplicate-motif rule: when the same motif is observed with more than one methylation type, the 5mC
# entry is kept and the other dropped; a motif seen only as 6mA is kept as 6mA. In MG1655 this keeps
# CCWGG once, as 5mC (Dcm), and drops the CCWGG 6mA observation, which matches no R-M gene and is
# likely 5mC/6mA crosstalk. See dedup_prefer_5mC() and read_methylation_motifs().

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tidyr)
})

SOURCE_LEVELS <- c("MM-obs", "PB-obs", "MM-REBASE", "PAD+DF")
SOURCE_LABELS <- c("MM-obs"    = "MicrobeMod observed (methylation data)",
                   "MM-REBASE" = "MicrobeMod REBASE (homology)",
                   "PB-obs"    = "PacBio kinetics observed (SMRT Link ipdSummary + motifMaker)",
                   "PAD+DF"    = "PADLOC + DefenseFinder, REBASE (homology)")

# "AACN6GTGC" -> "AACNNNNNNGTGC"; a bare N (no digits) is left as one N
expand_n <- function(x) {
  vapply(x, function(s) {
    if (is.na(s) || s == "") return(s)
    repeat {
      m <- str_match(s, "N(\\d+)")
      if (is.na(m[1, 1])) break
      s <- str_replace(s, "N\\d+", strrep("N", as.integer(m[1, 2])))
    }
    s
  }, character(1), USE.NAMES = FALSE)
}

# "AACNNNNNNGTGC" -> "AACN6GTGC"; runs of 3 or fewer N are left expanded
compress_n <- function(x) {
  vapply(x, function(s) {
    if (is.na(s) || s == "") return(s)
    repeat {
      m <- str_match(s, "(N{4,})")
      if (is.na(m[1, 1])) break
      s <- str_replace(s, "N{4,}", paste0("N", nchar(m[1, 2])))
    }
    s
  }, character(1), USE.NAMES = FALSE)
}

# split a cell holding several motifs and drop the "(6mA)" / "(5mC)" annotation
split_motifs <- function(x) {
  x <- str_split(x %||% "", "\\s*[;,]\\s*")[[1]]
  x <- str_trim(str_remove(x, "\\s*\\([^)]*\\)\\s*$"))
  x[x != "" & !is.na(x) & !str_detect(x, regex("^(NA|none|no motif assigned)$", ignore_case = TRUE))]
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a)) b else a

# family label in the style of the original wide CSV: "RM_Type_II\n(Singleton)"
family_label <- function(system_type, operon) {
  kind <- ifelse(str_detect(operon, regex("^RM Operon", ignore_case = TRUE)), "RM Operon", "Singleton")
  paste0(system_type, "\n(", kind, ")")
}

read_motif_sources <- function(observed_file, mm_rm_genes_file, padloc_file,
                               padloc_all_motifs = FALSE, pb_observed_file = NULL) {
  obs <- read.delim(observed_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  mm  <- read.delim(mm_rm_genes_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  pad <- read.csv(padloc_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  # the per-protein table may be PADLOC-only (old "system") or PADLOC+DefenseFinder (padloc_system/df_subtype)
  pad$tool_system <- if ("padloc_system" %in% names(pad)) {
    coalesce(pad$padloc_system, pad$df_subtype)
  } else pad$system

  long <- function(df, gene_col, motif_col, source, sys_col = NULL, op_col = NULL) {
    if (!motif_col %in% names(df)) stop("missing column '", motif_col, "' in the ", source, " file")
    rows <- lapply(seq_len(nrow(df)), function(i) {
      motifs <- split_motifs(df[[motif_col]][i])
      if (!length(motifs)) return(NULL)
      if (source == "PAD+DF" && !padloc_all_motifs) motifs <- motifs[1]
      tibble::tibble(
        source = source,
        gene   = df[[gene_col]][i],
        motif_raw = motifs,
        system = if (is.null(sys_col)) NA_character_ else df[[sys_col]][i],
        operon = if (is.null(op_col))  NA_character_ else df[[op_col]][i]
      )
    })
    bind_rows(rows)
  }

  all_rows <- bind_rows(
    long(obs, "Gene", "observed_motifs", "MM-obs",    "System Type", "Operon"),
    long(mm,  "Gene", "Homolog motif",   "MM-REBASE", "System Type", "Operon"),
    long(pad, "protein_id", "assignment", "PAD+DF", "tool_system", NULL),
    if (!is.null(pb_observed_file) && nzchar(pb_observed_file))
      long(read.delim(pb_observed_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA")),
           "Gene", "observed_motifs", "PB-obs", "System Type", "Operon")
  ) %>%
    mutate(motif = expand_n(motif_raw),
           motif_label = compress_n(motif))

  # one family per motif: prefer the MicrobeMod system type (both MM files carry Operon), else PADLOC's
  fam <- all_rows %>%
    filter(source != "PAD+DF", !is.na(system), !is.na(operon)) %>%
    distinct(motif, system, operon) %>%
    mutate(family = family_label(system, operon)) %>%
    distinct(motif, family) %>%
    group_by(motif) %>% slice(1) %>% ungroup()
  fam_pad <- all_rows %>%
    filter(!motif %in% fam$motif, !is.na(system)) %>%
    distinct(motif, system) %>%
    mutate(family = paste0(system, "\n(PADLOC/DF)")) %>%
    group_by(motif) %>% slice(1) %>% ungroup() %>% select(motif, family)

  # motif_kind (methylation vs restriction_target) is authoritative in the per-protein table
  kinds <- bind_rows(lapply(seq_len(nrow(pad)), function(i) {
    ms <- split_motifs(pad$assignment[i])
    if (!length(ms)) return(NULL)
    if (!padloc_all_motifs) ms <- ms[1]
    tibble::tibble(motif = expand_n(ms),
                   motif_kind = if ("motif_kind" %in% names(pad)) pad$motif_kind[i] else NA_character_)
  })) %>%
    filter(!is.na(motif_kind), motif_kind != "") %>%
    group_by(motif) %>%
    summarise(motif_kind = if (n_distinct(motif_kind) == 1) motif_kind[1] else "mixed", .groups = "drop")

  all_rows %>%
    left_join(bind_rows(fam, fam_pad), by = "motif") %>%
    left_join(kinds, by = "motif") %>%
    mutate(family = coalesce(family, "Unassigned"),
           motif_kind = coalesce(motif_kind, ""),
           source = factor(source, levels = SOURCE_LEVELS))
}

# One row per motif: if a motif is observed with several methylation types, keep the 5mC row;
# otherwise keep the single row it has. Ties within a type are broken by most methylated sites.
dedup_prefer_5mC <- function(tbl, motif_col = "motif", type_col = "Methylation_type",
                             sites_col = "Methylated_sites") {
  tbl %>%
    group_by(.data[[motif_col]]) %>%
    arrange(.data[[type_col]] != "5mC", desc(.data[[sites_col]]), .by_group = TRUE) %>%
    mutate(dropped_duplicate_of = if (n() > 1) paste(.data[[type_col]][-1], collapse = "/") else NA_character_) %>%
    slice(1) %>%
    ungroup()
}

# MicrobeMod *_motifs_with_RM_genes.tsv: motifs found in the methylation data, with the R-M genes
# they matched. Returns the deduplicated table plus an `unassigned` flag (no matching gene).
read_methylation_motifs <- function(file) {
  if (is.null(file) || !file.exists(file)) return(NULL)
  d <- read.delim(file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  d %>%
    mutate(motif = expand_n(Motif),
           n_matched_genes = suppressWarnings(as.integer(n_matched_genes)),
           n_matched_genes = tidyr::replace_na(n_matched_genes, 0L),
           unassigned = n_matched_genes == 0)
}

# Wrap a long caption line so it stays inside the plot width.
wrap_caption <- function(txt, width = 112) paste(strwrap(txt, width = width), collapse = "\n")

# Caption line for observed motifs that matched no R-M gene (NULL when there are none).
unassigned_caption <- function(meth_tbl, width = 112) {
  if (is.null(meth_tbl)) return(NULL)
  un <- meth_tbl %>% filter(unassigned)
  if (!nrow(un)) return(NULL)
  assigned <- meth_tbl %>% filter(!unassigned) %>% select(motif, assigned_type = Methylation_type)
  un <- left_join(un, assigned, by = "motif")
  wrap_caption(width = width, paste0("Not plotted: ",
         paste(sprintf("%s as %s (%s sites, no R-M gene%s)",
                       un$Motif, un$Methylation_type, un$Methylated_sites,
                       ifelse(is.na(un$assigned_type), "",
                              sprintf("; same motif assigned as %s, so likely %s/%s crosstalk",
                                      un$assigned_type, un$assigned_type, un$Methylation_type))),
               collapse = "; "),
         "."))
}

# Caption line for motif-informative proteins that carry no REBASE motif, so contribute no column to
# the heatmap (in MG1655: the two McrBC proteins DefenseFinder adds, plus Mrr from PADLOC).
# NULL when every motif-informative protein has a motif.
no_motif_caption <- function(per_protein_file, width = 112) {
  if (is.null(per_protein_file) || !file.exists(per_protein_file)) return(NULL)
  d <- read.csv(per_protein_file, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  if (!all(c("category", "protein_id") %in% names(d))) return(NULL)
  nm <- d[d$category == "no_motif", , drop = FALSE]
  if (!nrow(nm)) return(NULL)
  sys <- if ("padloc_system" %in% names(nm)) coalesce(nm$padloc_system, nm$df_subtype) else nm$system
  tool <- if ("found_by" %in% names(nm)) paste0(", ", nm$found_by) else ""
  # all Type IV / modification-dependent? then say why they have no motif
  why <- if (all(grepl("Type_IV|McrBC|Mrr", paste(sys, nm$df_gene_name), ignore.case = TRUE), na.rm = TRUE))
    " Type IV enzymes cut modified DNA, so they have no recognition motif of their own." else ""
  wrap_caption(width = width, paste0("Also not shown: ", nrow(nm),
         " motif-informative protein(s) with no REBASE motif - ",
         paste(sprintf("%s (%s%s)", nm$protein_id, sys, tool), collapse = "; "), ".", why))
}

# Companion table for the caption: every motif-informative protein that contributes no motif column.
# (Proteins excluded by the motif-informative rule itself are already listed, with their flag, in
# *_defensefinder_padloc_motif_informative.csv.)
not_plotted_table <- function(per_protein_file) {
  if (is.null(per_protein_file) || !file.exists(per_protein_file)) return(NULL)
  d <- read.csv(per_protein_file, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  if (!all(c("category", "protein_id") %in% names(d))) return(NULL)
  nm <- d[d$category == "no_motif", , drop = FALSE]
  if (!nrow(nm)) return(NULL)
  data.frame(
    protein_id = nm$protein_id,
    found_by   = if ("found_by" %in% names(nm)) nm$found_by else NA_character_,
    system     = if ("padloc_system" %in% names(nm)) coalesce(nm$padloc_system, nm$df_subtype) else nm$system,
    gene_name  = if ("df_gene_name" %in% names(nm)) coalesce(nm$df_gene_name, nm$padloc_protein) else NA_character_,
    n_hits_passing = nm$n_hits_passing,
    reason     = "motif-informative but no REBASE hit carried a motif",
    stringsAsFactors = FALSE)
}

# per motif: which sources support it, how many genes carry it
summarise_motifs <- function(long_tbl) {
  long_tbl %>%
    group_by(motif, motif_label, family, motif_kind) %>%
    summarise(sources   = paste(sort(unique(as.character(source))), collapse = " + "),
              n_sources = n_distinct(source),
              n_genes   = n_distinct(gene[!is.na(gene)]),   # methylation-only rows carry no gene
              genes     = paste(sort(unique(gene[!is.na(gene)])), collapse = "; "),
              .groups = "drop") %>%
    arrange(family, desc(n_sources), motif)
}

# ---- Methylation-only motifs (added 2026-11-09) ---------------------------------------------------------
# A motif observed in the methylation data that matches no R-M gene used to be named only in the caption
# ("Not plotted"). It is now drawn in its own facet, UNASSIGNED_FAMILY, with tile number 0 (no gene), and its
# modification type in the axis label. Sources: MicrobeMod *_motifs_with_RM_genes.tsv (MM-obs) and, PacBio
# only, *_PBkinetics*_motifs_with_RM_genes.tsv (PB-obs). Rules, per unassigned row (n_matched_genes == 0):
#   excluded   motif in the --exclude=M1,M2 list               -> not plotted, named in the caption
#   crosstalk  same motif assigned/called as another type, or flagged likely_5mC_crosstalk (the duplicate-motif
#              rule: the 5mC entry is kept)                     -> not plotted, named in the caption (as before)
#   added to existing column   motif already plotted from a gene-linked source -> its source joins that column
#   plotted as Unassigned      otherwise
UNASSIGNED_FAMILY <- "Unassigned\n(methylation only)"

# "--exclude=RC,GATC" values -> normalised motifs (upper case, N-runs expanded)
parse_exclude <- function(exclude_args) {
  m <- unlist(strsplit(sub("^--exclude=", "", exclude_args), "[,;[:space:]]+"))
  m <- m[!is.na(m) & m != ""]
  if (!length(m)) character() else expand_n(toupper(m))
}

# PacBio motif table written next to the PB-obs per-gene table by pacbio/pbmotifs_with_RM_genes.py
pb_motifs_file_for <- function(pb_observed_file) {
  if (is.null(pb_observed_file) || !nzchar(pb_observed_file)) return(NULL)
  f <- sub("_RM_genes_with_observed_motifs\\.tsv$", "_motifs_with_RM_genes.tsv", pb_observed_file)
  if (f == pb_observed_file || !file.exists(f)) { warning("no PacBio motif table next to ", pb_observed_file); return(NULL) }
  f
}

# Facet order: families alphabetically, the methylation-only facet last
order_families <- function(fam) {
  lv <- sort(unique(as.character(fam)))
  factor(fam, levels = c(setdiff(lv, UNASSIGNED_FAMILY), intersect(lv, UNASSIGNED_FAMILY)))
}

# Returns list(rows = rows to bind to read_motif_sources() output, table = one row per unassigned motif with
# its status, caption = caption lines or NULL).
methylation_only_motifs <- function(long_tbl, mm_mwg_file, pb_mwg_file = NULL, exclude = character(),
                                    width = 112) {
  read_un <- function(file, source, type_col) {
    if (is.null(file) || !file.exists(file)) return(NULL)
    d <- read.delim(file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
    if (!nrow(d)) return(NULL)
    n <- suppressWarnings(as.integer(d$n_matched_genes)); n[is.na(n)] <- 0L
    d$motif <- expand_n(toupper(d$Motif))
    other <- vapply(seq_len(nrow(d)), function(i)
      paste(setdiff(unique(d$Methylation_type[n > 0 & d$motif == d$motif[i]]), d$Methylation_type[i]),
            collapse = "/"), character(1))
    tibble::tibble(
      source = source, motif = d$motif, Motif = d$Motif,
      type   = if (type_col %in% names(d)) d[[type_col]] else d$Methylation_type,
      sites  = if ("Methylated_sites" %in% names(d)) d$Methylated_sites else d$nDetected,
      crosstalk_with = other,
      flag   = if ("flag" %in% names(d)) coalesce(d$flag, "") else "")[n == 0, ]
  }
  un <- bind_rows(read_un(mm_mwg_file, "MM-obs", "Methylation_type"),
                  read_un(pb_mwg_file, "PB-obs", "pb_modificationType"))   # PacBio's own type names (m4C, ...)
  if (!nrow(un)) return(list(rows = NULL, table = NULL, caption = NULL))
  un <- un %>% mutate(status = case_when(
    motif %in% exclude ~ "excluded",
    crosstalk_with != "" | flag == "likely_5mC_crosstalk" ~ "crosstalk",
    motif %in% long_tbl$motif ~ "added to existing column",
    TRUE ~ "plotted as Unassigned"))

  existing <- long_tbl %>% distinct(motif, motif_label, family, motif_kind) %>%
    group_by(motif) %>% slice(1) %>% ungroup()
  rows <- un %>% filter(status %in% c("plotted as Unassigned", "added to existing column")) %>%
    group_by(motif) %>% mutate(types = paste(unique(type), collapse = "/")) %>% ungroup() %>%
    left_join(existing, by = "motif") %>%
    transmute(source = factor(source, levels = SOURCE_LEVELS), gene = NA_character_, motif_raw = Motif,
              system = NA_character_, operon = NA_character_, motif,
              motif_label = coalesce(motif_label, paste0(compress_n(motif), " (", types, ")")),
              family = coalesce(family, UNASSIGNED_FAMILY),
              motif_kind = coalesce(motif_kind, "methylation"))

  cap <- c(
    if (any(un$status == "plotted as Unassigned"))
      "Unassigned (methylation only) = motif observed in the methylation data that matches no R-M gene (0 genes).",
    if (any(un$status == "crosstalk")) with(un[un$status == "crosstalk", ], paste0("Not plotted: ",
      paste(sprintf("%s as %s (%s, %s sites, no R-M gene; same motif %s, so likely crosstalk)", Motif, type, source, sites,
                    ifelse(crosstalk_with != "", paste("assigned as", crosstalk_with), "also called 5mC")),
            collapse = "; "), ".")),
    if (any(un$status == "excluded")) with(un[un$status == "excluded", ], paste0("Excluded by request: ",
      paste(sprintf("%s (%s, %s, %s sites)", Motif, type, source, sites), collapse = "; "), ".")))
  list(rows = rows, table = un,
       caption = if (length(cap)) paste(vapply(cap, wrap_caption, "", width = width), collapse = "\n") else NULL)
}

# Original ECOR metadata join, kept for runs on ECOR strains. Returns the table unchanged
# when no ECOR-style strain names are present (as for MG1655).
join_ecor_metadata <- function(tbl, strain_col = "strain",
                               metadata_file = NULL, phylogroup_file = NULL) {
  strains <- unique(as.character(tbl[[strain_col]]))
  if (!any(str_detect(strains, "^ECOR-\\d+$"))) {
    message("no ECOR strains in the data - skipping the ECOR metadata/phylogroup join")
    return(tbl)
  }
  if (is.null(metadata_file) || !file.exists(metadata_file)) stop("ECOR strains present but metadata file is missing")
  meta <- read.delim(metadata_file, stringsAsFactors = FALSE) %>%
    mutate(accession_clean = str_remove(Messerer_etalGenBank_accessionno, "[a-z]+$"))
  ecor_hosts <- tibble::tribble(
    ~ECORstrain, ~host,
    1,"human", 2,"human", 3,"dog", 4,"human", 5,"human", 6,"human", 7,"orangutan", 8,"human",
    9,"human", 10,"human", 11,"human", 12,"human", 13,"human", 14,"human", 15,"human",
    16,"leopard", 17,"pig", 18,"ape", 19,"ape", 20,"steer", 21,"steer", 22,"steer",
    23,"elephant", 24,"human", 25,"dog", 26,"human", 27,"giraffe", 28,"human", 29,"k-rat",
    30,"bison", 31,"leopard", 32,"giraffe", 33,"sheep", 34,"dog", 35,"human", 36,"human",
    37,"marmoset", 38,"human", 39,"human", 40,"human", 41,"human", 42,"human", 43,"human",
    44,"cougar", 45,"pig", 46,"ape", 47,"sheep", 48,"human", 49,"human", 50,"human",
    51,"human", 52,"orangutan", 53,"human", 54,"human", 55,"human", 56,"human", 57,"gorilla",
    58,"lion", 59,"human", 60,"human", 61,"human", 62,"human", 63,"human", 64,"human",
    65,"ape", 66,"ape", 67,"goat", 68,"giraffe", 69,"ape", 70,"gorilla", 71,"human", 72,"human"
  ) %>% mutate(ECORstrain = as.integer(ECORstrain))
  stopifnot(nrow(ecor_hosts) == 72, all(ecor_hosts$ECORstrain %in% 1:72))
  meta <- left_join(meta, ecor_hosts, by = "ECORstrain")
  if (!is.null(phylogroup_file) && file.exists(phylogroup_file)) {
    phy <- read.delim(phylogroup_file, header = FALSE, stringsAsFactors = FALSE)
    colnames(phy) <- c("accession_clean", "phylotype")
    meta <- left_join(meta, phy, by = "accession_clean")
  }
  meta$strain <- paste0("ECOR-", sprintf("%02d", meta$ECORstrain))
  left_join(tbl, meta, by = setNames("strain", strain_col))
}

# Figure size from the content (added 2026-10-08; long captions were clipped at the bottom / right).
# fig_width: 9 in minimum, ~1 in per motif so a one-tile facet keeps its strip label.
# caption_chars: characters per caption line that fit the figure width (caption spans the whole figure).
# fit_height: ggplot's own layout, measured on the same kind of device save_png() draws on: every row
#   that is not the panel (titles, rotated axis labels, strips, legend, caption) + panel_in for the tiles.
fig_width <- function(n_motifs) max(9, 2.8 + 1.05 * n_motifs)
caption_chars <- function(width_in, caption_pt, em = 0.62) floor((width_in - 0.4) * 72 / (em * caption_pt))
open_device <- function(file, width, height, dpi) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(file, width = width, height = height, units = "in", res = dpi, background = "white")
  } else {
    type <- if (isTRUE(capabilities("cairo"))) "cairo" else "Xlib"
    grDevices::png(file, width = width, height = height, units = "in", res = dpi, type = type, bg = "white")
  }
}
fit_height <- function(plot, width, panel_in = 1, pad_in = 0.25) {
  tmp <- tempfile(fileext = ".png")
  open_device(tmp, width, 20, 72)
  on.exit({ grDevices::dev.off(); unlink(tmp) }, add = TRUE)
  g <- ggplot2::ggplotGrob(plot)
  fixed <- sum(grid::convertHeight(g$heights, "in", valueOnly = TRUE))  # the panel row is null -> 0
  fixed + panel_in + pad_in
}

# PNG writer: ragg if available, else cairo, else Xlib
save_png <- function(plot, file, width, height, dpi = 300) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(file, width = width, height = height, units = "in", res = dpi, background = "white")
  } else {
    type <- if (isTRUE(capabilities("cairo"))) "cairo" else "Xlib"
    grDevices::png(file, width = width, height = height, units = "in", res = dpi, type = type, bg = "white")
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot)
  message("wrote ", file)
}
