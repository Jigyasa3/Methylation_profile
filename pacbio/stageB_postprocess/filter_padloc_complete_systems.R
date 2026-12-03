# Filter a PADLOC output CSV to complete defense systems; keep CRISPR-Cas only when a cas operon
# and a CRISPR array are close together on the same contig.
# Fixed version of the lab script (2026-10-08). Changes vs the original:
#   1. straight quotes in write.csv (curly quotes were a syntax error); libraries loaded
#   2. CRISPR/Cas rows are kept by the specific associated array / cas operon, not by contig
#      (original kept every row on the contig and rbind-ed it with the non-CRISPR rows -> duplicates)
#   3. a cas operon (seqid + system.number) is kept whole if any of its genes is near an array
#      (original kept only the individual cas genes within max_gene_distance, as its comment intended)
#   4. accession_master: digits are zeroed only for WGS accessions (e.g. JAAXYZ010000012 -> JAAXYZ000000000);
#      complete-genome accessions keep their number (original turned every NC_/CP_ id into NC_000000/CP000000)
#   5. write.csv(row.names = FALSE) (original added an unnamed row-number column)
# Unchanged by design: a cas system with no CRISPR array within max_gene_distance is dropped.
# Usage: Rscript filter_padloc_complete_systems.R <padloc.csv> <output.csv> [max_gene_distance=5]
suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: filter_padloc_complete_systems.R <padloc.csv> <output.csv> [max_gene_distance]")
in_file  <- args[1]
out_file <- args[2]
max_gene_distance <- if (length(args) >= 3) as.numeric(args[3]) else 5

padloc <- read.csv(in_file, stringsAsFactors = FALSE)

# filter1 - get complete systems only (also drops repeated header rows from concatenated files)
padloc <- padloc %>% filter(system != "system")

padloc <- padloc %>%
  mutate(
    completeness = case_when(
      str_detect(system, regex("_other$|_partial|incomplete|_degraded|adaptation",
                               ignore_case = TRUE)) ~ "incomplete",
      TRUE ~ "complete"
    ),
    relative.position = as.numeric(relative.position)
  )

wgs_master <- function(seqid) {
  acc <- sub("\\.\\d+$", "", seqid)
  ifelse(str_detect(acc, "^[A-Z]{4,6}\\d{8,}$"), gsub("\\d", "0", acc), acc)
}

padloc_complete <- padloc %>% filter(completeness == "complete")
padloc_complete$accession_master <- wgs_master(padloc_complete$seqid)
cat("rows:", nrow(padloc), "| complete:", nrow(padloc_complete),
    "| genomes (accession_master):", length(unique(padloc_complete$accession_master)), "\n")

# Get complete CRISPR-Cas systems only
cas_pattern    <- "^cas_type_"
crispr_pattern <- "^CRISPR_array$"

crispr_rows <- padloc_complete |> filter(str_detect(system, crispr_pattern))
cas_rows    <- padloc_complete |> filter(str_detect(system, cas_pattern))

# every (CRISPR array, cas gene) pair on the same contig within max_gene_distance genes
associated <- crispr_rows |>
  select(seqid, crispr_pos = relative.position, crispr_target = target.name) |>
  inner_join(
    cas_rows |> select(seqid, cas_pos = relative.position, system.number),
    by = "seqid",
    relationship = "many-to-many"
  ) |>
  mutate(gene_distance = abs(crispr_pos - cas_pos)) |>
  filter(gene_distance <= max_gene_distance)

# keep the specific arrays, and whole cas operons, that are associated
padloc_complete_crispr <- bind_rows(
  crispr_rows |> semi_join(associated, by = c("seqid", "relative.position" = "crispr_pos",
                                             "target.name" = "crispr_target")),
  cas_rows    |> semi_join(associated, by = c("seqid", "system.number"))
)
cat("CRISPR arrays:", nrow(crispr_rows), "| cas genes:", nrow(cas_rows),
    "| kept CRISPR/cas rows:", nrow(padloc_complete_crispr),
    "| dropped cas genes (no array within", max_gene_distance, "genes):",
    nrow(cas_rows) - sum(str_detect(padloc_complete_crispr$system, cas_pattern)), "\n")

padloc_complete_noncrispr <- padloc_complete |> filter(!str_detect(system, "^(CRISPR_array|cas_type_)"))
padloc_complete2 <- bind_rows(padloc_complete_noncrispr, padloc_complete_crispr)
stopifnot(!anyDuplicated(padloc_complete2))

cat("output rows:", nrow(padloc_complete2),
    "| systems:", nrow(distinct(padloc_complete2, seqid, system.number)),
    "| genomes:", length(unique(padloc_complete2$accession_master)), "\n")
write.csv(padloc_complete2, file = out_file, row.names = FALSE)
cat("wrote", out_file, "\n")
