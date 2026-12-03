# Test for filter_padloc_complete_systems.R: the MG1655 PADLOC run has no CRISPR arrays, so this adds
# one synthetic CRISPR_array row at relative.position 2701 next to the cas_type_I-E operon (_2706-_2713).
# Only cas2e (_2706) is within 5 genes; the fixed script must keep the whole 8-gene operon + the array,
# keep every non-CRISPR row exactly once, and drop nothing else.
# Usage: Rscript test_filter_padloc_complete_systems.R <filter script> <padloc.csv> <tmpdir>
suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(trailingOnly = TRUE)
script <- args[1]; real <- args[2]; tmp <- args[3]

p <- read.csv(real, stringsAsFactors = FALSE)
arr <- p[1, ]
arr[] <- NA
arr$system.number <- 99; arr$seqid <- "NC_000913.3"; arr$system <- "CRISPR_array"
arr$target.name <- "NC_000913.3_crispr_test"; arr$protein.name <- "CRISPR_array"
arr$relative.position <- 2701
test_in <- file.path(tmp, "test_padloc_with_crispr.csv")
write.csv(rbind(p, arr), test_in, row.names = FALSE)

test_out <- file.path(tmp, "test_out.csv")
stopifnot(system2("Rscript", c(script, test_in, test_out)) == 0)
o <- read.csv(test_out, stringsAsFactors = FALSE)

check <- function(name, ok) { cat(if (ok) "PASS" else "FAIL", name, "\n"); ok }
ok <- c(
  check("no duplicate rows",                  !anyDuplicated(o)),
  check("all 8 cas I-E genes kept",            sum(o$system == "cas_type_I-E") == 8),
  check("CRISPR array kept",                   sum(o$system == "CRISPR_array") == 1),
  check("every non-CRISPR row kept once",      sum(!grepl("^(CRISPR_array|cas_type_)", o$system)) ==
                                                 sum(!grepl("^(CRISPR_array|cas_type_)", p$system))),
  check("total rows = input + 1 array",        nrow(o) == nrow(p) + 1),
  check("no row-number column",                !any(c("X", "") %in% names(o))),
  check("accession_master = NC_000913",        all(o$accession_master == "NC_000913"))
)
if (!all(ok)) quit(status = 1)
cat("ALL TESTS PASSED\n")
