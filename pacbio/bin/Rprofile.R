# Loaded by bin/Rscript (R_PROFILE_USER). The PADLOC container forces LC_ALL=C.UTF-8, where R sorts with ICU
# ("MM-obs" < "MM-REBASE"); byte order is what the cluster's R gave and what crosscheck_plotted_motifs.py assumes.
if (isTRUE(capabilities("ICU"))) invisible(icuSetCollate(locale = "ASCII"))
