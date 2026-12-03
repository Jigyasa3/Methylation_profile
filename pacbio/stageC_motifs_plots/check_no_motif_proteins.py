#!/usr/bin/env python3
"""Sanity check: for every motif-informative protein, say WHY it did or did not get a REBASE motif.

A protein can end up with no motif for four very different reasons, and they need different responses:

  motif_assigned                  a motif was assigned - nothing to do
  no_rebase_hit                   BLASTP returned nothing at all -> the protein is unlike anything in
                                  REBASE; check the gene call
  all_hits_below_filter           REBASE homologs exist but none passes identity/coverage -> only distant
                                  relatives; consider whether the thresholds are right for this genome
  homologs_carry_no_motif         good REBASE homologs, but every one has an EMPTY motif field. This is
                                  the enzyme's biology, not a gap: e.g. McrBC needs two R^mC half-sites
                                  40-3000 bp apart and Mrr has no defined context, so REBASE records no
                                  recognition sequence. Contrast McrA, whose homologs do carry YCGR.
  motif_only_below_filter         motif-bearing homologs exist but all failed the filter -> the motif was
                                  dropped by the thresholds, NOT by REBASE. Worth a look.

Only the last two can be confused with each other by eye, and only `motif_only_below_filter` ever
indicates the pipeline threw away real information.

Also flags proteins whose hit count equals --max-target-seqs: BLAST truncated the list, so their motif
set may be incomplete.

Usage:
  check_no_motif_proteins.py --hits <prefix>_rebase_blastp_hits.tsv \
      --per-protein <prefix>_defensefinder_padloc_rebase_motifs_per_protein.csv \
      --out <prefix>_no_motif_diagnosis.tsv [--max-target-seqs 500]
"""
import argparse

import pandas as pd


def val(x):
    """Empty string for a blank or a literal 'NA' (write.csv writes missing values as the text NA,
    and these files are read with na_filter=False so motif strings are never mangled)."""
    s = str(x).strip()
    return "" if s in ("", "NA", "nan", "<NA>") else s


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--hits", required=True)
    p.add_argument("--per-protein", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--max-target-seqs", type=int, default=500)
    a = p.parse_args()

    hits = pd.read_csv(a.hits, sep="\t", na_filter=False)
    per = pd.read_csv(a.per_protein, na_filter=False)
    # step 3 writes "<id>|<tool>" only where the two gene callers disagreed on the sequence
    hits["protein_id"] = hits.qseqid.str.replace(r"\|.*$", "", regex=True)
    passing = hits[hits.passes_filter.astype(str).str.lower() == "true"]

    rows = []
    for _, r in per.iterrows():
        g = r.protein_id
        s, ps = hits[hits.protein_id == g], passing[passing.protein_id == g]
        with_motif_any, with_motif_pass = (s.rebase_motif != "").sum(), (ps.rebase_motif != "").sum()

        if int(r.n_distinct_motifs) > 0:
            diag = "motif_assigned"
        elif len(s) == 0:
            diag = "no_rebase_hit"
        elif len(ps) == 0:
            diag = "all_hits_below_filter"
        elif with_motif_any == 0:
            diag = "homologs_carry_no_motif"
        elif with_motif_pass == 0:
            diag = "motif_only_below_filter"
        else:                                     # motif-bearing hits passed but no motif was recorded
            diag = "UNEXPECTED_check_pipeline"

        rows.append({
            "protein_id": g,
            "found_by": val(r.get("found_by", "")),
            "system": val(r.get("padloc_system", "")) or val(r.get("df_subtype", "")),
            "gene": val(r.get("padloc_protein", "")) or val(r.get("df_gene_name", "")),
            "category": r.category,
            "assignment": r.assignment,
            "n_hits_total": len(s),
            "n_hits_passing": len(ps),
            "max_pident": round(ps.pident.max(), 1) if len(ps) else (round(s.pident.max(), 1) if len(s) else ""),
            "n_passing_with_motif": int(with_motif_pass),
            "n_any_with_motif": int(with_motif_any),
            "hit_cap_reached": len(s) >= a.max_target_seqs,
            "top_rebase_descriptions": "; ".join(
                f"{d} (n={n})" for d, n in ps.rebase_description.value_counts().head(3).items()) or
                "; ".join(f"{d} (n={n})" for d, n in s.rebase_description.value_counts().head(3).items()),
            "diagnosis": diag,
        })

    out = pd.DataFrame(rows).sort_values(
        ["diagnosis", "protein_id"], key=lambda c: c if c.name != "protein_id"
        else c.str.rsplit("_", n=1).str[-1].astype(int))
    out.to_csv(a.out, sep="\t", index=False)

    with pd.option_context("display.width", 250, "display.max_colwidth", 46):
        print(out[["protein_id", "found_by", "system", "gene", "category", "n_hits_total",
                   "n_hits_passing", "max_pident", "n_passing_with_motif", "n_any_with_motif",
                   "hit_cap_reached", "diagnosis"]].to_string(index=False))
    print("\ndiagnosis counts:", out.diagnosis.value_counts().to_dict())
    capped = out[out.hit_cap_reached].protein_id.tolist()
    if capped:
        print(f"hit cap ({a.max_target_seqs}) reached for {len(capped)} protein(s); their motif lists "
              f"may be incomplete: {', '.join(capped)}")
    for bad in ("motif_only_below_filter", "UNEXPECTED_check_pipeline"):
        n = (out.diagnosis == bad).sum()
        if n:
            print(f"WARNING: {n} protein(s) with diagnosis '{bad}' - "
                  f"{', '.join(out.loc[out.diagnosis == bad, 'protein_id'])}")
    print("\nwrote", a.out)


if __name__ == "__main__":
    main()
