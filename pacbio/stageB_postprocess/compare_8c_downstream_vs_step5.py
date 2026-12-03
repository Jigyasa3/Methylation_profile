#!/usr/bin/env python3
"""Step 8c downstream comparison: steps 8, 12, 13 run on the step-5 call_methylation output vs on the step-8c one.
Standard library only. Motifs are matched on the motif or its reverse complement (same methylation type).

Sections of the output TSV (column 1 = section):
  observed_motif   every observed MicrobeMod motif (step 8 *_motifs_with_RM_genes.tsv): status shared / new_only /
                   old_only, Methylated_sites and matched R-M genes in each run
  rm_gene          every R-M gene (step 8 *_RM_genes_with_observed_motifs.tsv) whose status or observed motif changed
  plotted_motif    every motif on the by-source heatmap (step 12): sources in each run, status
  crosscheck       step 13 verdicts side by side (problems, plotted vs sources, unassigned motifs)
  summary          counts

Usage: compare_8c_downstream_vs_step5.py --old-mwg --new-mwg --old-obs --new-obs --old-plotted --new-plotted
                                         --old-crosscheck --new-crosscheck --out report.tsv
"""
import argparse
import csv
import sys
from collections import Counter

COMP = dict(zip("ACGTRYWSKMBDHVN", "TGCAYRWSMKVHDBN"))
NO_MOTIF = "No Motif Assigned"


def canon(m):
    if m == NO_MOTIF:
        return m
    rc = "".join(COMP.get(c, "N") for c in reversed(m))
    return min(m, rc)


def read(path, delim):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter=delim))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("mwg", "obs", "plotted", "crosscheck"):
        ap.add_argument(f"--old-{k}", required=True)
        ap.add_argument(f"--new-{k}", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows, summary = [], Counter()
    add = lambda *c: rows.append(["" if x is None else str(x) for x in c])
    add("section", "item", "modification", "step5", "step8c", "status", "detail")

    # observed motifs and the R-M genes they matched (step 8)
    idx = lambda rs: {(r["Methylation_type"], canon(r["Motif"])): r for r in rs}
    mo, mn = idx(read(a.old_mwg, "\t")), idx(read(a.new_mwg, "\t"))
    for key in sorted(set(mo) | set(mn)):
        o, n = mo.get(key), mn.get(key)
        st = "shared" if o and n else "new_only" if n else "old_only"
        genes = lambda r: (r.get("matched_genes") or "-") if r else ""
        motif = (n or o)["Motif"]
        if key[1] != NO_MOTIF:
            summary[f"observed motifs {st} ({key[0]})"] += 1
            if n and int(n.get("n_matched_genes") or 0) > 0:
                summary["observed motifs matched to an R-M gene in step8c"] += 1
            if o and int(o.get("n_matched_genes") or 0) > 0:
                summary["observed motifs matched to an R-M gene in step5"] += 1
        add("observed_motif", motif, key[0], o["Methylated_sites"] if o else "", n["Methylated_sites"] if n else "", st,
            f"genes step5: {genes(o)} | step8c: {genes(n)} | {(n or o).get('match_kind', '')}")

    # R-M genes whose observed-motif status changed (step 8)
    go = {r["Gene"]: r for r in read(a.old_obs, "\t")}
    gn = {r["Gene"]: r for r in read(a.new_obs, "\t")}
    for g in sorted(set(go) | set(gn)):
        o, n = go.get(g), gn.get(g)
        so, sn = (o or {}).get("status", ""), (n or {}).get("status", "")
        mo_, mn_ = (o or {}).get("observed_motifs", ""), (n or {}).get("observed_motifs", "")
        if (so, mo_) != (sn, mn_):
            summary["R-M genes with a changed status"] += 1
            add("rm_gene", g, (n or o).get("methylation_type_used", ""), f"{so} [{mo_}]", f"{sn} [{mn_}]", "changed",
                f"{(n or o).get('System Type', '')} {(n or o).get('Gene type', '')}; homolog motif "
                f"{(n or o).get('Homolog motif', '')}")

    # plotted motifs (step 12)
    po = {r["motif"]: r for r in read(a.old_plotted, ",")}
    pn = {r["motif"]: r for r in read(a.new_plotted, ",")}
    for m in sorted(set(po) | set(pn)):
        o, n = po.get(m), pn.get(m)
        st = "shared" if o and n else "new_only" if n else "old_only"
        if o and n and o["sources"] != n["sources"]:
            st = "sources_changed"
        summary[f"plotted motifs {st}"] += 1
        add("plotted_motif", (n or o)["motif_label"], "", o["sources"] if o else "", n["sources"] if n else "", st,
            f"genes {(n or o)['genes']}")

    # crosscheck verdicts (step 13)
    co = {(r["section"], r["item"]): r for r in read(a.old_crosscheck, "\t")}
    cn = {(r["section"], r["item"]): r for r in read(a.new_crosscheck, "\t")}
    for key in [k for k in co if k[0] in ("source_inventory", "plotted_vs_sources", "colour_check")] + \
               [k for k in cn if k[0] in ("source_inventory", "plotted_vs_sources", "colour_check") and k not in co]:
        o, n = co.get(key), cn.get(key)
        add("crosscheck", f"{key[0]}: {key[1]}", "", o["n"] if o else "", n["n"] if n else "",
            "same" if o and n and o["n"] == n["n"] else "changed", (n or o)["detail"])
    un_o = sum(1 for k in co if k[0] == "unassigned")
    un_n = sum(1 for k in cn if k[0] == "unassigned")
    add("crosscheck", "unassigned observed motifs (no R-M gene)", "", un_o, un_n, "same" if un_o == un_n else "changed", "")
    prob_n = cn.get(("colour_check", "motifs with a problem"), {}).get("n", "?")

    for k, v in sorted(summary.items()):
        add("summary", k, "", "", v, "", "")
    add("summary", "step 13 problems in step8c", "", co.get(("colour_check", "motifs with a problem"), {}).get("n", "?"),
        prob_n, "", "0 = plot matches its inputs")

    with open(a.out, "w", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)
    for r in rows:
        print("\t".join(r))
    return 0


if __name__ == "__main__":
    sys.exit(main())
