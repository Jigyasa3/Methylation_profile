#!/usr/bin/env python3
"""Cross-check the motifs drawn in the MG1655 heatmaps against the files they came from.

Checks, per source file, which motifs it contains; compares that union with the plotted data; and
reports anything in the MicrobeMod methylation output that carries no R-M gene annotation:
  * an observed motif with n_matched_genes == 0 (a motif with no gene - "unassigned")
  * "No Motif Assigned" rows (methylated sites with no motif sequence at all)

Motifs are compared with N-runs expanded (AACN6GTGC == AACNNNNNNGTGC) and the "(6mA)"/"(5mC)"
suffix stripped, the same normalisation the plot scripts use.

Output: one TSV with a `section` column (source_inventory / plotted_vs_sources / unassigned / note).
"""
import argparse
import re

import pandas as pd


def expand_n(s):
    if pd.isna(s):
        return ""
    return re.sub(r"N(\d+)", lambda m: "N" * int(m.group(1)), str(s).strip())


def cells(v):
    if pd.isna(v):
        return []
    out = []
    for part in re.split(r"[;,]", str(v)):
        part = re.sub(r"\s*\([^)]*\)\s*$", "", part.strip())
        if part and part.upper() not in ("NA", "NONE", "NO MOTIF ASSIGNED"):
            out.append(expand_n(part))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--observed", required=True, help="*_MicrobeMod_RM_genes_with_observed_motifs.tsv")
    p.add_argument("--mm-rm-genes", required=True, help="*.rm.genes.tsv")
    p.add_argument("--padloc", required=True, help="*_padloc_rebase_motifs_per_protein.csv")
    p.add_argument("--motifs-with-genes", required=True, help="*_MicrobeMod_motifs_with_RM_genes.tsv")
    p.add_argument("--plotted", required=True, help="*_motif_by_source_plotted_data.csv")
    p.add_argument("--out", required=True)
    a = p.parse_args()

    obs = pd.read_csv(a.observed, sep="\t")
    mm = pd.read_csv(a.mm_rm_genes, sep="\t")
    pad = pd.read_csv(a.padloc)
    mwg = pd.read_csv(a.motifs_with_genes, sep="\t")
    plotted = pd.read_csv(a.plotted)

    src = {
        "MM-obs": sorted({m for v in obs["observed_motifs"] for m in cells(v)}),
        "MM-REBASE": sorted({m for v in mm["Homolog motif"] for m in cells(v)}),
        "PADLOC (best hit)": sorted({cells(v)[0] for v in pad["assignment"] if cells(v)}),
    }
    padloc_all = sorted({m for v in pad["assignment"] for m in cells(v)})
    padloc_alt = [m for m in padloc_all if m not in src["PADLOC (best hit)"]]

    rows = []
    for name, motifs in src.items():
        rows.append({"section": "source_inventory", "item": name, "n": len(motifs),
                     "detail": "; ".join(motifs)})
    rows.append({"section": "source_inventory", "item": "PADLOC ('check' alternatives, excluded by default)",
                 "n": len(padloc_alt), "detail": "; ".join(padloc_alt)})

    plotted_set = {expand_n(m) for m in plotted["motif"]}
    union = set().union(*src.values())
    rows += [
        {"section": "plotted_vs_sources", "item": "plotted", "n": len(plotted_set),
         "detail": "; ".join(sorted(plotted_set))},
        {"section": "plotted_vs_sources", "item": "union of the three sources", "n": len(union),
         "detail": "; ".join(sorted(union))},
        {"section": "plotted_vs_sources", "item": "in sources but NOT plotted", "n": len(union - plotted_set),
         "detail": "; ".join(sorted(union - plotted_set)) or "none"},
        {"section": "plotted_vs_sources", "item": "plotted but NOT in sources", "n": len(plotted_set - union),
         "detail": "; ".join(sorted(plotted_set - union)) or "none"},
    ]

    # motifs observed in the methylation data that matched no R-M gene
    mwg["motif_norm"] = mwg["Motif"].map(expand_n)
    assigned_types = mwg.loc[mwg["n_matched_genes"] > 0].groupby("motif_norm")["Methylation_type"].apply(list)
    for _, r in mwg[mwg["n_matched_genes"] == 0].iterrows():
        other = assigned_types.get(r.motif_norm, [])
        why = (f"same motif is assigned as {'/'.join(other)} - likely {'/'.join(other)}/"
               f"{r.Methylation_type} crosstalk; plotted once, as {'/'.join(other)}"
               if other else "no R-M gene for this motif in this genome")
        rows.append({"section": "unassigned", "item": f"{r.Motif} ({r.Methylation_type})",
                     "n": int(r.Methylated_sites), "detail": f"n_matched_genes=0; {why}"})

    # --- per-motif check: source set (which drives the tile colour), gene count, colour ---
    # recompute each motif's supporting sources and genes straight from the input files
    gene_cols = {"MM-obs": (obs, "Gene", "observed_motifs"),
                 "MM-REBASE": (mm, "Gene", "Homolog motif"),
                 "PAD+DF": (pad, "protein_id", "assignment")}
    support, motif_genes = {}, {}
    for src, (df, gcol, mcol) in gene_cols.items():
        for _, row in df.iterrows():
            ms = cells(row[mcol])
            if src == "PAD+DF":
                ms = ms[:1]          # best hit only, as the plot scripts do
            for m in ms:
                support.setdefault(m, set()).add(src)
                motif_genes.setdefault(m, set()).add(row[gcol])

    plotted = plotted.copy()
    plotted["motif_norm"] = plotted["motif"].map(expand_n)
    has_color = "fill_color" in plotted.columns
    color_of, problems = {}, 0
    for _, r in plotted.iterrows():
        m = r.motif_norm
        # R's sort() and Python's sorted() agree on these ASCII labels
        expected = " + ".join(sorted(support.get(m, set())))
        exp_genes = len(motif_genes.get(m, set()))
        issues = []
        if r["sources"] != expected:
            issues.append(f"sources plotted '{r['sources']}' != recomputed '{expected}'")
        if int(r["n_sources"]) != len(support.get(m, set())):
            issues.append(f"n_sources {r['n_sources']} != {len(support.get(m, set()))}")
        if int(r["n_genes"]) != exp_genes:
            issues.append(f"n_genes {r['n_genes']} != {exp_genes}")
        if has_color:
            col = r["fill_color"]
            if r["sources"] in color_of and color_of[r["sources"]] != col:
                issues.append(f"combination '{r['sources']}' drawn in two colours")
            color_of.setdefault(r["sources"], col)
        problems += bool(issues)
        rows.append({"section": "motif_check", "item": r["motif_label"],
                     "n": int(r["n_genes"]),
                     "detail": (f"sources={r['sources']}"
                                + (f"; colour={r['fill_color']}" if has_color else "")
                                + f"; genes={', '.join(sorted(motif_genes.get(m, set())))}"
                                + ("; OK" if not issues else "; " + "; ".join(issues)))})

    # every distinct combination must have its own colour, and no colour may be reused
    if has_color:
        dupes = {c for c in color_of.values() if list(color_of.values()).count(c) > 1}
        rows.append({"section": "colour_check", "item": "combination -> colour is one-to-one",
                     "n": len(color_of),
                     "detail": ("; ".join(f"{k} = {v}" for k, v in color_of.items())
                                + ("" if not dupes else f" | REUSED COLOURS: {sorted(dupes)}"))})
    rows.append({"section": "colour_check", "item": "motifs with a problem", "n": problems,
                 "detail": "0 means every plotted motif's sources, gene count and colour match the input files"})

    rows.append({"section": "note", "item": "duplicate-motif rule",
                 "n": pd.NA,
                 "detail": "when one motif is observed with more than one methylation type, the 5mC entry is "
                           "kept and the other dropped; a motif seen only as 6mA is kept as 6mA"})
    rows.append({"section": "note", "item": "genes with no motif",
                 "n": int(mm["Homolog motif"].isna().sum()),
                 "detail": "; ".join(mm.loc[mm["Homolog motif"].isna(), "Gene"])})

    out = pd.DataFrame(rows)
    out.to_csv(a.out, sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 95):
        print(out.to_string(index=False))
    print("\nwrote", a.out)


if __name__ == "__main__":
    main()
