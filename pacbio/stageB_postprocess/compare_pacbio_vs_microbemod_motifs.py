#!/usr/bin/env python3
"""PacBio only (local addition): one table comparing every motif found or predicted for the genome by
  PB-100   SMRT Link pbmotifmaker, Qmod >= 100 (PacBio default)      (pbmotifs_with_RM_genes.py output)
  PB-13    SMRT Link pbmotifmaker, Qmod >= 13 (p < 0.05)            (pbmotifs_with_RM_genes.py output)
  MM-obs   MicrobeMod call_methylation (6mA from the jasmine MM/ML tags)   (step 8 *_motifs_with_RM_genes.tsv)
  MM-REBASE  MicrobeMod annotate_rm homolog motifs                  (*.rm.genes.tsv)
  PAD+DF   PADLOC + DefenseFinder vs REBASE, best motif per protein (step 10 per-protein csv)

Motifs are the same when identical or reverse complements (N-runs expanded). `iupac_compatible_with` lists the
other motifs of the table that are IUPAC-compatible on either strand (e.g. a degenerate PB-13 motif covering a
specific REBASE one), without merging them.
Output: TSV, one row per motif; `found_by` = the sources, `verdict` a short reading of the evidence.
"""
import argparse
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from combine_MicrobeMod_motifs_with_RM_genes import compatible, read_tsv, revcomp  # noqa: E402


def expand_n(s):
    return re.sub(r"N(\d+)", lambda m: "N" * int(m.group(1)), s.strip().upper())


def cells(v):
    out = []
    for part in re.split(r"[;,]", v or ""):
        part = re.sub(r"\s*\([^)]*\)\s*$", "", part.strip())
        if part and part.upper() not in ("NA", "NONE", "NO MOTIF ASSIGNED"):
            out.append(expand_n(part))
    return out


def key(m):
    return min(m, revcomp(m))   # strand-independent identity


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pb100", required=True)
    ap.add_argument("--pb13", required=True)
    ap.add_argument("--mm-motifs", required=True, help="step 8 *_MicrobeMod_motifs_with_RM_genes.tsv")
    ap.add_argument("--mm-rm-genes", required=True)
    ap.add_argument("--per-protein", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    rows = {}   # key -> record

    def rec(m):
        return rows.setdefault(key(m), {"motif": m, "found_by": [], "details": {}, "genes": set()})

    for src, path in (("PB-100", a.pb100), ("PB-13", a.pb13)):
        for r in read_tsv(path):
            x = rec(expand_n(r["Motif"]))
            x["found_by"].append(src)
            x["details"][src] = (f"{r['Methylation_type']}; fraction {r['fraction']}; "
                                 f"{r['nDetected']} of {r['nGenome']} sites; meanScore {r['meanScore']}")
            x["genes"].update(g for g in r["matched_genes"].split("; ") if g)
    for r in read_tsv(a.mm_motifs):
        if r["Motif"] == "No Motif Assigned":
            continue
        x = rec(expand_n(r["Motif"]))
        x["found_by"].append("MM-obs")
        x["details"]["MM-obs"] = (f"{r['Methylation_type']}; {r['Methylated_sites']} of {r['Genome_sites']} "
                                  f"sites; coverage {r.get('Methylation_coverage', '')}")
        x["genes"].update(g for g in r["matched_genes"].split("; ") if g)
    for r in read_tsv(a.mm_rm_genes):
        for m in cells(r["Homolog motif"]):
            x = rec(m)
            if "MM-REBASE" not in x["found_by"]:
                x["found_by"].append("MM-REBASE")
            x["details"].setdefault("MM-REBASE", [])
            x["details"]["MM-REBASE"].append(f"{r['Gene']} ({r['System Type']}, {r['REBASE homolog']})")
            x["genes"].add(r["Gene"])
    with open(a.per_protein, newline="") as f:
        for r in csv.DictReader(f):
            ms = cells(r.get("assignment", ""))
            if not ms:
                continue
            x = rec(ms[0])   # best hit only, as the plots
            if "PAD+DF" not in x["found_by"]:
                x["found_by"].append("PAD+DF")
            x["details"].setdefault("PAD+DF", [])
            x["details"]["PAD+DF"].append(f"{r['protein_id']} ({r.get('found_by', '')}, {r.get('category', '')})")
            x["genes"].add(r["protein_id"])

    order = ["PB-100", "PB-13", "MM-obs", "MM-REBASE", "PAD+DF"]
    out = []
    for k, x in sorted(rows.items(), key=lambda kv: (-len(kv[1]["found_by"]), kv[1]["motif"])):
        fb = set(x["found_by"])
        observed = fb & {"PB-100", "PB-13", "MM-obs"}
        predicted = fb & {"MM-REBASE", "PAD+DF"}
        if "PB-100" in fb and "MM-obs" in fb:
            verdict = "observed by both methods" + (" and predicted from R-M genes" if predicted else "; no R-M gene")
        elif observed and predicted:
            verdict = f"observed ({', '.join(s for s in order if s in observed)}) and predicted from R-M genes"
        elif fb == {"PB-13"}:
            verdict = "only at p<0.05 motif finding; no gene, not seen by MicrobeMod - likely noise"
        elif observed:
            verdict = f"observed only ({', '.join(s for s in order if s in observed)}); no R-M gene predicts it"
        else:
            verdict = "predicted from R-M genes, not observed (inactive gene, different motif, or below thresholds)"
        compat = sorted(y["motif"] for kk, y in rows.items() if kk != k and compatible(x["motif"], y["motif"])
                        or kk != k and compatible(x["motif"], revcomp(y["motif"])))
        row = {"motif": x["motif"], "found_by": " + ".join(s for s in order if s in fb), "n_sources": len(fb),
               "verdict": verdict, "genes": "; ".join(sorted(x["genes"])),
               "iupac_compatible_with": "; ".join(compat)}
        for s in order:
            d = x["details"].get(s, "")
            row[s] = "; ".join(d) if isinstance(d, list) else d
        out.append(row)

    cols = ["motif", "found_by", "n_sources", "verdict", "genes", "iupac_compatible_with"] + order
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    for r in out:
        print(f"{r['motif']:20} {r['found_by']:40} {r['verdict']}")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
