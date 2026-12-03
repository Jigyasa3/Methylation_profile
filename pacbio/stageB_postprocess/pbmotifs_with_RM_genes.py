#!/usr/bin/env python3
"""PacBio only (local addition): link SMRT Link pbmotifmaker motifs (HiFi kinetics) to MicrobeMod R-M genes,
the same way step 8 links MicrobeMod's observed motifs, so they can be plotted as the PB-obs source.

Usage:
  python pbmotifs_with_RM_genes.py --motifs P.motifs_score100.csv --rm-genes X.rm.genes.tsv \
      --outdir OUT --prefix NAME_PBkinetics [--min-fraction 0]

Matching rules are step 8's (imported from combine_MicrobeMod_motifs_with_RM_genes.py): same length and
IUPAC-compatible on either strand; methylation type must agree (m6A<->6mA, m4C<->4mC); RM_Type_IV genes are
never matched. A 'modified_base' motif (kinetic signal not classified as m6A/m4C) has no type, so it matches
on motif alone and is marked "motif methylation type unknown".

pbmotifmaker reports the two strands of a non-palindromic motif as two rows (motifString / partnerMotifString).
They are one recognition site, so they are collapsed to one row here: the orientation written like the matched
gene's REBASE homolog motif if there is one, else the first reported. Both strands' fractions are kept.

Outputs (same columns as step 8 where they overlap, so the plot scripts read them unchanged):
  <prefix>_motifs_with_RM_genes.tsv              one row per motif (pair)
  <prefix>_RM_genes_with_observed_motifs.tsv     one row per MicrobeMod R-M gene, observed_motifs column
"""
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from combine_MicrobeMod_motifs_with_RM_genes import (  # noqa: E402
    gene_methylation_types, motif_match, read_tsv, revcomp, write_tsv)

PB_TYPE = {"m6A": "6mA", "m4C": "4mC", "modified_base": ""}


def read_pb_motifs(path, min_fraction):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    return [r for r in rows if float(r["fraction"]) >= min_fraction]


def pair_up(rows):
    """Collapse partner rows (the two strands of one non-palindromic motif) into one group."""
    by_motif = {r["motifString"]: r for r in rows}
    seen, groups = set(), []
    for r in rows:
        m = r["motifString"]
        if m in seen:
            continue
        partner = r.get("partnerMotifString", "") or ""
        grp = [r] + ([by_motif[partner]] if partner and partner in by_motif and partner != m else [])
        seen.update(x["motifString"] for x in grp)
        groups.append(grp)
    return groups


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--motifs", required=True, help="pbmotifmaker find output CSV")
    ap.add_argument("--rm-genes", required=True, help="MicrobeMod annotate_rm *.rm.genes.tsv")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--min-fraction", type=float, default=0.0,
                    help="ignore motifs methylated at fewer than this fraction of genome sites [0 = keep all]")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    rm = read_tsv(a.rm_genes)
    gtypes = gene_methylation_types(rm)
    combined = []
    for grp in pair_up(read_pb_motifs(a.motifs, a.min_fraction)):
        r0 = grp[0]
        mtype = PB_TYPE.get(r0["modificationType"], "")
        hits = []
        for g, (gt, _) in zip(rm, gtypes):
            hm = g["Homolog motif"].strip()
            if not hm or g["System Type"] == "RM_Type_IV":
                continue
            kind = motif_match(r0["motifString"], hm)
            if not kind or (gt and mtype and gt != mtype):
                continue
            if not mtype:
                kind += "; motif methylation type unknown (modified_base)"
            elif not gt:
                kind += "; gene methylation type unknown"
            hits.append((g, kind))
        # orientation: as the first matched gene's homolog motif writes it, if that is one of the pair
        motif = r0["motifString"]
        if hits:
            hm = hits[0][0]["Homolog motif"].strip().upper()
            for x in grp:
                if x["motifString"].upper() == hm:
                    motif = x["motifString"]
        combined.append({
            "Motif": motif,
            "partner_motif": next((x["motifString"] for x in grp if x["motifString"] != motif), ""),
            "palindrome": motif.upper() == revcomp(motif),
            "Methylation_type": mtype or "modified_base",
            "pb_modificationType": r0["modificationType"],
            "centerPos": "; ".join(x["centerPos"] for x in grp),
            "fraction": "; ".join(x["fraction"] for x in grp),
            "nDetected": "; ".join(x["nDetected"] for x in grp),
            "nGenome": "; ".join(x["nGenome"] for x in grp),
            "meanScore": "; ".join(x["meanScore"] for x in grp),
            "meanIpdRatio": "; ".join(x["meanIpdRatio"] for x in grp),
            "meanCoverage": "; ".join(x["meanCoverage"] for x in grp),
            "n_matched_genes": len(hits),
            "matched_operons": "; ".join(dict.fromkeys(g["Operon"] for g, _ in hits)),
            "matched_genes": "; ".join(g["Gene"] for g, _ in hits),
            "matched_system_types": "; ".join(dict.fromkeys(g["System Type"] for g, _ in hits)),
            "matched_REBASE_homologs": "; ".join(g["REBASE homolog"] for g, _ in hits),
            "matched_homolog_motifs": "; ".join(dict.fromkeys(g["Homolog motif"] for g, _ in hits)),
            "match_kind": "; ".join(dict.fromkeys(k for _, k in hits)),
            "note": "" if hits else "no RM gene with this motif and methylation type",
        })
    out1 = os.path.join(a.outdir, a.prefix + "_motifs_with_RM_genes.tsv")
    cols = ["Motif", "partner_motif", "palindrome", "Methylation_type", "pb_modificationType", "centerPos",
            "fraction", "nDetected", "nGenome", "meanScore", "meanIpdRatio", "meanCoverage", "n_matched_genes",
            "matched_operons", "matched_genes", "matched_system_types", "matched_REBASE_homologs",
            "matched_homolog_motifs", "match_kind", "note"]
    write_tsv(out1, combined, cols)

    genes_out = []
    for g, (gt, gsrc) in zip(rm, gtypes):
        obs = [r for r in combined if g["Gene"] in r["matched_genes"].split("; ")]
        row = dict(g)
        row.update({
            "methylation_type_used": gt, "methylation_type_source": gsrc,
            "observed_motifs": "; ".join(f"{r['Motif']} ({r['Methylation_type']})" for r in obs),
            "observed_fraction": " | ".join(r["fraction"] for r in obs),
            "observed_nDetected_of_nGenome": " | ".join(f"{r['nDetected']} of {r['nGenome']}" for r in obs),
            "status": ("not a MTase system (Type IV: cuts modified DNA)" if g["System Type"] == "RM_Type_IV"
                       else "motif observed (PacBio kinetics)" if obs
                       else "homolog motif not observed" if g["Homolog motif"].strip()
                       else "no homolog motif"),
        })
        genes_out.append(row)
    out2 = os.path.join(a.outdir, a.prefix + "_RM_genes_with_observed_motifs.tsv")
    write_tsv(out2, genes_out, list(rm[0].keys()) + ["methylation_type_used", "methylation_type_source",
              "observed_motifs", "observed_fraction", "observed_nDetected_of_nGenome", "status"])

    for r in combined:
        print(f"{r['Methylation_type']:13} {r['Motif']:18} frac {r['fraction']:14} -> "
              f"{r['matched_genes'] or '-'} {r['match_kind']}")
    print("wrote:", out1, out2, sep="\n  ")


if __name__ == "__main__":
    main()
