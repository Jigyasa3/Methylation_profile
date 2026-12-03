#!/usr/bin/env python3
"""Combine MicrobeMod outputs: observed methylation motifs (call_methylation *_motifs.tsv) with
predicted RM genes (annotate_rm *.rm.genes.tsv), and check *_methylated_sites.tsv against *_motifs.tsv.

Usage:
  python3 combine_MicrobeMod_motifs_with_RM_genes.py --motifs X_motifs.tsv --rm-genes X.rm.genes.tsv \
      --sites X_methylated_sites.tsv [--genome genome.fna] --outdir OUT --prefix NAME

Matching rules (motif -> RM gene):
  * Motifs match when they are the same length and every position is IUPAC-compatible, on the forward
    or reverse-complement strand. match_kind = "exact" if the strings are identical (or exact reverse
    complements), else "IUPAC-compatible".
  * Methylation type must agree: 6mA<->m6A, 5mC<->m5C, 4mC<->m4C. A gene's type is its "Homolog
    methylation", else its "Predicted methylation" (if it is m6A/m5C/m4C), else inherited from an MTase
    in the same operon with the same homolog motif (Type I RE/S subunits). Genes with no type at all
    still match on motif, marked "gene methylation type unknown".
  * RM_Type_IV genes are never matched: they cut modified DNA, they do not methylate.
  * Every matching gene is listed (not just the first).
  * Crosstalk flag: a 6mA motif is flagged "likely_5mC_crosstalk" only when the same motif (or its
    reverse complement) is also called as 5mC. Otherwise it is treated like any other motif.

Sites check:
  * Motif set agreement: (motif, type) pairs in motifs.tsv vs in methylated_sites.tsv.
  * Counts: MicrobeMod's Methylated_sites is NOT a count of rows in methylated_sites.tsv. It counts genome
    motif occurrences (forward search + reverse-complement search, so palindromes are counted twice)
    that contain >=1 methylated position of that modification type (any strand, any motif label).
    With --genome, both Genome_sites and Methylated_sites are recomputed that way and compared exactly.
"""
import argparse
import csv
import os
import re
import sys
from collections import Counter, defaultdict

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
TYPE_MAP = {"m6A": "6mA", "m5C": "5mC", "m4C": "4mC"}
NO_MOTIF = "No Motif Assigned"


def revcomp(s):
    return s.upper().translate(COMP)[::-1]


def compatible(a, b):
    return len(a) == len(b) and all(set(IUPAC[x]) & set(IUPAC[y]) for x, y in zip(a.upper(), b.upper()))


def motif_match(observed, homolog):
    """Return 'exact', 'IUPAC-compatible' or None."""
    o, h = observed.upper(), homolog.upper()
    if o == h or o == revcomp(h):
        return "exact"
    if compatible(o, h) or compatible(o, revcomp(h)):
        return "IUPAC-compatible"
    return None


def read_tsv(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for r in rows:  # MicrobeMod writes a pandas index as an unnamed first column
        r.pop("", None)
    return rows


# MicrobeMod v1.5 *_motifs.tsv columns (make_motif_table + reset_index), used when it wrote no file
MOTIF_COLS = ["index", "Motif", "Motif_raw", "Methylation_type", "Genome_sites", "Methylated_sites",
              "Methylation_coverage", "Average_Percent_Methylation_per_site", "Methylated_position_1",
              "Methylated_position_1_percent", "Methylated_position_2", "Methylated_position_2_percent"]


def read_tsv_optional(path, what):
    """MicrobeMod call_methylation writes no motifs/sites files when it finds <10 methylated sites
    ('No methylated sites identified, so there is no output'). Treat a missing file as zero rows."""
    if os.path.exists(path):
        return read_tsv(path)
    print(f"NOTE: {what} not found ({path}): MicrobeMod found no methylated sites/motifs; using 0 rows",
          file=sys.stderr)
    return []


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def gene_methylation_types(rm):
    """Methylation type ('6mA'/'5mC'/'4mC'/'') and its source for each RM gene row."""
    def own(g):
        for col in ("Homolog methylation", "Predicted methylation"):
            v = g[col].strip()
            if v in TYPE_MAP:
                return TYPE_MAP[v], col
        return "", ""

    out = [own(g) for g in rm]
    mtase_type = {}  # (operon, homolog motif) -> type from an MTase with a known type
    for g, (t, _) in zip(rm, out):
        if t and g["Homolog motif"].strip():
            mtase_type.setdefault((g["Operon"], g["Homolog motif"].strip().upper()), t)
    for i, g in enumerate(rm):
        if not out[i][0] and g["Homolog motif"].strip():
            t = mtase_type.get((g["Operon"], g["Homolog motif"].strip().upper()), "")
            if t:
                out[i] = (t, "same operon + motif MTase")
    return out


def iupac_regex(motif):
    return re.compile("(?=(" + "".join("[" + IUPAC[c] + "]" for c in motif.upper()) + "))")


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def microbemod_counts(genome, motif, methylated_positions):
    """Re-implements MicrobeMod v1.5.1 make_motif_table counting (forward + RC search, overlapping hits)."""
    genome_sites = methylated = 0
    occ = set()  # distinct physical occurrences (contig, start) with >=1 methylated position
    for contig, seq in genome.items():
        L = len(motif)
        for pattern in (motif.upper(), revcomp(motif)):  # MicrobeMod searches both, even for palindromes
            for m in iupac_regex(pattern).finditer(seq):
                s = m.start()
                genome_sites += 1
                if any((contig, i) in methylated_positions for i in range(s, s + L)):
                    methylated += 1
                    occ.add((contig, s))
    return genome_sites, methylated, len(occ)


def motif_in_genome(genome, s, L):
    """True if the genome has the site's motif (either strand) over its modified base. MicrobeMod's 26-nt
    context is too short for a long motif whose modified base sits near one end (JMH: a 24-mer), so a site
    that fails on the context is rechecked on the genome. Without --genome it stays failed."""
    if genome is None or s["Contig"] not in genome:
        return False
    pos, seq = int(s["Position"]), genome[s["Contig"]]  # 0-based, as in methylated_sites.tsv
    return any(compatible(seq[i:i + L], p) for p in (s["motif"], revcomp(s["motif"]))
               for i in range(max(0, pos - L + 1), pos + 1) if i + L <= len(seq))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--motifs", required=True)
    ap.add_argument("--rm-genes", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--genome", help="genome FASTA used by MicrobeMod; enables the exact count recomputation")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--prefix", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    motifs_all = read_tsv_optional(a.motifs, "motifs table")
    rm = read_tsv(a.rm_genes)
    sites = read_tsv_optional(a.sites, "methylated sites table")
    motifs = [m for m in motifs_all if m["Motif"] != NO_MOTIF]
    gtypes = gene_methylation_types(rm)

    # ---- 1. motifs combined with RM genes -------------------------------------------------------
    called_5mC = {m["Motif"].upper() for m in motifs if m["Methylation_type"] == "5mC"}
    combined = []
    for m in motifs:
        hits = []
        for g, (gt, gsrc) in zip(rm, gtypes):
            hm = g["Homolog motif"].strip()
            if not hm or g["System Type"] == "RM_Type_IV":
                continue
            kind = motif_match(m["Motif"], hm)
            if not kind:
                continue
            if gt and gt != m["Methylation_type"]:
                continue
            hits.append((g, gt, kind if gt else kind + "; gene methylation type unknown"))
        flag = ""
        if m["Methylation_type"] == "6mA" and (m["Motif"].upper() in called_5mC or revcomp(m["Motif"]) in called_5mC):
            flag = "likely_5mC_crosstalk"
        row = dict(m)
        row.update({
            "n_matched_genes": len(hits),
            "matched_operons": "; ".join(dict.fromkeys(g["Operon"] for g, _, _ in hits)),
            "matched_genes": "; ".join(g["Gene"] for g, _, _ in hits),
            "matched_gene_types": "; ".join(g["Gene type"] for g, _, _ in hits),
            "matched_system_types": "; ".join(dict.fromkeys(g["System Type"] for g, _, _ in hits)),
            "matched_REBASE_homologs": "; ".join(g["REBASE homolog"] for g, _, _ in hits),
            "matched_homolog_motifs": "; ".join(dict.fromkeys(g["Homolog motif"] for g, _, _ in hits)),
            "matched_gene_methylation": "; ".join(dict.fromkeys(t for _, t, _ in hits if t)),
            "match_kind": "; ".join(dict.fromkeys(k for _, _, k in hits)),
            "flag": flag,
            "note": ("same motif is also called 5mC; 6mA call at this motif is likely modkit 5mC->6mA crosstalk"
                     if flag else ("" if hits else "no RM gene with this motif and methylation type")),
        })
        combined.append(row)
    mcols = list(motifs_all[0].keys()) if motifs_all else MOTIF_COLS
    out1 = os.path.join(a.outdir, a.prefix + "_motifs_with_RM_genes.tsv")
    write_tsv(out1, combined, mcols + ["n_matched_genes", "matched_operons", "matched_genes", "matched_gene_types",
                                      "matched_system_types", "matched_REBASE_homologs", "matched_homolog_motifs",
                                      "matched_gene_methylation", "match_kind", "flag", "note"])

    # ---- 2. RM genes with the observed motifs they explain ---------------------------------------
    def unassigned_in(motif, mod):
        """Unassigned ('No Motif Assigned') sites of type mod whose context has motif over the modified base."""
        n, L = 0, len(motif)
        for s in sites:
            if s["motif"] or s["Modification"] != mod:
                continue
            seq, c = s["Sequence"].upper(), 13
            if any(compatible(seq[i:i + L], p) for p in (motif, revcomp(motif))
                   for i in range(max(0, c - L + 1), c + 1) if i + L <= len(seq)):
                n += 1
        return n

    genes_out = []
    for g, (gt, gsrc) in zip(rm, gtypes):
        obs = [r for r in combined if g["Gene"] in r["matched_genes"].split("; ")]
        row = dict(g)
        row.update({
            "methylation_type_used": gt, "methylation_type_source": gsrc,
            "observed_motifs": "; ".join(f"{r['Motif']} ({r['Methylation_type']})" for r in obs),
            "observed_Methylated_sites": "; ".join(r["Methylated_sites"] for r in obs),
            "observed_Methylation_coverage": "; ".join(r["Methylation_coverage"] for r in obs),
            "unassigned_sites_in_homolog_motif": (unassigned_in(g["Homolog motif"].strip(), gt)
                                                  if gt and g["Homolog motif"].strip() and not obs
                                                  and g["System Type"] != "RM_Type_IV" else ""),
            "status": ("not a MTase system (Type IV: cuts modified DNA)" if g["System Type"] == "RM_Type_IV"
                       else "motif observed" if obs
                       else "homolog motif not observed" if g["Homolog motif"].strip()
                       else "no homolog motif"),
        })
        genes_out.append(row)
    out2 = os.path.join(a.outdir, a.prefix + "_RM_genes_with_observed_motifs.tsv")
    write_tsv(out2, genes_out, list(rm[0].keys()) + ["methylation_type_used", "methylation_type_source",
              "observed_motifs", "observed_Methylated_sites", "observed_Methylation_coverage",
              "unassigned_sites_in_homolog_motif", "status"])

    # ---- 3. methylated_sites.tsv vs motifs.tsv ---------------------------------------------------
    site_counts = Counter((s["Modification"], s["motif"] or NO_MOTIF) for s in sites)
    reported = {(m["Methylation_type"], m["Motif"]): m for m in motifs_all}
    genome = read_fasta(a.genome) if a.genome else None
    meth_pos = defaultdict(set)  # strand-agnostic, all rows of a modification type (as MicrobeMod does)
    for s in sites:
        contig, pos = s["SNP_Position"].rsplit(":", 1)
        meth_pos[s["Modification"]].add((contig, int(pos)))

    check, problems = [], []
    for key in sorted(set(reported) | set(site_counts)):
        mod, motif = key
        rep = reported.get(key)
        in_m, in_s = rep is not None, site_counts.get(key, 0) > 0
        row = {"Methylation_type": mod, "Motif": motif,
               "present_in": "both" if in_m and in_s else ("motifs.tsv only" if in_m else "methylated_sites.tsv only"),
               "motifs_tsv_Methylated_sites": rep["Methylated_sites"] if rep else "",
               "motifs_tsv_Genome_sites": rep["Genome_sites"] if rep else "",
               "sites_tsv_rows": site_counts.get(key, 0)}
        if motif == NO_MOTIF:
            ok = in_m and int(rep["Methylated_sites"]) == row["sites_tsv_rows"]
            row["how_compared"] = "direct: Methylated_sites == number of unassigned rows"
        elif genome is not None:
            gs, ms, occ = microbemod_counts(genome, motif, meth_pos[mod])
            row.update({"recomputed_Genome_sites": gs, "recomputed_Methylated_sites": ms,
                        "distinct_methylated_occurrences": occ, "palindrome": motif.upper() == revcomp(motif)})
            ok = in_m and in_s and str(gs) == rep["Genome_sites"] and str(ms) == rep["Methylated_sites"]
            row["how_compared"] = "recomputed from genome + methylated_sites.tsv the way MicrobeMod counts"
        else:
            ok = in_m and in_s
            row["how_compared"] = "set agreement only (no --genome given)"
        row["status"] = "MATCH" if ok else "MISMATCH"
        if not ok:
            problems.append(f"{mod} {motif}")
        check.append(row)

    # sequence sanity: does each labelled site really contain its motif over the modified base?
    bad_ctx = 0
    for s in sites:
        if s["motif"]:
            seq, L = s["Sequence"].upper(), len(s["motif"])
            c = 13  # modified base is index 13 of MicrobeMod's 26-nt '+' strand context
            if not any(compatible(seq[i:i + L], p) for p in (s["motif"], revcomp(s["motif"]))
                       for i in range(max(0, c - L + 1), c + 1) if i + L <= len(seq)) \
                    and not motif_in_genome(genome, s, L):
                bad_ctx += 1

    out3 = os.path.join(a.outdir, a.prefix + "_methylated_sites_check.tsv")
    write_tsv(out3, check, ["Methylation_type", "Motif", "present_in", "motifs_tsv_Methylated_sites",
                            "sites_tsv_rows", "recomputed_Methylated_sites", "distinct_methylated_occurrences",
                            "motifs_tsv_Genome_sites", "recomputed_Genome_sites", "palindrome", "how_compared", "status"])

    lines = [
        f"MicrobeMod motifs.tsv vs methylated_sites.tsv check: {a.prefix}",
        f"inputs: {a.motifs} | {a.sites} | genome: {a.genome or 'not given'}",
        "",
        "Motif set agreement ((motif, type) pairs): " +
        ("SAME in both files" if all(r["present_in"] == "both" for r in check)
         else "DIFFERENT: " + ", ".join(f"{r['Methylation_type']} {r['Motif']} ({r['present_in']})"
                                         for r in check if r["present_in"] != "both")),
        f"Labelled sites whose sequence context does not contain their motif over the modified base: {bad_ctx}"
        + (" (26-nt context, then the genome)" if genome is not None else " (26-nt context only)"),
        "",
        "Why Methylated_sites (motifs.tsv) != number of rows (methylated_sites.tsv):",
        "  MicrobeMod counts genome motif OCCURRENCES with >=1 methylated base (any strand), and searches the",
        "  forward and the reverse-complement motif separately, so a palindrome (GATC, CCWGG) is counted twice.",
        "  A fully methylated palindrome (both strands) gives 2 rows in methylated_sites.tsv and 2 in Methylated_sites;",
        "  a hemi-methylated one gives 1 row but still 2 in Methylated_sites. Genome_sites is doubled the same way.",
        "",
    ]
    for r in check:
        extra = ""
        if "recomputed_Methylated_sites" in r:
            extra = (f" | recomputed {r['recomputed_Methylated_sites']} (= {r['distinct_methylated_occurrences']} "
                     f"occurrences{' x2 palindrome' if r['palindrome'] else ''})")
        lines.append(f"  {r['status']:8} {r['Methylation_type']:4} {r['Motif']:18} motifs.tsv {r['motifs_tsv_Methylated_sites']:>6}"
                     f" | site rows {r['sites_tsv_rows']:>5}{extra}")
    lines += ["", "RESULT: " + ("ALL MATCH" if not problems and bad_ctx == 0 else
                                "PROBLEMS: " + ", ".join(problems) + (f"; {bad_ctx} bad contexts" if bad_ctx else ""))]
    out4 = os.path.join(a.outdir, a.prefix + "_methylated_sites_check_report.txt")
    with open(out4, "w") as f:
        f.write("\n".join(lines) + "\n")

    print("\n".join(lines))
    print()
    for r in combined:
        print(f"{r['Methylation_type']:4} {r['Motif']:14} -> {r['matched_genes'] or '-':45} {r['match_kind'] or ''} {r['flag']}")
    print("wrote:", out1, out2, out3, out4, sep="\n  ")
    return 0 if not problems and bad_ctx == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
