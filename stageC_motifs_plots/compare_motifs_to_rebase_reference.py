#!/usr/bin/env python3
"""Compare one sample's motifs (the three step-12 sources) with the motifs REBASE lists for reference organisms.

Sample sources (one row per distinct motif after normalisation; sources are merged):
  MM-obs     every motif MicrobeMod call_methylation found in the methylation data (*_motifs.tsv, minus
             "No Motif Assigned"), whether or not it is linked to an R-M gene (column mm_obs_gene_linked,
             from *_MicrobeMod_motifs_with_RM_genes.tsv n_matched_genes > 0). Step 12 plots only linked ones.
  MM-REBASE  "Homolog motif" of MicrobeMod annotate_rm *.rm.genes.tsv (homology)
  PAD+DF     every motif in the assignment column of *_defensefinder_padloc_rebase_motifs_per_protein.csv:
             the first is the protein's best motif (as plotted), the rest are 'check' alternatives (pad_df_role)
Reference: REBASE organism pages (https://rebase.neb.com/cgi-bin/onumget?<org#>), read from saved HTML.
  Every enzyme row with a recognition sequence; enzymes whose name ends in "P" are putative (predicted).

Matching (motifs uppercased, N-runs like N6 expanded):
  common    identical, reverse complement, or same length and IUPAC-compatible at every position on
            either strand (match_kind = exact / reverse_complement / iupac_compatible). The IUPAC match is a
            fallback: it is used only for a motif with no exact / reverse-complement partner, so e.g. GGYRCC is
            not also paired with GRCGYC (compatible, but a different enzyme that matches exactly elsewhere).
  related   NOT common: the shorter motif (or its reverse complement) lies inside the longer one, IUPAC-
            compatible, in a stretch of the longer motif that has no N (e.g. CGATCG inside GCGATCG; GATC is
            not 'inside' GATNNNNNNNTCS); reported in a related_* column only
Outputs in --outdir (TSV):
  <prefix>_motifs_common_with_REBASE_<ref>.tsv          one row per (sample motif, REBASE motif) match
  <prefix>_REBASE_<ref>_motifs_not_in_annotation.tsv     REBASE motifs with no common sample motif
  <prefix>_motifs_not_in_REBASE_<ref>.tsv                sample motifs with no common REBASE motif
  <prefix>_REBASE_<ref>_reference_motifs.tsv             the parsed reference table (all entries)
Usage: compare_motifs_to_rebase_reference.py --mm-motifs X_motifs.tsv --mm-motifs-with-genes X_MicrobeMod_motifs_with_RM_genes.tsv
         --mm-rm-genes X.rm.genes.tsv --per-protein X_defensefinder_padloc_rebase_motifs_per_protein.csv
         --rebase-html ORG#=page.html [ORG#=page.html ...] --ref-label NIES39 --outdir OUT --prefix P
Standard library only.
"""
import argparse
import csv
import os
import re
from collections import defaultdict
from html.parser import HTMLParser

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT",
         "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def norm(m):
    m = re.sub(r"\s*\([^)]*\)\s*$", "", (m or "").strip().upper())
    return re.sub(r"N(\d+)", lambda x: "N" * int(x.group(1)), m)


def rc(m):
    return m.translate(COMP)[::-1]


def compatible(a, b):
    return len(a) == len(b) and all(set(IUPAC[x]) & set(IUPAC[y]) for x, y in zip(a, b))


def match_kind(a, b):
    if a == b:
        return "exact"
    if a == rc(b):
        return "reverse_complement"
    if compatible(a, b) or compatible(a, rc(b)):
        return "iupac_compatible"
    return ""


def inside(short, long_):
    """short (either strand) lies inside long_, IUPAC-compatible, in a window of long_ without N
    (otherwise any short motif 'fits' into the N-run of a Type I site)"""
    if len(short) >= len(long_):
        return False
    return any(compatible(s, w) for s in (short, rc(short))
               for w in (long_[i:i + len(s)] for i in range(len(long_) - len(s) + 1)) if "N" not in w)


def read_tsv(path, delim="\t"):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter=delim))
    for r in rows:
        r.pop("", None)
    return rows


class RebaseTable(HTMLParser):
    """Rows of the REBASE organism page whose first cell links to /rebase/enz/<enzyme>.html."""
    def __init__(self):
        super().__init__()
        self.rows, self.row, self.cell, self.in_td, self.enz_row = [], None, [], False, False

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self.row, self.enz_row = [], False
        elif tag == "td" and self.row is not None:
            self.in_td, self.cell = True, []
        elif tag == "a" and self.row == [] and self.in_td and "/rebase/enz/" in (dict(attrs).get("href") or ""):
            self.enz_row = True

    def handle_endtag(self, tag):
        if tag == "td" and self.in_td:
            self.row.append(" ".join("".join(self.cell).split()))
            self.in_td = False
        elif tag == "tr" and self.row is not None:
            if self.enz_row and len(self.row) >= 5:
                self.rows.append(self.row)
            self.row = None

    def handle_data(self, data):
        if self.in_td:
            self.cell.append(data)


def write(path, rows, cols):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--mm-motifs", required=True)
    p.add_argument("--mm-motifs-with-genes", required=True)
    p.add_argument("--mm-rm-genes", required=True)
    p.add_argument("--per-protein", required=True)
    p.add_argument("--rebase-html", required=True, nargs="+", help="ORG#=saved_page.html")
    p.add_argument("--ref-label", required=True, help="e.g. NIES39 (used in file names)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--prefix", required=True)
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    out = lambda name: os.path.join(a.outdir, f"{a.prefix}_{name}")

    # ---- sample motifs ------------------------------------------------------------------------
    s = defaultdict(lambda: {"sources": set(), "mm_obs_type": set(), "mm_obs_sites": [], "mm_obs_gene_linked": "",
                             "mm_rebase_genes": set(), "mm_rebase_homologs": set(), "pad_df_role": set(),
                             "pad_df_proteins": set(), "raw": set()})
    linked = {(norm(r["Motif"]), r["Methylation_type"]): r.get("n_matched_genes", "0") not in ("", "0", "NA")
              for r in read_tsv(a.mm_motifs_with_genes)}
    for r in read_tsv(a.mm_motifs):
        m = norm(r["Motif"])
        if not m or m == "NO MOTIF ASSIGNED":
            continue
        e = s[m]
        e["sources"].add("MM-obs"); e["raw"].add(r["Motif"])
        e["mm_obs_type"].add(r["Methylation_type"])
        e["mm_obs_sites"].append(f"{r['Methylation_type']}:{r['Methylated_sites']}/{r['Genome_sites']}")
        g = linked.get((m, r["Methylation_type"]), False)
        e["mm_obs_gene_linked"] = "yes" if g or e["mm_obs_gene_linked"] == "yes" else "no"
    for r in read_tsv(a.mm_rm_genes):
        m = norm(r.get("Homolog motif", ""))
        if m:
            e = s[m]
            e["sources"].add("MM-REBASE"); e["raw"].add(r["Homolog motif"])
            e["mm_rebase_genes"].add(r["Gene"]); e["mm_rebase_homologs"].add(r.get("REBASE homolog", ""))
    for r in read_tsv(a.per_protein, ","):
        ms = [x for x in (r.get("assignment") or "").split("; ") if x]
        for i, raw in enumerate(ms):
            e = s[norm(raw)]
            e["sources"].add("PAD+DF"); e["raw"].add(raw)
            e["pad_df_role"].add("best" if i == 0 else "alternative")
            e["pad_df_proteins"].add(f"{r['protein_id']}({r.get('found_by', '')})")
    print(f"sample motifs: {len(s)} distinct (" + ", ".join(
        f"{src} {sum(src in e['sources'] for e in s.values())}" for src in ("MM-obs", "MM-REBASE", "PAD+DF")) + ")")

    # ---- reference motifs -----------------------------------------------------------------------
    ref = defaultdict(lambda: {"entries": defaultdict(list), "methylation": set()})
    ref_rows = []
    orgs = []
    for spec in a.rebase_html:
        org, path = spec.split("=", 1)
        orgs.append(org)
        t = RebaseTable()
        t.feed(open(path, encoding="latin-1").read())
        n = 0
        for row in t.rows:
            enz, seq, genome, meth, gb = row[:5]
            ref_rows.append({"rebase_org": org, "enzyme": enz, "recognition_sequence": seq, "genome": genome,
                             "methylation": meth, "genbank": gb,
                             "putative": "yes" if enz.endswith("P") else "no"})
            if seq and seq != "-":
                m = norm(seq)
                ref[m]["entries"][org].append(enz)
                if meth and meth != "-":
                    ref[m]["methylation"].add(meth)
                n += 1
        print(f"REBASE org {org}: {len(t.rows)} enzyme rows, {n} with a recognition sequence")
        assert t.rows, f"no enzyme rows parsed from {path}"
    print(f"reference motifs: {len(ref)} distinct")

    def sample_cols(m):
        e = s[m]
        return {"sample_motif": m, "sample_motif_as_written": "; ".join(sorted(e["raw"])),
                "sources": " + ".join(x for x in ("MM-obs", "MM-REBASE", "PAD+DF") if x in e["sources"]),
                "mm_obs_methylation": "; ".join(sorted(e["mm_obs_type"])),
                "mm_obs_methylated/genome_sites": "; ".join(e["mm_obs_sites"]),
                "mm_obs_gene_linked": e["mm_obs_gene_linked"],
                "mm_rebase_genes": "; ".join(sorted(e["mm_rebase_genes"])),
                "mm_rebase_homologs": "; ".join(sorted(x for x in e["mm_rebase_homologs"] if x)),
                "pad_df_role": "; ".join(sorted(e["pad_df_role"])),
                "pad_df_proteins": "; ".join(sorted(e["pad_df_proteins"]))}

    def ref_cols(m):
        r = ref[m]
        d = {"rebase_motif": m, "rebase_methylation": "; ".join(sorted(r["methylation"])) or "-"}
        for org in orgs:
            d[f"rebase_{org}_enzymes"] = "; ".join(r["entries"].get(org, [])) or "-"
        enz = [x for v in r["entries"].values() for x in v]
        d["rebase_all_putative"] = "yes" if all(x.endswith("P") for x in enz) else "no"
        return d

    common, s_hit, r_hit = [], set(), set()
    for m in sorted(s):
        kinds = {rm: match_kind(m, rm) for rm in sorted(ref)}
        strict = {rm: k for rm, k in kinds.items() if k in ("exact", "reverse_complement")}
        for rm, k in (strict or {rm: k for rm, k in kinds.items() if k}).items():
            common.append({**sample_cols(m), "match_kind": k, **ref_cols(rm)})
            s_hit.add(m); r_hit.add(rm)

    def related(m, pool):
        return "; ".join(sorted(x for x in pool if inside(m, x) or inside(x, m)))

    ref_only = [{**ref_cols(rm), "related_sample_motifs": related(rm, s)} for rm in sorted(ref) if rm not in r_hit]
    s_only = [{**sample_cols(m), "related_rebase_motifs": related(m, ref)} for m in sorted(s) if m not in s_hit]

    scol = list(sample_cols(next(iter(s))).keys())
    rcol = list(ref_cols(next(iter(ref))).keys())
    L = a.ref_label
    write(out(f"motifs_common_with_REBASE_{L}.tsv"), common, scol + ["match_kind"] + rcol)
    write(out(f"REBASE_{L}_motifs_not_in_annotation.tsv"), ref_only, rcol + ["related_sample_motifs"])
    write(out(f"motifs_not_in_REBASE_{L}.tsv"), s_only, scol + ["related_rebase_motifs"])
    write(out(f"REBASE_{L}_reference_motifs.tsv"), ref_rows, list(ref_rows[0]))

    print(f"\ncommon: {len(common)} matches ({len(s_hit)} sample motifs, {len(r_hit)} REBASE motifs)")
    for r in common:
        print(f"  {r['sample_motif']:26} [{r['sources']}] {r['match_kind']:18} {r['rebase_motif']}")
    print(f"\nREBASE motifs not in the annotation: {len(ref_only)}")
    for r in ref_only:
        print(f"  {r['rebase_motif']:12} " + " ".join(f"{o}:{r[f'rebase_{o}_enzymes']}" for o in orgs)
              + (f"  related: {r['related_sample_motifs']}" if r["related_sample_motifs"] else ""))
    print(f"\nsample motifs not in REBASE: {len(s_only)}")
    for r in s_only:
        print(f"  {r['sample_motif']:26} [{r['sources']}]" + (f"  related: {r['related_rebase_motifs']}" if r["related_rebase_motifs"] else ""))


if __name__ == "__main__":
    main()
