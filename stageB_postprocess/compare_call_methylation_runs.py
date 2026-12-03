#!/usr/bin/env python3
"""Step 8c comparison: two MicrobeMod call_methylation runs of the same sample (e.g. step 5 defaults vs step 8c
relaxed thresholds). Standard library only.

Sections of the output TSV (column 1 = section):
  params           parameters of each run (from params.txt if present, else "defaults")
  discovery_input  sites passed to motif discovery per modification (<prefix>_<code>_pos.fasta records)
  sites            methylated sites per modification: old, new, shared, new_only, old_only
                   (a site = contig + position + strand + modification)
  new_only_sites   why new-only sites appeared: per-strand coverage below 10x, and percent modified bands
  motifs           every motif per modification type, matched across runs on motif or its reverse complement:
                   status shared / new_only / old_only, with Methylated_sites and Genome_sites of each run

Usage: compare_call_methylation_runs.py --old DIR --new DIR --prefix P --out report.tsv
                                        [--old-label step5] [--new-label step8c]
"""
import argparse
import csv
import os
import sys
from collections import Counter

COMP = dict(zip("ACGTRYWSKMBDHVN", "TGCAYRWSMKVHDBN"))
MOD_CODES = {"a": "6mA", "m": "5mC", "21839": "4mC", "h": "5hmC"}


def canon(motif):
    rc = "".join(COMP.get(c, "N") for c in reversed(motif))
    return min(motif, rc)


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def params(d):
    p = os.path.join(d, "params.txt")
    return open(p).read().strip() if os.path.exists(p) else "defaults (min_strand_coverage=10 percent_cutoff_streme=0.9)"


def discovery_counts(d, prefix):
    out = {}
    for code, mod in MOD_CODES.items():
        p = os.path.join(d, f"{prefix}_{code}_pos.fasta")
        if os.path.exists(p):
            with open(p) as f:
                out[mod] = sum(1 for line in f if line.startswith(">"))
    return out


def site_key(r):
    return (r["Contig"], r["Position"], r["Strand"], r["Modification"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--old-label", default="step5")
    ap.add_argument("--new-label", default="step8c")
    a = ap.parse_args()
    O, N = a.old_label, a.new_label
    rows = []
    add = lambda *c: rows.append([str(x) for x in c])

    add("section", "item", "modification", O, N, "detail")
    add("params", "run", "", params(a.old), params(a.new), "")

    dold, dnew = discovery_counts(a.old, a.prefix), discovery_counts(a.new, a.prefix)
    for mod in sorted(set(dold) | set(dnew)):
        add("discovery_input", "sites_to_motif_discovery", mod, dold.get(mod, 0), dnew.get(mod, 0),
            f"change {dnew.get(mod, 0) - dold.get(mod, 0):+d}")

    so = read_tsv(os.path.join(a.old, f"{a.prefix}_methylated_sites.tsv"))
    sn = read_tsv(os.path.join(a.new, f"{a.prefix}_methylated_sites.tsv"))
    ko, kn = {site_key(r): r for r in so}, {site_key(r): r for r in sn}
    for mod in sorted({k[3] for k in ko} | {k[3] for k in kn}):
        o = {k for k in ko if k[3] == mod}
        n = {k for k in kn if k[3] == mod}
        add("sites", "methylated_sites", mod, len(o), len(n),
            f"shared {len(o & n)}; new_only {len(n - o)}; old_only {len(o - n)}")
        new_only = [kn[k] for k in n - o]
        if new_only:
            low_cov = sum(1 for r in new_only if int(r["Total_coverage"]) < 10)
            bands = Counter()
            for r in new_only:
                p = float(r["Percent_modified"])
                bands["<0.8" if p < 0.8 else "0.8-0.9" if p < 0.9 else ">=0.9"] += 1
            add("new_only_sites", "per_strand_coverage_below_10x", mod, "", low_cov, f"of {len(new_only)} new-only sites")
            for b in ("<0.8", "0.8-0.9", ">=0.9"):
                add("new_only_sites", f"percent_modified_{b}", mod, "", bands[b], f"of {len(new_only)} new-only sites")
            with_motif = sum(1 for r in new_only if r.get("motif"))
            add("new_only_sites", "assigned_to_a_motif", mod, "", with_motif, f"of {len(new_only)} new-only sites")

    mo = read_tsv(os.path.join(a.old, f"{a.prefix}_motifs.tsv"))
    mn = read_tsv(os.path.join(a.new, f"{a.prefix}_motifs.tsv"))
    idx = lambda rs: {(r["Methylation_type"], canon(r["Motif"]) if r["Motif"] != "No Motif Assigned" else r["Motif"]): r
                      for r in rs}
    io_, in_ = idx(mo), idx(mn)
    summary = Counter()
    for key in sorted(set(io_) | set(in_)):
        mod, _ = key
        r_o, r_n = io_.get(key), in_.get(key)
        status = "shared" if r_o and r_n else "new_only" if r_n else "old_only"
        if key[1] != "No Motif Assigned":
            summary[(mod, status)] += 1
        motif = (r_n or r_o)["Motif"]
        if r_o and r_n and r_o["Motif"] != r_n["Motif"]:
            motif = f"{r_o['Motif']} / {r_n['Motif']} (reverse complement)"
        g = lambda r, c: r[c] if r else ""
        add("motifs", motif, mod, g(r_o, "Methylated_sites"), g(r_n, "Methylated_sites"),
            f"{status}; Genome_sites {g(r_o, 'Genome_sites')} / {g(r_n, 'Genome_sites')}")
    for (mod, status), c in sorted(summary.items()):
        add("motif_summary", status, mod, "", c, "")

    with open(a.out, "w", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)
    w = max(len(r[1]) for r in rows)
    for r in rows:
        print(f"{r[0]:16} {r[1]:{w}} {r[2]:6} {r[3]:>8} {r[4]:>8}  {r[5]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
