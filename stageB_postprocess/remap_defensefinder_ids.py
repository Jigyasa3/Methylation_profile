#!/usr/bin/env python3
"""Rename DefenseFinder proteins to the PADLOC / MicrobeMod gene ids (step 5b of RUN_ORDER.md).

DefenseFinder runs its own gene caller. On a multi-contig assembly it can number genes differently from
PADLOC and MicrobeMod (which are identical to each other): on JMH (149 contigs) it called 3,441 genes vs
3,547, and DefenseFinder contig_1_34 is PADLOC/MicrobeMod contig_1_36. Steps 7-11 join the tools on protein
id, so DefenseFinder ids are translated first, by position:
  exact            same contig, start, end and strand
  same_stop_codon  same contig, strand and stop codon, different start codon
  none             no PADLOC/MicrobeMod gene there; id kept, prefixed "DFonly-"
On a genome where the gene calls agree (MG1655, DIK) every id maps to itself.

The inputs are never modified. Writes to --outdir the three DefenseFinder files with the new ids
(<name>_defense_finder_genes.tsv, <name>_defense_finder_systems.tsv, <name>.prt; genes.tsv also gets
columns defensefinder_original_id and id_match) and <prefix>_defensefinder_id_map.tsv.
Also checks that PADLOC's prodigal.gff and MicrobeMod's .faa are the same gene call (same ids, same
coordinates); if not, the PADLOC <-> MicrobeMod joins in steps 10-11 would be wrong too, so it stops.

Usage: remap_defensefinder_ids.py --df-dir DIR --ref-faa <MicrobeMod>.faa --padloc-gff <X>_prodigal.gff \
         --outdir OUT --prefix P
Standard library only.
"""
import argparse
import csv
import glob
import os
import sys
from collections import Counter


def faa(path):
    """id -> [contig, start, end, strand(1/-1), sequence, header after the id] from a prodigal-style file."""
    out, cur = {}, None
    for line in open(path):
        if line.startswith(">"):
            f = line[1:].rstrip("\n").split(" # ")
            if len(f) < 4:
                sys.exit(f"ERROR {path}: header has no coordinates: {line.strip()}")
            cur = f[0].strip()
            out[cur] = [cur.rsplit("_", 1)[0], int(f[1]), int(f[2]), int(f[3]), [], " # ".join(f[1:])]
        elif cur:
            out[cur][4].append(line.strip())
    for v in out.values():
        v[4] = "".join(v[4]).rstrip("*")
    return out


def gff(path):
    """id -> (contig, start, end, strand) for prodigal CDS rows (ID=<contig number>_<gene number>)."""
    out = {}
    for line in open(path):
        c = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(c) < 9 or c[2] != "CDS":
            continue
        n = c[8].split("ID=")[1].split(";")[0].rsplit("_", 1)[1]
        out[f"{c[0]}_{n}"] = (c[0], int(c[3]), int(c[4]), 1 if c[6] == "+" else -1)
    return out


def one(pattern):
    hits = glob.glob(pattern)
    if len(hits) != 1:
        sys.exit(f"ERROR: expected exactly one file for {pattern}, found {hits}")
    return hits[0]


def stop_key(c, s, e, st):
    return (c, e if st == 1 else s, st)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--df-dir", required=True)
    p.add_argument("--ref-faa", required=True, help="MicrobeMod annotate_rm <name>.faa (prodigal, with coordinates)")
    p.add_argument("--padloc-gff", required=True, help="PADLOC <X>_prodigal.gff")
    p.add_argument("--outdir", required=True)
    p.add_argument("--prefix", required=True)
    a = p.parse_args()

    prt = one(os.path.join(a.df_dir, "*.prt"))
    genes_f = one(os.path.join(a.df_dir, "*_defense_finder_genes.tsv"))
    systems_f = one(os.path.join(a.df_dir, "*_defense_finder_systems.tsv"))

    ref = faa(a.ref_faa)
    pl = gff(a.padloc_gff)
    ref_pos = {k: tuple(v[:4]) for k, v in ref.items()}
    if pl != ref_pos:
        bad = sorted(set(pl) ^ set(ref_pos))[:5] + [k for k in pl if k in ref_pos and pl[k] != ref_pos[k]][:5]
        sys.exit(f"ERROR: PADLOC and MicrobeMod gene calls differ ({len(pl)} vs {len(ref)} genes), e.g. {bad}")
    print(f"PADLOC prodigal.gff == MicrobeMod .faa: {len(ref)} genes, same ids and coordinates")

    by_pos = {tuple(v[:4]): k for k, v in ref.items()}
    by_stop = {stop_key(*v[:4]): k for k, v in ref.items()}
    df = faa(prt)
    m = {}  # DefenseFinder id -> (new id, id_match, same_sequence)
    for pid, (c, s, e, st, seq, _) in df.items():
        if (c, s, e, st) in by_pos:
            new, how = by_pos[(c, s, e, st)], "exact"
        elif stop_key(c, s, e, st) in by_stop:
            new, how = by_stop[stop_key(c, s, e, st)], "same_stop_codon"
        else:
            new, how = "DFonly-" + pid, "none"
        m[pid] = (new, how, how != "none" and seq == ref[new][4])
    dup = [k for k, n in Counter(v[0] for v in m.values()).items() if n > 1]
    if dup:
        sys.exit(f"ERROR: several DefenseFinder genes map to the same id: {dup[:10]}")

    def remap_cell(x):
        toks = x.split(",")
        return ",".join(m[t][0] for t in toks) if x and all(t in m for t in toks) else x

    os.makedirs(a.outdir, exist_ok=True)
    out = lambda f: os.path.join(a.outdir, os.path.basename(f))

    with open(genes_f, newline="") as fi:
        rd = csv.DictReader(fi, delimiter="\t")
        genes = list(rd)
        cols = rd.fieldnames + ["defensefinder_original_id", "id_match"]
    missing = [g["hit_id"] for g in genes if g["hit_id"] not in m]
    if missing:
        sys.exit(f"ERROR: genes.tsv ids not in {prt}: {missing[:10]}")
    for g in genes:
        orig = g["hit_id"]
        g.update({k: remap_cell(v) for k, v in g.items()})
        g["defensefinder_original_id"], g["id_match"] = orig, m[orig][1]
        if "hit_pos" in g and m[orig][1] != "none":
            g["hit_pos"] = m[orig][0].rsplit("_", 1)[1]
    with open(out(genes_f), "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(genes)

    with open(systems_f, newline="") as fi:
        rd = csv.DictReader(fi, delimiter="\t")
        systems = [{k: remap_cell(v) for k, v in r.items()} for r in rd]
        cols = rd.fieldnames
    with open(out(systems_f), "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(systems)

    with open(out(prt), "w") as fo:
        for pid, v in df.items():
            fo.write(f">{m[pid][0]} # {v[5]}\n{v[4]}\n")

    in_genes = {g["defensefinder_original_id"] for g in genes}
    with open(os.path.join(a.outdir, f"{a.prefix}_defensefinder_id_map.tsv"), "w") as fo:
        fo.write("defensefinder_id\tnew_id\tid_match\tsame_sequence\tcontig\tstart\tend\tstrand\tin_defense_finder_genes\n")
        for pid, v in df.items():
            fo.write("\t".join(map(str, [pid, *m[pid], *v[:4], pid in in_genes])) + "\n")

    allc = Counter(v[1] for v in m.values())
    genc = Counter(m[g][1] for g in in_genes)
    print(f"DefenseFinder proteins: {len(df)} -> {dict(allc)}; id changed: {sum(k != v[0] for k, v in m.items())}")
    print(f"proteins in defense_finder_genes.tsv: {len(in_genes)} -> {dict(genc)}; "
          f"id changed: {sum(m[g][0] != g for g in in_genes)}; sequence differs: {sum(not m[g][2] for g in in_genes)}")
    for g in sorted(in_genes, key=lambda x: (x.rsplit('_', 1)[0], int(x.rsplit('_', 1)[1]))):
        if m[g][0] != g or not m[g][2]:
            print(f"  {g:>20} -> {m[g][0]:<20} {m[g][1]:<16} same_sequence={m[g][2]}")
    print("wrote", a.outdir)


if __name__ == "__main__":
    main()
