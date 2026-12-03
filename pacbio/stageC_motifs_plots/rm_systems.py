#!/usr/bin/env python3
"""Complete R-M systems: every MTase / REase from steps 19-20 that has other R-M proteins, with the domains and
REBASE-based motif identification of ALL proteins of the system (added 2026-11-09; pipeline step 21, the last step).

Systems
  Nodes are R-M proteins: the MTases and REases of steps 19-20 (rm_domains.py *_mtase_proteins.tsv,
  *_rease_proteins.tsv), specificity subunits (MicrobeMod SP genes, PADLOC Specificity_*, DefenseFinder *_S_*, any
  protein with a Pfam Methylase_S domain), and every other member of a tool's system that holds one of them.
  Two proteins are in one system when
    * a tool groups them: the same MicrobeMod operon / singleton group, PADLOC system or DefenseFinder system, or
    * they are neighbours: R-M proteins (MTase, REase or specificity subunit) at most --neighbour genes apart
      (default 3) on the same contig and strand, even if no tool links them.
  Systems = connected groups with >= 2 proteins and >= 1 MTase or REase (MTase-only groups included).
Per protein (all members, also partners such as specificity subunits that are in neither results folder)
  the same analysis as rm_domains.py: Pfam 37 + MicrobeMod R-M HMM domains, pieces (overlapping domains merged,
  unannotated stretches >= 100 aa), BLASTP of every piece against REBASE: best hit + best motif-bearing hit.
Outputs (--outdir): <prefix>_rm_systems.tsv (one row per system), <prefix>_rm_systems_genes.tsv (one row per
protein), <prefix>_rm_systems_pieces_rebase.tsv (one row per piece, with genome coordinates for the gene map),
<prefix>_rm_systems_report.txt. Plot: plot_rm_systems.R.
"""
import argparse
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rm_domains import (annotate_domains, extract_hmms, parse_domtbl, pieces_for, rebase_pieces, run,  # noqa: E402
                        SPEC_PFAM)


def read_genes(path):
    """prodigal protein FASTA (MicrobeMod annotate_rm .faa) -> seqs, {id: (contig, index, start, end, strand)}"""
    seqs, info, name = {}, {}, None
    for line in open(path):
        if line.startswith(">"):
            f = line[1:].split(" # ")
            name = f[0].strip()
            contig, idx = name.rsplit("_", 1)
            info[name] = (contig, int(idx), int(f[1]), int(f[2]), "+" if f[3].strip() == "1" else "-")
            seqs[name] = ""
        else:
            seqs[name] += line.strip().rstrip("*")
    return seqs, info


class DSU:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        self.p[self.find(a)] = self.find(b)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--proteins", required=True); ap.add_argument("--mm-rm-genes", required=True)
    ap.add_argument("--mm-resolved-hits", required=True); ap.add_argument("--padloc-csv"); ap.add_argument("--df-genes")
    ap.add_argument("--mtase-proteins", required=True); ap.add_argument("--rease-proteins", required=True)
    ap.add_argument("--pfam", required=True); ap.add_argument("--rebase-db", required=True)
    ap.add_argument("--outdir", required=True); ap.add_argument("--prefix", required=True)
    ap.add_argument("--threads", type=int, default=8); ap.add_argument("--neighbour", type=int, default=3)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    tmp = os.path.join(a.outdir, "tmp"); os.makedirs(tmp, exist_ok=True)
    out = lambda n: os.path.join(a.outdir, f"{a.prefix}_{n}")
    seqs, info = read_genes(a.proteins)

    roles, found, groups = {}, {}, {}      # protein -> set(roles), set(evidence); group key -> members
    def role(p, r, why):
        if p in seqs:
            roles.setdefault(p, set()).add(r); found.setdefault(p, set()).add(why)
    for path, r in ((a.mtase_proteins, "MTase"), (a.rease_proteins, "REase")):
        for row in csv.DictReader(open(path), delimiter="\t"):
            role(row["protein"], r, f"{r} (step {'19' if r == 'MTase' else '20'})")
    for row in csv.DictReader(open(a.mm_rm_genes), delimiter="\t"):
        groups.setdefault(f"MicrobeMod {row['Operon']}", set()).add(row["Gene"])
        if row["Gene type"] == "SP":
            role(row["Gene"], "specificity", f"MicrobeMod {row['System Type']} SP")
    if a.padloc_csv and os.path.exists(a.padloc_csv):
        for row in csv.DictReader(open(a.padloc_csv)):
            groups.setdefault(f"PADLOC system {row['system.number']} ({row['system']})", set()).add(row["target.name"])
            if "specificity" in (row.get("protein.name") or "").lower():
                role(row["target.name"], "specificity", f"PADLOC {row['protein.name']}")
    if a.df_genes and os.path.exists(a.df_genes):
        for row in csv.DictReader(open(a.df_genes), delimiter="\t"):
            groups.setdefault(f"DefenseFinder {row['sys_id']}", set()).add(row["hit_id"])
            if re.search(r"_S_\d|specificity", row.get("gene_name", ""), re.I):
                role(row["hit_id"], "specificity", f"DefenseFinder {row['gene_name']}")
    hmm = os.path.join(tmp, "methylase_s.hmm")
    extract_hmms(a.pfam, SPEC_PFAM, hmm)
    run(["hmmsearch", "--cpu", str(a.threads), "--cut_ga", "-o", os.devnull, "--domtblout",
         os.path.join(tmp, "genome_methylase_s.dom"), hmm, a.proteins])
    for d in parse_domtbl(os.path.join(tmp, "genome_methylase_s.dom"), scan=False):
        role(d["protein"], "specificity", f"Pfam {d['domain']}")

    # ---- systems -------------------------------------------------------------------------------------------------
    dsu, link = DSU(), {}
    rm = set(roles)
    for key, members in groups.items():
        members = [m for m in members if m in seqs]
        if not any(m in rm for m in members):
            continue
        for m in members:
            dsu.find(m)
            if m not in roles:
                roles[m] = {"other"}; found.setdefault(m, set()).add(f"member of {key}")
        for x, y in zip(members, members[1:]):
            dsu.union(x, y)
        if len(members) > 1:
            for m in members:
                link.setdefault(m, set()).add(key)
    by_pos = sorted(rm, key=lambda p: (info[p][0], info[p][1]))
    for i, x in enumerate(by_pos):
        dsu.find(x)
        for y in by_pos[i + 1:]:
            cx, ix, _, _, sx = info[x]; cy, iy, _, _, sy = info[y]
            if cy != cx or iy - ix > a.neighbour:
                break
            if sx == sy:
                dsu.union(x, y)
                link.setdefault(x, set()).add(f"neighbour of {y}"); link.setdefault(y, set()).add(f"neighbour of {x}")
    comps = {}
    for p in roles:
        comps.setdefault(dsu.find(p), set()).add(p)
    systems = [sorted(c, key=lambda p: (info[p][0], info[p][1])) for c in comps.values()
               if len(c) >= 2 and any(roles[p] & {"MTase", "REase"} for p in c)]
    systems.sort(key=lambda c: (info[c[0]][0], info[c[0]][1]))
    if not systems:
        print("no MTase/REase with other R-M proteins: nothing to plot")

    # ---- domains + REBASE per member ----------------------------------------------------------------------------
    members = [p for s in systems for p in s]
    doms, by_p = annotate_domains(members, seqs, a.pfam, a.mm_resolved_hits, a.threads, tmp, "rm_system_members") \
        if members else ([], {})
    sys_rows, gene_rows, piece_rows = [], [], []
    mm_type = {r["Gene"]: r["System Type"] for r in csv.DictReader(open(a.mm_rm_genes), delimiter="\t")}
    for k, s in enumerate(systems, 1):
        types = sorted({mm_type[p] for p in s if p in mm_type}) or ["R-M"]
        sid = f"S{k}"
        name = f"{sid}: {'/'.join(types)} {s[0]}..{s[-1].rsplit('_', 1)[1]}"
        has = {r for p in s for r in roles[p]}
        sys_rows.append({"system": sid, "name": name, "proteins": "; ".join(s),
                         "roles": "; ".join(f"{p}={'+'.join(sorted(roles[p]))}" for p in s),
                         "complete": "REase + MTase" if {"REase", "MTase"} <= has else "MTase only" if "MTase" in has else "REase only",
                         "contig": info[s[0]][0], "start": min(info[p][2] for p in s), "end": max(info[p][3] for p in s),
                         "linked_by": "; ".join(sorted({l for p in s for l in link.get(p, set()) if not l.startswith("neighbour")}))
                                      + ("; neighbours" if any(l.startswith("neighbour") for p in s for l in link.get(p, set())) else "")})
        for p in s:
            c, idx, st, en, strand = info[p]
            ds = sorted(by_p.get(p, []), key=lambda d: d["start"])
            gene_rows.append({"system": sid, "system_name": name, "protein": p, "contig": c, "start": st, "end": en,
                              "strand": strand, "length_aa": len(seqs[p]), "role": "+".join(sorted(roles[p])),
                              "found_by": "; ".join(sorted(found.get(p, set()))),
                              "domains": "; ".join(f"{d['domain']} {d['start']}-{d['end']} ({d['source']})" for d in ds)})
            for i, pc in enumerate(pieces_for(len(seqs[p]), [d for d in ds if not d["redundant"]]), 1):
                # amino-acid piece -> genome coordinates (for the gene map)
                if strand == "+":
                    nt0, nt1 = st + (pc["start"] - 1) * 3, min(en, st + pc["end"] * 3 - 1)
                else:
                    nt0, nt1 = max(st, en - pc["end"] * 3 + 1), en - (pc["start"] - 1) * 3
                pc.update({"system": sid, "system_name": name, "protein": p, "piece": i,
                           "length": pc["end"] - pc["start"] + 1, "genome_start": nt0, "genome_end": nt1})
                piece_rows.append(pc)
        # genes inside the system's span that are not R-M proteins: drawn as context only
        c0, i0, i1 = info[s[0]][0], info[s[0]][1], info[s[-1]][1]
        for p, (c, idx, st, en, strand) in info.items():
            if c == c0 and i0 < idx < i1 and p not in s:
                gene_rows.append({"system": sid, "system_name": name, "protein": p, "contig": c, "start": st, "end": en,
                                  "strand": strand, "length_aa": len(seqs[p]), "role": "not R-M", "member": "no"})
    for gr in gene_rows:
        gr.setdefault("member", "yes")
    gene_rows.sort(key=lambda r: (r["system"], r["start"]))
    rebase_pieces(piece_rows, seqs, a.rebase_db, a.threads, tmp)

    def write(path, rows, cols):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
            w.writeheader(); w.writerows(rows)
    write(out("rm_systems.tsv"), sys_rows, ["system", "name", "complete", "contig", "start", "end", "proteins", "roles", "linked_by"])
    write(out("rm_systems_genes.tsv"), gene_rows, ["system", "system_name", "protein", "member", "contig", "start", "end",
                                                    "strand", "length_aa", "role", "found_by", "domains"])
    write(out("rm_systems_pieces_rebase.tsv"), piece_rows,
          ["system", "system_name", "protein", "piece", "label", "class", "start", "end", "length", "genome_start",
           "genome_end", "n_rebase_hits", "best_hit", "best_pident", "best_qcov", "best_evalue", "best_description",
           "best_methylation", "best_motif", "best_motif_hit", "motif_pident", "motif_qcov", "motif_methylation",
           "motif", "n_motif_hits", "distinct_motifs"])

    R = [f"R-M systems with more than one R-M protein: {a.prefix}",
         f"grouping: tool systems (MicrobeMod / PADLOC / DefenseFinder) + R-M neighbours <= {a.neighbour} genes, same strand", ""]
    for srow in sys_rows:
        R.append(f"{srow['name']}  [{srow['complete']}]  {srow['contig']}:{srow['start']}-{srow['end']}")
        R.append(f"   linked by: {srow['linked_by']}")
        for g in [g for g in gene_rows if g["system"] == srow["system"] and g["member"] == "yes"]:
            R.append(f"   {g['protein']} {g['start']}-{g['end']} ({g['strand']}) {g['length_aa']} aa  role: {g['role']}")
            for pc in [x for x in piece_rows if x["protein"] == g["protein"]]:
                best = f"{pc['best_hit']} {pc['best_pident']:.1f}%" if pc.get("best_hit") else "no REBASE hit"
                mot = f"; motif {pc['motif']} ({pc['best_motif_hit']} {pc['motif_pident']:.1f}%)" if pc.get("motif") else ""
                R.append(f"      piece {pc['piece']} {pc['start']}-{pc['end']} [{pc['label']}]: best {best}{mot}")
        R.append("")
    open(out("rm_systems_report.txt"), "w").write("\n".join(R) + "\n")
    print("\n".join(R))


if __name__ == "__main__":
    main()
