#!/usr/bin/env python3
"""BLASTP DefenseFinder + PADLOC defense proteins against REBASE and assign methylation motifs.

Proteins: every protein in a PADLOC call (*_padloc.csv) and every protein in a DefenseFinder
system (*_defense_finder_genes.tsv), deduplicated by protein ID when both tools report the
same sequence.

Hits counted: e-value <= --evalue (blastp), percent identity > --min-pid, query coverage >= --min-qcov.
REBASE headers look like  REBASE:<name>-<description>-<methylation type>-<motif>  (motif may be empty).

Per protein:
  assignment  all distinct non-empty motifs among passing hits, best hit first, joined by "; "
  category    keep     = exactly 1 distinct motif
              check    = 2 or more distinct motifs
              no_motif = no passing hit carries a motif
  motif_kind  methylation        = motifs come from MTase / R-M (non Type IV) REBASE entries
              restriction_target = motifs come from Type IV (modification-dependent) entries, i.e. the
                                   modified site they cut, not a site they methylate
              mixed              = both kinds among the motif hits
  confidence  high = best motif-bearing hit has >= --high-pid identity and >= --high-qcov coverage, else low
"""
import argparse
import os
import subprocess
import sys
from datetime import datetime

import pandas as pd
from Bio import SeqIO

BLAST_COLS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore", "qcovs"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--padloc-csv", required=True)
    p.add_argument("--padloc-faa", required=True, help="PADLOC *_prodigal.faa")
    p.add_argument("--df-genes", required=True, help="DefenseFinder *_defense_finder_genes.tsv")
    p.add_argument("--df-prt", required=True, help="DefenseFinder *.prt protein file")
    p.add_argument("--rebase-db", required=True, help="BLAST protein DB (all_rebase_proteins.faa)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--prefix", required=True)
    p.add_argument("--evalue", type=float, default=1e-5)
    p.add_argument("--min-pid", type=float, default=50.0)
    p.add_argument("--min-qcov", type=float, default=50.0)
    p.add_argument("--max-target-seqs", type=int, default=500)
    p.add_argument("--high-pid", type=float, default=90.0)
    p.add_argument("--high-qcov", type=float, default=80.0)
    p.add_argument("--threads", type=int, default=4)
    return p.parse_args()


def load_padloc(path):
    df = pd.read_csv(path, dtype=str)
    df = df[df["system"] != "system"]  # drop repeated header rows, if any
    df = df.rename(columns={"target.name": "protein_id"})
    return (df.groupby("protein_id", sort=False)
              .agg(padloc_system=("system", lambda s: "; ".join(dict.fromkeys(s))),
                   padloc_system_number=("system.number", lambda s: "; ".join(dict.fromkeys(s))),
                   padloc_protein_name=("protein.name", lambda s: "; ".join(dict.fromkeys(s))))
              .reset_index())


def load_defensefinder(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    df = df.rename(columns={"hit_id": "protein_id"})
    agg = {"df_sys_id": ("sys_id", lambda s: "; ".join(dict.fromkeys(s))),
           "df_gene_name": ("gene_name", lambda s: "; ".join(dict.fromkeys(s)))}
    for col in ("type", "subtype"):
        if col in df.columns:
            agg["df_" + col] = (col, lambda s: "; ".join(dict.fromkeys(s)))
    return df.groupby("protein_id", sort=False).agg(**agg).reset_index()


def parse_rebase_id(sseqid):
    """REBASE:<name>-<desc>-<meth>-<motif>  ->  (name, desc, meth, motif)"""
    body = sseqid.split(":", 1)[1] if ":" in sseqid else sseqid
    parts = body.split("-")
    name = parts[0]
    motif = parts[-1] if len(parts) >= 4 else ""
    meth = parts[-2] if len(parts) >= 4 else ""
    desc = "-".join(parts[1:-2]) if len(parts) >= 4 else "-".join(parts[1:])
    return name, desc, meth, motif


def main():
    a = parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    out = lambda name: os.path.join(a.outdir, f"{a.prefix}_{name}")

    padloc = load_padloc(a.padloc_csv)
    dfind = load_defensefinder(a.df_genes)
    padloc_seqs = {r.id: str(r.seq).rstrip("*") for r in SeqIO.parse(a.padloc_faa, "fasta")}
    df_seqs = {r.id: str(r.seq).rstrip("*") for r in SeqIO.parse(a.df_prt, "fasta")}

    # PADLOC rows such as CRISPR arrays have no protein; keep only IDs with a sequence
    padloc_no_seq = sorted(set(padloc.protein_id) - set(padloc_seqs))
    padloc = padloc[padloc.protein_id.isin(padloc_seqs)]
    df_no_seq = sorted(set(dfind.protein_id) - set(df_seqs))
    dfind = dfind[dfind.protein_id.isin(df_seqs)]

    # one query per protein; same ID + same sequence in both tools -> one row "both"
    queries = {}
    rows = []
    for pid in dict.fromkeys(list(padloc.protein_id) + list(dfind.protein_id)):
        in_p, in_d = pid in set(padloc.protein_id), pid in set(dfind.protein_id)
        if in_p and in_d and padloc_seqs[pid] != df_seqs[pid]:
            # gene callers disagree on this protein: keep both sequences as separate queries
            for tool, seq in (("padloc", padloc_seqs[pid]), ("defensefinder", df_seqs[pid])):
                queries[f"{pid}|{tool}"] = seq
                rows.append({"query_id": f"{pid}|{tool}", "protein_id": pid, "found_by": tool,
                             "note": "sequence differs between PADLOC and DefenseFinder gene calls"})
            continue
        seq = padloc_seqs[pid] if in_p else df_seqs[pid]
        queries[pid] = seq
        rows.append({"query_id": pid, "protein_id": pid,
                     "found_by": "both" if in_p and in_d else ("padloc" if in_p else "defensefinder"),
                     "note": ""})
    prot = pd.DataFrame(rows)
    prot["protein_length"] = prot.query_id.map(lambda q: len(queries[q]))
    prot = prot.merge(padloc, on="protein_id", how="left").merge(dfind, on="protein_id", how="left")
    # a split row only carries its own tool's annotation
    prot.loc[prot.found_by == "defensefinder", [c for c in padloc.columns if c != "protein_id"]] = pd.NA
    prot.loc[prot.found_by == "padloc", [c for c in dfind.columns if c != "protein_id"]] = pd.NA

    faa = out("query_proteins.faa")
    with open(faa, "w") as fh:
        for q, s in queries.items():
            fh.write(f">{q}\n{s}\n")

    raw = out("rebase_blastp_raw.tsv")
    cmd = ["blastp", "-query", faa, "-db", a.rebase_db, "-evalue", str(a.evalue),
           "-max_target_seqs", str(a.max_target_seqs), "-num_threads", str(a.threads),
           "-outfmt", "6 " + " ".join(BLAST_COLS), "-out", raw]
    print("Running:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)

    hits = pd.read_csv(raw, sep="\t", names=BLAST_COLS)
    # several HSPs per query/subject pair: keep the best-scoring one
    hits = hits.sort_values("bitscore", ascending=False).drop_duplicates(["qseqid", "sseqid"])
    parsed = hits.sseqid.map(parse_rebase_id)
    hits["rebase_name"] = parsed.str[0]
    hits["rebase_description"] = parsed.str[1]
    hits["rebase_methylation"] = parsed.str[2]
    hits["rebase_motif"] = parsed.str[3]
    hits["motif_kind"] = hits.rebase_description.str.contains("Type_IV", case=False).map(
        {True: "restriction_target", False: "methylation"})
    hits.loc[hits.rebase_motif == "", "motif_kind"] = ""
    hits["passes_filter"] = (hits.evalue <= a.evalue) & (hits.pident > a.min_pid) & (hits.qcovs >= a.min_qcov)
    hits.to_csv(out("rebase_blastp_hits.tsv"), sep="\t", index=False)
    good = hits[hits.passes_filter].sort_values(["qseqid", "bitscore"], ascending=[True, False])

    def summarise(g):
        motif_hits = g[g.rebase_motif != ""]
        motifs = list(dict.fromkeys(motif_hits.rebase_motif))  # distinct, best hit first
        best = g.iloc[0]
        kinds = set(motif_hits.motif_kind)
        top_m = motif_hits.iloc[0] if len(motif_hits) else None
        return pd.Series({
            "n_hits_passing": len(g),
            "n_hits_with_motif": len(motif_hits),
            "n_distinct_motifs": len(motifs),
            "best_hit": best.rebase_name,
            "best_hit_pident": best.pident,
            "best_hit_qcov": best.qcovs,
            "best_hit_evalue": best.evalue,
            "best_hit_methylation": best.rebase_methylation,
            "best_hit_motif": best.rebase_motif,
            "assignment": "; ".join(motifs),
            "motif_kind": "" if not kinds else (kinds.pop() if len(kinds) == 1 else "mixed"),
            "best_motif_hit": "" if top_m is None else top_m.rebase_name,
            "best_motif_hit_pident": pd.NA if top_m is None else top_m.pident,
            "best_motif_hit_qcov": pd.NA if top_m is None else top_m.qcovs,
            "confidence": "" if top_m is None else
                ("high" if top_m.pident >= a.high_pid and top_m.qcovs >= a.high_qcov else "low"),
            "assignment_hits": "; ".join(
                f"{r.rebase_motif} ({r.rebase_name}, {r.pident:.1f}% id, {r.rebase_methylation or 'NA'})"
                for r in motif_hits.itertuples()),
        })

    summary = pd.DataFrame([summarise(g).rename(q) for q, g in good.groupby("qseqid", sort=False)])
    summary = summary.rename_axis("qseqid").reset_index() if len(summary) else pd.DataFrame(columns=["qseqid"])
    res = prot.merge(summary, left_on="query_id", right_on="qseqid", how="left").drop(columns="qseqid")
    for c in ("n_hits_passing", "n_hits_with_motif", "n_distinct_motifs"):
        res[c] = res[c].fillna(0).astype(int)
    for c in ("assignment", "motif_kind", "confidence", "best_motif_hit"):
        res[c] = res[c].fillna("")
    res["category"] = res.n_distinct_motifs.map(lambda n: "keep" if n == 1 else ("check" if n >= 2 else "no_motif"))
    res = res.sort_values("protein_id", key=lambda s: s.str.extract(r"(\d+)$")[0].astype(float))
    res.to_csv(out("rebase_motif_assignment.tsv"), sep="\t", index=False)

    with open(out("run_info.txt"), "w") as fh:
        blast_ver = subprocess.run(["blastp", "-version"], capture_output=True, text=True).stdout.splitlines()[0]
        fh.write(f"date: {datetime.now().isoformat(timespec='seconds')}\n{blast_ver}\n")
        fh.write(f"rebase_db: {a.rebase_db} (modified {datetime.fromtimestamp(os.path.getmtime(a.rebase_db)).date()})\n")
        fh.write(f"filters: evalue<={a.evalue}, pident>{a.min_pid}, qcovs>={a.min_qcov}, max_target_seqs={a.max_target_seqs}\n")
        fh.write("category: keep = 1 distinct motif; check = >=2 distinct motifs; no_motif = none\n")
        fh.write("motif_kind: restriction_target if the REBASE description says Type_IV, else methylation\n")
        fh.write(f"confidence: high if best motif hit pident>={a.high_pid} and qcovs>={a.high_qcov}, else low\n")
        for k in ("padloc_csv", "padloc_faa", "df_genes", "df_prt"):
            fh.write(f"{k}: {getattr(a, k)}\n")
        fh.write(f"padloc entries without a protein (skipped): {', '.join(padloc_no_seq) or 'none'}\n")
        fh.write(f"defensefinder entries without a protein (skipped): {', '.join(df_no_seq) or 'none'}\n")
        fh.write(f"proteins: {len(res)} ({res.found_by.value_counts().to_dict()})\n")
        fh.write(f"categories: {res.category.value_counts().to_dict()}\n")
        fh.write(f"motif_kind: {res.motif_kind.replace('', 'none').value_counts().to_dict()}\n")
        fh.write(f"confidence: {res.confidence.replace('', 'none').value_counts().to_dict()}\n")

    print(open(out("run_info.txt")).read())
    cols = ["protein_id", "found_by", "padloc_system", "df_subtype", "n_hits_passing", "assignment",
            "category", "motif_kind", "best_motif_hit", "best_motif_hit_pident", "confidence"]
    with pd.option_context("display.width", 300, "display.max_colwidth", 60, "display.max_rows", 500):
        print(res[[c for c in cols if c in res.columns]].to_string(index=False))
        mk = good[good.rebase_motif != ""].groupby(["qseqid", "motif_kind"]).rebase_description.agg(
            lambda s: "; ".join(list(dict.fromkeys(s))[:3]))
        print("\nREBASE descriptions behind each motif_kind (first 3):")
        print(mk.to_string())


if __name__ == "__main__":
    sys.exit(main())
