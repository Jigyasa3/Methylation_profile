#!/usr/bin/env python3
"""Compare the REBASE motifs of PADLOC- and DefenseFinder-called proteins with MicrobeMod annotate_rm motifs,
protein by protein.

Inputs: *_defensefinder_padloc_rebase_motifs_per_protein.csv (defensefinder_padloc_rebase_motif_filter.R),
MicrobeMod *.rm.genes.tsv and its *.faa (prodigal proteins, for coordinates), and the PADLOC *_prodigal.faa
and DefenseFinder *.prt (to confirm a shared id really is the same gene in each gene call).
DefenseFinder files must use the PADLOC/MicrobeMod gene ids: pass the remap_defensefinder_ids.py output
whenever DefenseFinder's own gene call numbered the genes differently (JMH).

Output: one TSV, column `section`:
  shared          protein in both tables  -> result: match / match_best_motif / agree_no_motif / mismatch
  microbemod_only protein only in MicrobeMod, with the reason it is not in the PADLOC/DefenseFinder table
  tool_only       protein only in the PADLOC/DefenseFinder table
  motif_summary   distinct motifs, once per `tool`:
                    padloc+defensefinder  every protein in the PADLOC/DefenseFinder table
                    padloc                proteins PADLOC marked motif-informative (informative_by padloc/both)
                    defensefinder         proteins DefenseFinder marked motif-informative (defensefinder/both)
                  result: shared / microbemod_only / tool_only, and check_alternatives (the extra motifs of
                  'check' proteins that are not already counted). The tool side uses each protein's first =
                  best motif.

Protein rows show both tools' calls side by side: found_by and informative_by (padloc / defensefinder / both),
padloc_system + padloc_protein, df_subtype + df_gene_name. The tool_* columns are the REBASE result, which
belongs to the protein, so it is the same whichever tool called it.
"""
import argparse
import re

import pandas as pd
from Bio import SeqIO

# subunits that set the recognition site, per tool (as in defensefinder_padloc_rebase_motif_filter.R,
# without Type IV, which cuts modified DNA, and BREX/DISARM, which MicrobeMod does not annotate)
PADLOC_SPECIFICITY = {"Specificity_I", "MTase_II", "REase_II", "MTase_III", "REase_MTase_IIG"}
DF_SPECIFICITY = re.compile(r"RM__Type_I_S_|RM_Type_II__Type_II_(REase|MTases)|RM_Type_III__Type_III_MTases"
                            r"|RM_Type_IIG__")
TOOL_COLS = ["found_by", "informative_by", "padloc_system", "padloc_protein", "df_subtype", "df_gene_name"]


def proteins(faa):
    """id -> (sequence, start, end, strand); no coordinates when the header has none (PADLOC .faa)."""
    out = {}
    for r in SeqIO.parse(faa, "fasta"):
        f = r.description.split(" # ")
        seq = str(r.seq).rstrip("*")
        out[r.id] = (seq, int(f[1]), int(f[2]), "+" if f[3].strip() == "1" else "-") if len(f) >= 4 \
            else (seq, None, None, "")
    return out


def gene_key(g):
    """contig_12_345 -> by contig (natural order), then gene number within the contig."""
    ctg, n = g.rsplit("_", 1)
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", ctg)], int(n)


def same_stop(x, y):
    return x[3] == y[3] and (x[2] == y[2] if x[3] == "+" else x[1] == y[1])


def specificity_subunit(q):
    return q.padloc_protein in PADLOC_SPECIFICITY or bool(DF_SPECIFICITY.search(q.df_gene_name))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tool-motifs", required=True,
                   help="*_defensefinder_padloc_rebase_motifs_per_protein.csv")
    p.add_argument("--padloc-faa", required=True)
    p.add_argument("--df-prt", required=True)
    p.add_argument("--mm-rm-genes", required=True)
    p.add_argument("--mm-faa", required=True)
    p.add_argument("--df-genes")
    p.add_argument("--out", required=True)
    a = p.parse_args()

    pp = pd.read_csv(a.tool_motifs, dtype=str).fillna("")
    mm = pd.read_csv(a.mm_rm_genes, sep="\t").fillna("")
    # fix: MicrobeMod lists a fused protein once per domain (E. lenta contig_1_1069: Type I MT and SP rows,
    # same operon/homolog); mm.loc[g] then returns a frame. Keep one row per gene, gene types joined ("MT/SP").
    if mm["Gene"].duplicated().any():
        gtype = mm.groupby("Gene", sort=False)["Gene type"].agg(lambda s: "/".join(dict.fromkeys(s)))
        mm = mm.drop_duplicates("Gene").assign(**{"Gene type": lambda d: d["Gene"].map(gtype)})
    mseq, pseq, dseq = proteins(a.mm_faa), proteins(a.padloc_faa), proteins(a.df_prt)
    df_gene_of = dict(pd.read_csv(a.df_genes, sep="\t")[["hit_id", "gene_name"]].values) if a.df_genes else {}

    # a shared id must be the same gene in every gene call that reports it
    df_note = {}
    for g in set(pp["protein_id"]) & set(mm["Gene"]):
        found_by = pp.loc[pp.protein_id == g, "found_by"].iloc[0]
        if found_by in ("padloc", "both"):
            assert pseq[g][0] == mseq[g][0], f"{g}: PADLOC and MicrobeMod proteins differ"
        if found_by in ("defensefinder", "both") and dseq[g][0] != mseq[g][0]:
            assert same_stop(dseq[g], mseq[g]), f"{g}: DefenseFinder and MicrobeMod proteins are different genes"
            df_note[g] = (f"DefenseFinder gene call uses another start codon ({dseq[g][1]}-{dseq[g][2]} vs "
                          f"{mseq[g][1]}-{mseq[g][2]})")

    pp = pp.set_index("protein_id")
    mm = mm.set_index("Gene")
    best = {g: r.assignment.split("; ")[0] if r.assignment else "" for g, r in pp.iterrows()}
    mm_operon_genes = mm.groupby("Operon").groups

    rows = []
    for g in sorted(set(pp.index) | set(mm.index), key=gene_key):
        pos = mseq.get(g) or (dseq[g] if g in dseq and dseq[g][1] is not None else pseq.get(g))
        r = {"protein_id": g, "start": pos[1], "end": pos[2], "strand": pos[3]}
        if g in pp.index:
            q = pp.loc[g]
            r.update({c: q[c] for c in TOOL_COLS},
                     tool_assignment=q.assignment, tool_category=q.category, tool_motif_kind=q.motif_kind,
                     tool_best_motif=best[g])
        if g in mm.index:
            m = mm.loc[g]
            r.update(microbemod_system=m["System Type"], microbemod_gene_type=m["Gene type"],
                     microbemod_operon=m.Operon, microbemod_rebase_homolog=m["REBASE homolog"],
                     microbemod_methylation=m["Homolog methylation"] or m["Predicted methylation"],
                     microbemod_motif=m["Homolog motif"])
        if g in pp.index and g in mm.index:
            r["section"] = "shared"
            mmm, pm = r["microbemod_motif"], r["tool_best_motif"]
            if not mmm and not pm:
                r["result"] = "agree_no_motif"
            elif mmm == pm:
                r["result"] = "match" if r["tool_category"] == "keep" else "match_best_motif"
            else:
                r["result"] = "mismatch"
            if g in df_note:
                r["note"] = df_note[g]
        elif g in mm.index:
            r["section"] = "microbemod_only"
            # MicrobeMod operons can join neighbouring systems (e.g. McrBC + Mrr + EcoKI), so require the same R-M type
            same_op = [x for x in mm_operon_genes[r["microbemod_operon"]]
                       if x in pp.index and x != g and mm.loc[x, "System Type"] == r["microbemod_system"]
                       and specificity_subunit(pp.loc[x])]
            if same_op:
                r["note"] = (f"same system as {', '.join(same_op)} (in the PADLOC/DefenseFinder table); "
                             "only the specificity-determining subunit is used")
            else:
                why = "not motif-informative for PADLOC or DefenseFinder"
                if r["microbemod_gene_type"] == "MT":
                    why += " (orphan MTase)"
                if g in df_gene_of:
                    why += f"; called by DefenseFinder as {df_gene_of[g]}"
                r["note"] = why
        else:
            r["section"] = "tool_only"
        rows.append(r)
    prot = pd.DataFrame(rows)

    mm_motifs = set(mm["Homolog motif"]) - {""}
    mm_motif_of = dict(zip(mm.index, mm["Homolog motif"]))
    all_motifs = {g: set(s.split("; ")) - {""} for g, s in zip(pp.index, pp.assignment)}
    summ = []
    for tool in ("padloc+defensefinder", "padloc", "defensefinder"):
        genes_t = [g for g in pp.index if tool == "padloc+defensefinder" or pp.loc[g, "informative_by"] in (tool, "both")]
        t_best = {best[g] for g in genes_t} - {""}
        t_alt = {x for g in genes_t for x in all_motifs[g]} - t_best - mm_motifs
        for label, motifs in (("shared", mm_motifs & t_best), ("microbemod_only", mm_motifs - t_best),
                              ("tool_only", t_best - mm_motifs), ("check_alternatives", t_alt)):
            if label == "check_alternatives":
                genes = [g for g in genes_t if all_motifs[g] & motifs]
            else:
                genes = [g for g in mm.index if mm_motif_of[g] in motifs] + [g for g in genes_t if best[g] in motifs]
            summ.append({"section": "motif_summary", "tool": tool, "result": label, "n_motifs": len(motifs),
                         "motifs": "; ".join(sorted(motifs)),
                         "proteins": "; ".join(sorted(set(genes), key=gene_key))})
    out = pd.concat([prot, pd.DataFrame(summ)], ignore_index=True)
    for c in ("note", "result") + tuple(TOOL_COLS):
        if c not in out.columns:
            out[c] = pd.NA
    first = ["section", "tool", "protein_id", "start", "end", "strand", "result", "note"] + TOOL_COLS
    out = out[first + [c for c in out.columns if c not in first]]
    for c in ("start", "end", "n_motifs"):
        out[c] = out[c].astype("Int64")
    out.to_csv(a.out, sep="\t", index=False)

    with pd.option_context("display.width", 250, "display.max_colwidth", 50, "display.max_columns", 40):
        for s in ("shared", "microbemod_only", "tool_only"):
            t = out[out.section == s].dropna(axis=1, how="all")
            print(f"\n== {s}: {len(t)} proteins ==")
            if len(t):
                print(t.drop(columns="section").to_string(index=False))
        print("\n== motif_summary ==")
        print(out[out.section == "motif_summary"][["tool", "result", "n_motifs", "motifs", "proteins"]]
              .to_string(index=False))
    print("\nwrote", a.out)


if __name__ == "__main__":
    main()
