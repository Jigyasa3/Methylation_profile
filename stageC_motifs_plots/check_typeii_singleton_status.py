#!/usr/bin/env python3
"""Sanity check of the inputs and REBASE step of the defense-motifs pipeline, for one genome
(first written for the E. coli MG1655 smoke test; used per sample, e.g. JMH and DIK, since 2026-10-08).

Recomputes each step independently from the raw files and compares with what the pipeline wrote:
  1. PADLOC: raw *_padloc.csv vs the complete-systems filter used by the pipeline
  2. DefenseFinder: *_defense_finder_genes.tsv vs *_systems.tsv
  3. Protein identity across the three gene calls (PADLOC prodigal .faa, DefenseFinder .prt, MicrobeMod .faa)
  4. REBASE BLAST query set: every PADLOC + DefenseFinder protein present, with the right sequence
  5. BLAST hits: passes_filter recomputed from evalue / pident / qcovs; 500-hit cap
  6. Per-protein table recomputed from the passing hits (counts, motifs, category, confidence)
  7. RM_Type_II across the three methods (MicrobeMod annotate_rm, PADLOC, DefenseFinder):
     which calls Singleton vs operon/system, recomputing MicrobeMod's own operon rule
Standard library only. Writes <outdir>/[<prefix>_]sanity_check_report.txt and [<prefix>_]rm_type_II_by_method.tsv
(--prefix keeps genomes from overwriting each other when several share one outdir).
With --df-id-map (step 5b, remap_defensefinder_ids.py) DefenseFinder's own gene call may differ from
PADLOC/MicrobeMod: check 3 then accepts start-codon differences of remapped genes and checks that every
DefenseFinder defense gene has a PADLOC/MicrobeMod counterpart instead of requiring equal protein counts.
Exit code 0 = no problems found.
"""
import argparse
import csv
import os
import re
import sys
from collections import Counter, defaultdict

EVALUE_MAX, PIDENT_MIN, QCOV_MIN, HIGH_PID, HIGH_QCOV, MAX_TARGETS = 1e-5, 50.0, 50.0, 90.0, 80.0, 500


def read_csv(path, delim=","):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter=delim))


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).rstrip("*")
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf).rstrip("*")
    return seqs


def gene_num(pid):
    return int(pid.rsplit("_", 1)[1])


def contig_of(pid):
    return pid.rsplit("_", 1)[0].removeprefix("DFonly-")


def gene_key(pid):
    """contig (natural order), then gene number: prodigal numbers genes per contig"""
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", contig_of(pid))], gene_num(pid)


class Report:
    def __init__(self):
        self.lines, self.problems = [], []

    def __call__(self, s=""):
        self.lines.append(s)
        print(s)

    def check(self, ok, msg):
        self(("  OK    " if ok else "  FAIL  ") + msg)
        if not ok:
            self.problems.append(msg)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("padloc-csv", "padloc-filtered", "padloc-faa", "df-genes", "df-systems", "df-prt", "mm-rm-genes",
              "mm-faa", "query-faa", "hits", "per-protein", "outdir"):
        ap.add_argument("--" + a, required=True)
    ap.add_argument("--prefix", default="", help="prefix for the two output files, e.g. ecoli_MG1655")
    ap.add_argument("--df-id-map", help="step 5b <prefix>_defensefinder_id_map.tsv, when DefenseFinder ids were remapped")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    out_path = lambda name: os.path.join(a.outdir, f"{a.prefix}_{name}" if a.prefix else name)
    R = Report()

    pad = read_csv(a.padloc_csv)
    padf = read_csv(a.padloc_filtered)
    dfg = read_csv(a.df_genes, "\t")
    dfs = read_csv(a.df_systems, "\t")
    mm = read_csv(a.mm_rm_genes, "\t")
    faa_pad, faa_df, faa_mm, faa_q = read_fasta(a.padloc_faa), read_fasta(a.df_prt), read_fasta(a.mm_faa), read_fasta(a.query_faa)
    hits = read_csv(a.hits, "\t")
    per = read_csv(a.per_protein)
    idmap = {r["new_id"]: r for r in read_csv(a.df_id_map, "\t")} if a.df_id_map else {}

    # ---- 1. PADLOC ---------------------------------------------------------------------------
    R("1. PADLOC")
    R(f"  raw: {len(pad)} proteins in {len({r['system.number'] for r in pad})} systems: "
      + ", ".join(f"{k} x{v}" for k, v in sorted(Counter(r['system'] for r in {r['system.number']: r for r in pad}.values()).items())))
    raw_ids, filt_ids = {r["target.name"] for r in pad}, {r["target.name"] for r in padf}
    dropped = sorted(raw_ids - filt_ids, key=gene_key)
    R(f"  complete-systems filter kept {len(filt_ids)}, dropped {len(dropped)}: "
      + ", ".join(f"{p} ({next(r['system'] for r in pad if r['target.name'] == p)})" for p in dropped))
    R.check(filt_ids <= raw_ids, "filtered proteins are a subset of the raw PADLOC calls")
    # the step-6 filter drops incomplete systems (same regex as filter_padloc_complete_systems.R) and
    # CRISPR-Cas without a nearby array (PADLOC was run without CRISPR array detection); nothing else
    incomplete = re.compile(r"_other$|_partial|incomplete|_degraded|adaptation", re.I)
    sys_of = {p: next(r['system'] for r in pad if r['target.name'] == p) for p in dropped}
    n_inc = sum(bool(incomplete.search(s)) for s in sys_of.values())
    n_cas = sum(s.startswith(("cas_", "CRISPR")) and not incomplete.search(s) for s in sys_of.values())
    R(f"  dropped: {n_cas} CRISPR-Cas (no CRISPR array called), {n_inc} incomplete-system rows (_other/_partial/...)")
    R.check(n_cas + n_inc == len(dropped), "only CRISPR-Cas rows and incomplete systems were dropped")
    R.check(all(p in faa_pad for p in raw_ids), "every PADLOC protein id is in the PADLOC prodigal .faa")
    R.check(all(r["completeness"] == "complete" for r in padf), "filtered table: all rows completeness == complete")

    # ---- 2. DefenseFinder --------------------------------------------------------------------
    R("\n2. DefenseFinder")
    in_sys = {p for s in dfs for p in s["protein_in_syst"].split(",")}
    gene_ids = {g["hit_id"] for g in dfg}
    R(f"  {len(dfs)} systems, {len(gene_ids)} genes: " + ", ".join(f"{s['subtype']}" for s in dfs))
    R.check(gene_ids == in_sys, "genes.tsv proteins == proteins listed in systems.tsv")
    R.check(all(p in faa_df for p in gene_ids), "every DefenseFinder protein id is in the DefenseFinder .prt")
    R.check(all(int(s["genes_count"]) == len(s["protein_in_syst"].split(",")) for s in dfs), "systems.tsv genes_count matches its protein list")

    # ---- 3. same id = same protein across gene callers ---------------------------------------
    R("\n3. Protein identity across gene calls (PADLOC prodigal / DefenseFinder .prt / MicrobeMod .faa)")
    ids = sorted(raw_ids | gene_ids | {g["Gene"] for g in mm}, key=gene_key)
    diff = []
    for p in ids:
        s = [d.get(p) for d in (faa_pad, faa_df, faa_mm)]
        present = [x for x in s if x is not None]
        if len(set(present)) > 1:
            diff.append(p)
    R(f"  {len(ids)} ids checked (all PADLOC, DefenseFinder and MicrobeMod RM proteins)")
    restart = [p for p in diff if idmap.get(p, {}).get("id_match") == "same_stop_codon" and faa_pad.get(p) == faa_mm.get(p)]
    if restart:
        R(f"  DefenseFinder chose another start codon (same stop codon; id remapped in step 5b): {', '.join(restart)}")
    diff = [p for p in diff if p not in restart]
    R.check(not diff, "same id -> identical sequence in every file that has it" + (f"; differ: {diff}" if diff else ""))
    if idmap:
        R(f"  DefenseFinder's own gene call: {len(faa_df)} proteins, ids remapped to PADLOC/MicrobeMod in step 5b "
          f"({dict(Counter(v['id_match'] for v in idmap.values()))})")
        R.check(len(faa_pad) == len(faa_mm),
                f"PADLOC and MicrobeMod gene calls have the same protein count ({len(faa_pad)}/{len(faa_mm)})")
        dfonly = sorted(p for p in gene_ids if p.startswith("DFonly-"))
        R.check(not dfonly, "every DefenseFinder defense gene has a PADLOC/MicrobeMod counterpart"
                + (f"; no counterpart: {dfonly}" if dfonly else ""))
    else:
        R.check(len(faa_pad) == len(faa_df) == len(faa_mm),
                f"all three gene calls have the same protein count ({len(faa_pad)}/{len(faa_df)}/{len(faa_mm)})")

    # ---- 4. REBASE query set -----------------------------------------------------------------
    R("\n4. REBASE BLAST query set")
    want = raw_ids | gene_ids
    qids = {q.split("|")[0] for q in faa_q}
    R(f"  query proteins: {len(faa_q)} (PADLOC {len(raw_ids)} + DefenseFinder {len(gene_ids)} - both {len(raw_ids & gene_ids)} = {len(want)})")
    R.check(qids == want, "query set == all PADLOC + DefenseFinder proteins"
            + (f"; missing {sorted(want - qids)}; extra {sorted(qids - want)}" if qids != want else ""))
    def tool_seq(q):  # "<id>|defensefinder" is DefenseFinder's own sequence of a gene the callers disagree on
        pid, _, tool = q.partition("|")
        return faa_df.get(pid) if tool == "defensefinder" else (faa_pad.get(pid) or faa_df.get(pid))
    bad = [q for q in faa_q if faa_q[q] != tool_seq(q)]
    R.check(not bad, "every query sequence equals the tool's protein sequence" + (f"; differ: {bad}" if bad else ""))

    # ---- 5. BLAST hits -----------------------------------------------------------------------
    R("\n5. REBASE BLAST hits")
    by_q = defaultdict(list)
    for h in hits:
        by_q[h["qseqid"].split("|")[0]].append(h)
    R(f"  {len(hits)} hits for {len(by_q)} of {len(want)} query proteins; no hit at all: "
      + ", ".join(sorted(want - set(by_q), key=gene_key)) if want - set(by_q) else f"  {len(hits)} hits, every query has hits")
    wrong_flag = []
    for h in hits:
        exp = float(h["evalue"]) <= EVALUE_MAX and float(h["pident"]) > PIDENT_MIN and float(h["qcovs"]) >= QCOV_MIN
        if exp != (h["passes_filter"] in ("True", "TRUE", "true")):
            wrong_flag.append(h["qseqid"])
    R.check(not wrong_flag, f"passes_filter == (evalue<={EVALUE_MAX} & pident>{PIDENT_MIN} & qcovs>={QCOV_MIN}) for all hits"
            + (f"; wrong for {Counter(wrong_flag)}" if wrong_flag else ""))
    capped = sorted((q for q, v in by_q.items() if len(v) >= MAX_TARGETS), key=gene_key)
    R(f"  proteins at the {MAX_TARGETS}-hit cap (motif list may be incomplete): {len(capped)}: {', '.join(capped)}")
    motif_rate = Counter((h["passes_filter"] in ("True", "TRUE", "true"), bool(h["rebase_motif"])) for h in hits)
    R(f"  hits passing filter: {sum(v for (p, _), v in motif_rate.items() if p)}; of those with a REBASE motif: "
      f"{motif_rate[(True, True)]}")

    # ---- 6. per-protein table ----------------------------------------------------------------
    R("\n6. Per-protein table (recomputed from passing hits)")
    R(f"  {len(per)} motif-informative proteins: " + ", ".join(f"{p['protein_id']} ({p['found_by']})" for p in per))
    cols = ("n_hits_passing", "n_hits_with_motif", "n_distinct_motifs", "assignment", "category", "confidence")
    mism = []
    for p in per:
        hs = sorted((h for h in by_q.get(p["protein_id"], []) if h["passes_filter"] in ("True", "TRUE", "true")),
                    key=lambda h: -float(h["bitscore"]))
        mot = [h for h in hs if h["rebase_motif"]]
        uniq = list(dict.fromkeys(h["rebase_motif"] for h in mot))
        cat = "keep" if len(uniq) == 1 else "check" if len(uniq) >= 2 else "no_motif"
        conf = "" if not mot else ("high" if float(mot[0]["pident"]) >= HIGH_PID and float(mot[0]["qcovs"]) >= HIGH_QCOV else "low")
        exp = {"n_hits_passing": str(len(hs)), "n_hits_with_motif": str(len(mot)), "n_distinct_motifs": str(len(uniq)),
               "assignment": "; ".join(uniq), "category": cat, "confidence": conf}
        for c in cols:
            got = p.get(c, "")
            if c == "assignment":  # same motifs; order among equal-bitscore hits is arbitrary
                same = set(filter(None, got.split("; "))) == set(uniq)
            else:
                same = (got if got != "NA" else "") == exp[c]
            if not same:
                mism.append(f"{p['protein_id']}.{c}: file={got[:60]!r} recomputed={exp[c][:60]!r}")
        R(f"    {p['protein_id']:18} {p['found_by']:13} passing {exp['n_hits_passing']:>3}  motifs {len(uniq)}  "
          f"{cat:8} {conf:4}  {(uniq[0] if uniq else '-')}{' (+%d more)' % (len(uniq) - 1) if len(uniq) > 1 else ''}")
    R.check(not mism, "per-protein counts / assignment / category / confidence match the recomputation"
            + ("".join("\n          " + m for m in mism) if mism else ""))

    # ---- 7. RM_Type_II across the three methods ----------------------------------------------
    R("\n7. RM_Type_II by method: Singleton or not")
    # MicrobeMod's own rule (restriction_modification.py v1.5.1): RM genes on the same contig within 10 genes
    # of the previous one form a
    # group; a group is "RM Operon" if it has an MT and an RE, or any Type IV / IIG / IIM gene; else "Singleton".
    pos = sorted(((contig_of(g["Gene"]), gene_num(g["Gene"]), g) for g in mm), key=lambda x: (x[0], x[1]))
    groups, cur, last = [], [], None
    for c, n, g in pos:
        if last is not None and (c != last[0] or n > last[1] + 10):
            groups.append(cur); cur = []
        cur.append(g); last = (c, n)
    if cur:
        groups.append(cur)
    mm_label = {}
    for grp in groups:
        types = [g["System Type"] + ":" + g["Gene type"] for g in grp]
        oper = any("RM_Type_IV" in t or "IIG" in t or "IIM" in t for t in types) or (
            any("MT" in t for t in types) and any("RE" in t for t in types))
        for g in grp:
            mm_label[g["Gene"]] = ("RM Operon" if oper else "Singleton", [x["Gene"] for x in grp])
    wrong = [g["Gene"] for g in mm if not g["Operon"].startswith(mm_label[g["Gene"]][0])]
    R.check(not wrong, "MicrobeMod's Operon column reproduced with its own rule (10-gene window; MT+RE, or Type IV/IIG/IIM)")

    t2 = sorted({g["Gene"] for g in mm if g["System Type"] == "RM_Type_II"}
                | {r["target.name"] for r in pad if r["system"] in ("RM_type_II", "VSPR", "RM_type_IIG")}
                | {g["hit_id"] for g in dfg if "Type_II" in g["gene_name"] or g.get("type", "") in ("RM_Type_II", "RM_Type_IIG")},
                key=gene_key)
    rows = []
    for p in t2:
        m = next((g for g in mm if g["Gene"] == p), None)
        pr = next((r for r in pad if r["target.name"] == p), None)
        d = next((g for g in dfg if g["hit_id"] == p), None)
        pr_sys = [r for r in pad if pr and r["system.number"] == pr["system.number"]]
        rows.append({
            "protein_id": p,
            "MicrobeMod": (f"{m['Operon']} ({m['System Type']} {m['Gene type']}; group: {', '.join(mm_label[p][1])})" if m else "not called"),
            "MicrobeMod_singleton": "yes" if m and m["Operon"].startswith("Singleton") else ("no" if m else "n/a"),
            "PADLOC": (f"system {pr['system.number']} {pr['system']} ({pr['protein.name']}), {len(pr_sys)} genes: "
                       + ", ".join(f"{r['target.name']} {r['protein.name']}" for r in pr_sys) if pr else "not called"),
            "PADLOC_singleton": "no singleton concept; " + ("part of a %d-gene system" % len(pr_sys) if pr else "not called"),
            "DefenseFinder": (f"{d['sys_id']} {d['gene_name']}" if d else "not called"),
            "DefenseFinder_singleton": "no singleton concept; " + ("in a system" if d else "not called"),
            "REBASE_homolog_MicrobeMod": (f"{m['REBASE homolog']} {m['Homolog motif']}".strip() if m else ""),
            "in_PAD+DF_per_protein": "yes" if any(x["protein_id"] == p for x in per) else "no",
        })
    with open(out_path("rm_type_II_by_method.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["protein_id", "MicrobeMod", "MicrobeMod_singleton", "PADLOC", "PADLOC_singleton",
                                          "DefenseFinder", "DefenseFinder_singleton", "REBASE_homolog_MicrobeMod",
                                          "in_PAD+DF_per_protein"], delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    for r in rows:
        R(f"  {r['protein_id']}")
        R(f"    MicrobeMod    : {r['MicrobeMod']}")
        R(f"    PADLOC        : {r['PADLOC']}")
        R(f"    DefenseFinder : {r['DefenseFinder']}")
        R(f"    REBASE (MM)   : {r['REBASE_homolog_MicrobeMod'] or '-'} | in PAD+DF per-protein table: {r['in_PAD+DF_per_protein']}")
    lone = [r["protein_id"] for r in rows if r["PADLOC_singleton"].endswith("part of a 1-gene system")]
    if not lone:
        R("  Only MicrobeMod has a Singleton/Operon label. PADLOC and DefenseFinder report systems; neither calls a")
        R("  stand-alone Type II system here. The plot label 'RM_Type_II (Singleton)' comes from MicrobeMod's Operon column.")
    else:
        R("  Only MicrobeMod has a Singleton/Operon label. PADLOC and DefenseFinder report systems; PADLOC calls")
        R(f"  1-gene Type II systems here: {', '.join(lone)}. The plot label 'RM_Type_II (Singleton)' comes from MicrobeMod's Operon column.")

    R("\nRESULT: " + ("NO PROBLEMS" if not R.problems else f"{len(R.problems)} PROBLEM(S): " + " | ".join(p.split(';')[0] for p in R.problems)))
    with open(out_path("sanity_check_report.txt"), "w") as f:
        f.write("\n".join(R.lines) + "\n")
    return 0 if not R.problems else 1


if __name__ == "__main__":
    sys.exit(main())
