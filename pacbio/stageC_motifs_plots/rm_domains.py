#!/usr/bin/env python3
"""Domain architecture of every DNA methyltransferase (--enzyme mtase, pipeline step 19) or restriction
endonuclease (--enzyme rease, step 20) in the genome, and a per-domain REBASE search (added 2026-11-09).
(Generalised from mtase_domains.py; the MTase run and its outputs are unchanged.)

Questions answered
  a) which domains does each enzyme carry besides its MTase / REase domain (plotted by plot_rm_domains.R)
  i) which enzymes have more than one kind of domain
  ii) for every enzyme, does each domain (and each long unannotated stretch) match a known REBASE protein:
      BLASTP per piece, best hit noted

MTase set ("all genome MTases")
  * MicrobeMod annotate_rm genes of Gene type MT (and any whose HMM is an MTase family)
  * PADLOC / DefenseFinder proteins whose name looks like an MTase (MTase, methyltransferase, HsdM, PglX, DrmM...)
  * any protein with a Pfam DNA-MTase catalytic domain (MTASE_PFAM below; Pfam gathering cut-offs), which also
    catches MTases outside R-M / defence loci
REase set ("R-M tools + REase-specific Pfam families + MTases with a nuclease/helicase domain")
  * MicrobeMod annotate_rm genes of Gene type RE (and any whose HMM is a REase family)
  * PADLOC / DefenseFinder proteins whose name looks like a REase (REase, HsdR, Res, restriction, McrB/C, Mrr)
  * any protein with a REase-specific Pfam domain (REASE_PFAM: RE_*, HSDR_N, Mrr, McrBC, EcoRII, FokI, ...),
    including Type IV (modification-dependent) enzymes
  * MTases (the MTase set above) that also carry a generic nuclease/helicase domain (GENERIC_NUC_PFAM: ResIII,
    PD-(D/E)XK, AAA_5, ...), e.g. MTase-helicase fusions. Generic families alone do not make a protein a REase:
    they also hit ordinary helicases and ATPases.
Domains
  * Pfam 37 hmmscan with gathering cut-offs (--cut_ga), envelope coordinates
  * MicrobeMod R-M HMM hits (cath-resolve-hits boundaries) - these find R-M domains Pfam misses or scores below
    its cut-off (e.g. the MTase domain of a long fused protein)
  Each domain gets a class: MTase (catalytic or MTase-associated: HsdM_N), REase (REase-specific Pfam families,
  MicrobeMod RE families), specificity (TRD: Methylase_S, MicrobeMod *_S_* families), nuclease/helicase (generic:
  ResIII, Helicase_C, DEAD, SNF2, PD-(D/E)XK...), other.
  "Multi-domain" = the enzyme also carries at least one domain of another class (for a REase, MTase / specificity /
  other besides its REase or nuclease/helicase domains).
Pieces for the REBASE search (every enzyme)
  overlapping domains are merged into one piece (named after all of them); every unannotated stretch of
  >= MIN_GAP aa (between pieces or at either end) is a piece too - such stretches often hold the target recognition
  domain. Each piece is searched with BLASTP against the REBASE protein set (e-value <= 1e-5); reported: best hit,
  best motif-bearing hit (% identity, coverage of the piece, methylation type, motif) and the number of hits.
Outputs (--outdir; <e> = mtase or rease): <prefix>_<e>_proteins.tsv (one row per enzyme), <prefix>_<e>_domains.tsv
(one row per domain), <prefix>_<e>_pieces_rebase.tsv (one row per piece), <prefix>_<e>_domains_report.txt.
Tools on PATH: hmmsearch, hmmscan, blastp.
"""
import argparse
import csv
import os
import re
import subprocess
import sys

MTASE_PFAM = ["N6_N4_Mtase", "DNA_methylase", "MethyltransfD12", "Eco57I", "N6_Mtase", "EcoRI_methylase", "MT-A70", "Dam"]
MTASE_ASSOC = {"HsdM_N"}
SPEC_PFAM = {"Methylase_S"}
REASE_PFAM = ["BamHI", "Bse634I", "DpnII", "DpnII-MboI", "EcoEI_R_C", "EcoRI", "EcoRII-C", "EcoRII-N", "Endonuc_BglI",
              "Endonuc-BglII", "Endonuc-BsobI", "Endonuc-dimeris", "Endonuc-EcoRV", "Endonuc-HincII", "Endonuc_Holl",
              "Endonuc-MspI", "Endonuc-PvuII", "FokI_cleav_dom", "FokI_D1", "FokI_D3", "FokI_dom_2", "HSDR_N", "HSDR_N_2",
              "McrBC", "Mrr_cat", "Mrr_cat_2", "Mrr_N", "MvaI_BcnI", "NaeI", "NgoMIV_restric", "RE_AccI", "RE_Alw26IDE",
              "RE_AlwI", "RE_ApaLI", "RE_AspBHI_N", "RE_Bpu10I", "RE_BsaWI", "RE_Bsp6I", "RE_BstXI", "RE_CfrBI",
              "RE_Eco29kI", "RE_Eco47II", "RE_EcoO109I", "RE_endonuc", "RE_HaeII", "RE_HaeIII", "RE_HindIII", "RE_HindVP",
              "RE_HpaII", "RE_LlaJI", "RE_LlaMI", "RE_MamI", "RE_MjaI", "RE_NgoBV", "RE_NgoFVII", "RE_NgoFVII_C",
              "RE_NgoPII", "RE_R_Pab1", "RE_SacI", "RE_ScaI", "RE_SinI", "RestrictionMunI", "RestrictionSfiI", "RE_TaqI",
              "RE_TdeIII", "RE_XamI", "RE_XcyI", "XhoI"]
GENERIC_NUC_PFAM = ["ResIII", "AAA_5", "PDDEXK_1", "PDDEXK_2", "PDDEXK_3", "PDDEXK_4", "PDDEXK_5", "PDDEXK_6", "PDDEXK_7",
                    "PDDEXK_9", "PDDEXK_10", "PDDEXK_11", "PDDEXK_12", "PDDEXK_13", "Endonuclease_NS", "Endonuclea_NS_2",
                    "Endonuclease_1", "Endonuclease_5", "Endonuclease_7", "Endonuc_subdom"]
REST_PAT = re.compile(r"ResIII|Helicase|DEAD|SNF2|SWI2|UvrB|PDDEXK|Endonuc|AAA_5", re.I)   # generic nuclease/helicase
REASE_NAME_PAT = re.compile(r"rease|hsdr|^res_|res_?iii|restriction|mcrb|mcrc|mrr|_r$", re.I)
ENZ = {"mtase": "MTase", "rease": "REase"}
NAME_PAT = re.compile(r"mtase|methyltransf|methylase|hsdm|pglx|drmm|_m$|^m\.", re.I)
MIN_GAP = 100


def run(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf).rstrip("*")
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line)
    if name:
        seqs[name] = "".join(buf).rstrip("*")
    return seqs


def extract_hmms(pfam, names, out):
    """copy the named models out of the (text) Pfam HMM file"""
    keep, buf, found = False, [], set()
    with open(pfam) as f, open(out, "w") as o:
        for line in f:
            if line.startswith("HMMER3"):
                buf, keep = [line], False
                continue
            buf.append(line)
            if line.startswith("NAME  "):
                keep = line.split()[1] in names
                if keep:
                    found.add(line.split()[1])
            if line.startswith("//"):
                if keep:
                    o.writelines(buf)
                buf = []
    return found


def parse_domtbl(path, scan):
    """hmmscan (scan=True: target=model, query=protein) or hmmsearch domtblout -> rows"""
    rows = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split()
        model, prot = (f[0], f[3]) if scan else (f[3], f[0])
        rows.append({"protein": prot, "domain": model, "accession": f[1] if scan else f[4],
                     "start": int(f[19]), "end": int(f[20]), "i_evalue": float(f[12]), "score": float(f[13]),
                     "description": " ".join(f[22:]), "source": "Pfam"})
    return rows


def dclass(name, source):
    if source == "Pfam":
        if name in MTASE_PFAM or name in MTASE_ASSOC:
            return "MTase"
        if name in SPEC_PFAM:
            return "specificity"
        if name in REASE_PFAM:
            return "REase"
        return "nuclease/helicase" if REST_PAT.search(name) else "other"
    n = name.lower()   # MicrobeMod families: Type_I_MTases_FAM_3, Type_I_S_04, Type_I_REases_FAM_1...
    if "mtase" in n:
        return "MTase"
    if re.search(r"_s_\d", n):
        return "specificity"
    if "rease" in n or "_re_" in n:
        return "REase"
    return "other"


def pieces_for(length, doms):
    """merge overlapping domains into pieces; add unannotated stretches >= MIN_GAP aa"""
    segs = []
    for d in sorted(doms, key=lambda d: d["start"]):
        if segs and d["start"] <= segs[-1]["end"]:
            segs[-1]["end"] = max(segs[-1]["end"], d["end"]); segs[-1]["names"].append(d["domain"])
            segs[-1]["classes"].add(d["class"])
        else:
            segs.append({"start": d["start"], "end": d["end"], "names": [d["domain"]], "classes": {d["class"]}})
    out, prev = [], 0
    for s in segs + [{"start": length + 1, "end": length, "names": None}]:
        if s["start"] - prev - 1 >= MIN_GAP:
            out.append({"start": prev + 1, "end": s["start"] - 1, "label": "unannotated", "class": "unannotated"})
        if s["names"]:
            out.append({"start": s["start"], "end": s["end"], "label": "+".join(dict.fromkeys(s["names"])),
                        "class": " + ".join(sorted(s["classes"]))})
        prev = max(prev, s["end"])
    return out


def parse_rebase(sseqid):
    body = sseqid.split(":", 1)[1] if ":" in sseqid else sseqid
    p = body.split("-")
    if len(p) >= 4:
        return p[0], "-".join(p[1:-2]), p[-2], p[-1]
    return p[0], "-".join(p[1:]), "", ""


def annotate_domains(prots, seqs, pfam, mm_resolved_hits, threads, tmp, tag):
    """Pfam (gathering cut-offs) + MicrobeMod R-M HMM domains of the given proteins -> (domain rows, {protein: rows}).
    A MicrobeMod hit overlapping a Pfam domain of the same class is marked redundant (left out of the pieces)."""
    prots = set(prots)
    faa = os.path.join(tmp, f"{tag}.faa")
    with open(faa, "w") as f:
        for p in sorted(prots):
            f.write(f">{p}\n{seqs[p]}\n")
    run(["hmmscan", "--cpu", str(threads), "--cut_ga", "-o", os.devnull, "--domtblout",
         os.path.join(tmp, f"{tag}_pfam.dom"), pfam, faa])
    doms = parse_domtbl(os.path.join(tmp, f"{tag}_pfam.dom"), scan=True)
    for line in open(mm_resolved_hits):
        if line.startswith("#"):
            continue
        f = line.split()
        if f[0] in prots:
            for seg in f[4].split(","):
                s, e = seg.split("-")
                doms.append({"protein": f[0], "domain": f[1], "accession": "MicrobeMod", "start": int(s), "end": int(e),
                             "i_evalue": float(f[6]), "score": float(f[2]), "description": "MicrobeMod R-M HMM",
                             "source": "MicrobeMod"})
    for d in doms:
        d["class"] = dclass(d["domain"], d["source"])
    by_p = {}
    for d in doms:
        by_p.setdefault(d["protein"], []).append(d)
    for p, ds in by_p.items():
        pf = [d for d in ds if d["source"] == "Pfam"]
        for d in ds:
            d["redundant"] = d["source"] == "MicrobeMod" and any(
                x["class"] == d["class"] and x["start"] <= d["end"] and d["start"] <= x["end"] for x in pf)
    return doms, by_p


def rebase_pieces(piece_rows, seqs, rebase_db, threads, tmp):
    """BLASTP every piece against REBASE; adds best hit and best motif-bearing hit to each piece row (in place)."""
    if not piece_rows:
        return
    pfa = os.path.join(tmp, "pieces.faa")
    with open(pfa, "w") as f:
        for pc in piece_rows:
            f.write(f">{pc['protein']}|{pc['piece']}\n{seqs[pc['protein']][pc['start'] - 1:pc['end']]}\n")
    bl = os.path.join(tmp, "pieces_rebase.tsv")
    subprocess.run(["blastp", "-query", pfa, "-db", rebase_db, "-evalue", "1e-5", "-max_target_seqs", "500",
                    "-num_threads", str(threads), "-outfmt", "6 qseqid sseqid pident length qlen slen evalue bitscore qcovs",
                    "-out", bl], check=True)
    hits = {}
    for line in open(bl):
        q, s, pid, ln, ql, sl, ev, bs, qc = line.rstrip("\n").split("\t")
        hits.setdefault(q, []).append((float(bs), float(pid), int(qc), float(ev), *parse_rebase(s)))
    for pc in piece_rows:
        h = sorted(hits.get(f"{pc['protein']}|{pc['piece']}", []), reverse=True)
        pc["n_rebase_hits"] = len(h)
        if h:
            b = h[0]
            pc.update({"best_hit": b[4], "best_pident": b[1], "best_qcov": b[2], "best_evalue": b[3],
                       "best_description": b[5], "best_methylation": b[6], "best_motif": b[7]})
        mh = [x for x in h if x[7]]
        if mh:
            b = mh[0]
            pc.update({"best_motif_hit": b[4], "motif_pident": b[1], "motif_qcov": b[2], "motif_methylation": b[6],
                       "motif": b[7], "n_motif_hits": len(mh),
                       "distinct_motifs": "; ".join(dict.fromkeys(x[7] for x in mh[:20]))})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--proteins", required=True, help="all genome proteins (MicrobeMod annotate_rm <N>.faa)")
    ap.add_argument("--mm-rm-genes", required=True); ap.add_argument("--mm-resolved-hits", required=True)
    ap.add_argument("--padloc-csv"); ap.add_argument("--df-genes")
    ap.add_argument("--pfam", required=True); ap.add_argument("--rebase-db", required=True)
    ap.add_argument("--outdir", required=True); ap.add_argument("--prefix", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--enzyme", choices=["mtase", "rease"], default="mtase")
    a = ap.parse_args()
    enz, E = a.enzyme, ENZ[a.enzyme]
    os.makedirs(a.outdir, exist_ok=True)
    out = lambda n: os.path.join(a.outdir, f"{a.prefix}_{enz}_{n}")
    tmp = os.path.join(a.outdir, f"tmp_{a.enzyme}"); os.makedirs(tmp, exist_ok=True)
    seqs = read_fasta(a.proteins)

    def search_pfam(names, tag, faa_in):
        """hmmsearch the named Pfam models (gathering cut-offs) against faa_in -> domain rows"""
        hmm = os.path.join(tmp, f"{tag}.hmm")
        found = extract_hmms(a.pfam, set(names), hmm)
        missing = set(names) - found
        if missing:
            print(f"WARNING: Pfam models not found ({tag}):", ", ".join(sorted(missing)), file=sys.stderr)
        run(["hmmsearch", "--cpu", str(a.threads), "--cut_ga", "-o", os.devnull, "--domtblout",
             os.path.join(tmp, f"{tag}.dom"), hmm, faa_in])
        return parse_domtbl(os.path.join(tmp, f"{tag}.dom"), scan=False)

    def mtase_set():
        why = {}
        mm_rows = list(csv.DictReader(open(a.mm_rm_genes), delimiter="\t"))
        for r in mm_rows:
            if r["Gene type"] == "MT" or "MTase" in r["HMM"]:
                why.setdefault(r["Gene"], set()).add(f"MicrobeMod {r['System Type']} MT")
        if a.padloc_csv and os.path.exists(a.padloc_csv):
            for r in csv.DictReader(open(a.padloc_csv)):
                if NAME_PAT.search(r.get("protein.name", "") or ""):
                    why.setdefault(r["target.name"], set()).add(f"PADLOC {r['system']} {r['protein.name']}")
        if a.df_genes and os.path.exists(a.df_genes):
            for r in csv.DictReader(open(a.df_genes), delimiter="\t"):
                if NAME_PAT.search(r.get("gene_name", "") or ""):
                    why.setdefault(r["hit_id"], set()).add(f"DefenseFinder {r.get('subtype', '')} {r['gene_name']}")
        for d in search_pfam(MTASE_PFAM, "genome_mtase_pfam", a.proteins):
            why.setdefault(d["protein"], set()).add(f"Pfam {d['domain']}")

        return why

    def rease_set():
        why = {}
        for r in mm_rows:
            if r["Gene type"] == "RE" or "REases" in r["HMM"]:
                why.setdefault(r["Gene"], set()).add(f"MicrobeMod {r['System Type']} RE")
        if a.padloc_csv and os.path.exists(a.padloc_csv):
            for r in csv.DictReader(open(a.padloc_csv)):
                if REASE_NAME_PAT.search(r.get("protein.name", "") or ""):
                    why.setdefault(r["target.name"], set()).add(f"PADLOC {r['system']} {r['protein.name']}")
        if a.df_genes and os.path.exists(a.df_genes):
            for r in csv.DictReader(open(a.df_genes), delimiter="\t"):
                if REASE_NAME_PAT.search(r.get("gene_name", "") or ""):
                    why.setdefault(r["hit_id"], set()).add(f"DefenseFinder {r.get('subtype', '')} {r['gene_name']}")
        for d in search_pfam(REASE_PFAM, "genome_rease_pfam", a.proteins):
            why.setdefault(d["protein"], set()).add(f"Pfam {d['domain']}")
        # MTases that also carry a generic nuclease/helicase domain (e.g. MTase-helicase fusions)
        mt = mtase_set()
        mfa = os.path.join(tmp, "mtase_set.faa")
        with open(mfa, "w") as f:
            for p in mt:
                if p in seqs:
                    f.write(f">{p}\n{seqs[p]}\n")
        for d in search_pfam(GENERIC_NUC_PFAM, "mtase_generic_nuclease_pfam", mfa):
            why.setdefault(d["protein"], set()).add(f"MTase with Pfam {d['domain']}")
        return why

    mm_rows = list(csv.DictReader(open(a.mm_rm_genes), delimiter="\t"))
    why = mtase_set() if enz == "mtase" else rease_set()
    mts = [p for p in why if p in seqs]
    mts.sort(key=lambda p: int(re.sub(r".*_", "", p)) if re.search(r"_\d+$", p) else 0)

    # ---- domains ------------------------------------------------------------------------------------------
    doms, by_p = annotate_domains(mts, seqs, a.pfam, a.mm_resolved_hits, a.threads, tmp, f"{enz}s")

    # ---- per protein ----------------------------------------------------------------------------------------
    prot_rows, piece_rows = [], []
    for p in mts:
        ds = sorted(by_p.get(p, []), key=lambda d: d["start"])
        classes = {d["class"] for d in ds}
        primary = {"MTase"} if enz == "mtase" else {"REase", "nuclease/helicase"}
        multi = bool(classes & primary) and len(classes - primary) > 0
        prot_rows.append({"protein": p, "length_aa": len(seqs[p]), "found_by": "; ".join(sorted(why[p])),
                          "domain_classes": ", ".join(sorted(classes)) or "none",
                          "domains": "; ".join(f"{d['domain']} {d['start']}-{d['end']} ({d['source']})" for d in ds),
                          "multi_domain": "yes" if multi else "no",
                          "note": "" if classes & primary else f"no {E} domain passes the cut-offs (called {E} by name/HMM only)"})
        for i, pc in enumerate(pieces_for(len(seqs[p]), [d for d in ds if not d["redundant"]]), 1):
            pc.update({"protein": p, "piece": i, "length": pc["end"] - pc["start"] + 1,
                       "multi_domain": "yes" if multi else "no"})
            piece_rows.append(pc)

    # ---- REBASE search per piece -----------------------------------------------------------------------------
    rebase_pieces(piece_rows, seqs, a.rebase_db, a.threads, tmp)

    def write(path, rows, cols):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
            w.writeheader(); w.writerows(rows)
    write(out("proteins.tsv"), prot_rows, ["protein", "length_aa", "multi_domain", "domain_classes", "domains", "found_by", "note"])
    write(out("domains.tsv"), sorted(doms, key=lambda d: (d["protein"], d["start"])),
          ["protein", "domain", "accession", "class", "source", "start", "end", "i_evalue", "score", "redundant", "description"])
    write(out("pieces_rebase.tsv"), piece_rows,
          ["protein", "multi_domain", "piece", "label", "class", "start", "end", "length", "n_rebase_hits", "best_hit", "best_pident",
           "best_qcov", "best_evalue", "best_description", "best_methylation", "best_motif", "best_motif_hit",
           "motif_pident", "motif_qcov", "motif_methylation", "motif", "n_motif_hits", "distinct_motifs"])

    R = [f"{E} domain architecture: {a.prefix}", f"Pfam: {a.pfam}", "",
         f"{E}s in the genome: {len(prot_rows)}  (multi-domain: {sum(r['multi_domain'] == 'yes' for r in prot_rows)})", ""]
    for r in prot_rows:
        R.append(f"{r['protein']} ({r['length_aa']} aa)  multi-domain: {r['multi_domain']}  classes: {r['domain_classes']}")
        R.append(f"   found by: {r['found_by']}")
        R.append(f"   domains:  {r['domains'] or '-'}")
        if r["note"]:
            R.append(f"   note: {r['note']}")
    R.append("")
    R.append(f"REBASE search per piece of every {E} (BLASTP e-value <= 1e-5; overlapping domains merged; "
             f"unannotated pieces >= {MIN_GAP} aa); best = top bitscore, motif = best hit with a recognition motif")
    for pc in piece_rows:
        best = (f"{pc['best_hit']} {pc['best_pident']:.1f}% id, {pc['best_qcov']}% cov ({pc['best_description']})"
                if pc.get("best_hit") else "no REBASE hit")
        mot = (f"; best motif hit {pc['best_motif_hit']} {pc['motif_pident']:.1f}% id {pc['motif_qcov']}% cov "
               f"-> {pc['motif']} ({pc['motif_methylation'] or 'type ?'})" if pc.get("motif") else "")
        R.append(f"  {pc['protein']} piece {pc['piece']} {pc['start']}-{pc['end']} [{pc['label']}]: "
                 f"{pc['n_rebase_hits']} hits; best {best}{mot}")
    open(out("domains_report.txt"), "w").write("\n".join(R) + "\n")
    print("\n".join(R))


if __name__ == "__main__":
    main()
