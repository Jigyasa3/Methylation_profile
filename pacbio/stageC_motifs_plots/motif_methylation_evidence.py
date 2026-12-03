#!/usr/bin/env python3
"""Per-site methylation evidence for every candidate motif, with no motif-calling thresholds (added 2026-11-09).

Motif callers (MicrobeMod, pbmotifmaker) report a motif only when many sites pass their cut-offs. This script
asks the reverse question for motifs we already have: at every genome occurrence of a motif, is the modifiable
base methylated in the per-site data, even weakly? It answers it for
  * every motif in the per-protein REBASE table (`assignment` column: the best-hit motif AND, for 'check'
    proteins, the alternative motifs of the other REBASE hits), and
  * every motif drawn on the heatmap (--plotted), including the methylation-only ones, which act as positive
    controls (they must come out 'methylated'), and
  * with --mtase-pieces (steps 19 and 20): the best motif-bearing REBASE hit of every piece of every DNA MTase
    or REase (rm_domains.py *_mtase_pieces_rebase.tsv / *_rease_pieces_rebase.tsv, column `motif`), labelled with protein, piece and % identity, and
  * a fixed set of common control motifs (--control-motifs, default GATC = Dam, CCWGG = Dcm, GANTC = CcrM), reported
    for every sample even when no gene predicts them (added 2026-11-09).
Evidence sources (each optional):
  --pb-csv      SMRT Link ipdSummary *.basemods.csv.gz (PacBio kinetics; every base, ipdRatio + score)
  --modkit-bed  MicrobeMod/modkit pileup *_low.bed (per-read calls: PacBio jasmine 6mA + CpG 5mC; nanopore
                6mA/5mC/4mC/5hmC), column 11 = percent modified
Every position of the motif is scored, on both strands (motif and its reverse complement), against the background
of all other positions with the same base: PacBio kinetics at A, C, G and T (a 'modified_base' signal can sit on
any base, e.g. GNGGTVSCRNB at a G); modkit per-read calls at A and C only (6mA, 5mC/4mC). The motif summary gives
the best position overall and, separately, the best A position (m6A: Type I, Type III and most Type IIG enzymes).

Verdict per motif (its best-scoring position):
  methylated      PacBio: >= 50% of sites with score >= 30, or modkit: median >= 50% modified
  partial         PacBio: >= 10% of sites with score >= 30 and >= 5x the background rate,
                  or modkit: median >= 10% modified and >= 5x the background median
  not methylated  otherwise
Only specified motif positions (not N) get a verdict: kinetic signal at an N position comes from neighbouring
modified bases that happen to overlap the motif, not from the motif itself (reported as 'N position').
Output: one TSV, one row per motif x position x base (`row=position`; both strands pooled), one `row=motif`
summary per motif, and one `row=background` row per base.
Usage: motif_methylation_evidence.py --genome G.fasta [--per-protein P_per_protein.csv] [--plotted P_plotted.csv]
         [--mtase-pieces P_mtase_pieces_rebase.tsv]
         [--pb-csv P.basemods.csv.gz] [--modkit-bed P_low.bed] [--control-motifs GATC,CCWGG,GANTC]
         --out P_motif_methylation_evidence.tsv
"""
import argparse
import csv
import gzip
import os
import random
import re
import statistics as st
import sys

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT",
         "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
MODKIT_CODES = {"A": {"a"}, "C": {"m", "21839", "h"}}   # 6mA; 5mC, 4mC, 5hmC
BG_SAMPLE = 200000
SCORE_HI = 30


def revcomp(s):
    return s.upper().translate(COMP)[::-1]


def expand_n(s):
    return re.sub(r"N(\d+)", lambda m: "N" * int(m.group(1)), s.strip().upper())


def split_motifs(cell):
    out = []
    for part in re.split(r"[;,]", cell or ""):
        part = re.sub(r"\s*\([^)]*\)\s*$", "", part.strip())
        if part and part.upper() not in ("NA", "NONE", "NO MOTIF ASSIGNED"):
            out.append(expand_n(part))
    return out


def read_genome(path):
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


CONTROL_MOTIFS = "GATC,CCWGG,GANTC"   # Dam (6mA), Dcm (5mC), CcrM (6mA)


def collect_motifs(per_protein, plotted, controls=(), mtase_pieces=None):
    """motif -> {proteins, kinds}"""
    motifs = {}
    if mtase_pieces:
        with open(mtase_pieces, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                m = expand_n(r.get("motif") or "")
                if not m or not set(m) <= set(IUPAC):
                    continue
                d = motifs.setdefault(m, {"proteins": set(), "kinds": set()})
                d["proteins"].add(r["protein"])
                d["kinds"].add(f"piece best motif hit ({r['protein']} {r['label']} {r['start']}-{r['end']}: "
                               f"{r['best_motif_hit']} {float(r['motif_pident']):.0f}%)")
    for m in controls:
        motifs.setdefault(m, {"proteins": set(), "kinds": set()})["kinds"].add("control motif")
    with open(per_protein or os.devnull, newline="") as f:
        for r in csv.DictReader(f):
            for i, m in enumerate(split_motifs(r.get("assignment", ""))):
                if not set(m) <= set(IUPAC):
                    continue
                d = motifs.setdefault(m, {"proteins": set(), "kinds": set()})
                d["proteins"].add(r["protein_id"])
                d["kinds"].add("REBASE best motif" if i == 0 else "REBASE alternative ('check')")
    if plotted:
        with open(plotted, newline="") as f:
            for r in csv.DictReader(f):
                m = expand_n(r["motif"])
                d = motifs.setdefault(m, {"proteins": set(), "kinds": set()})
                d["kinds"].add(f"plotted ({r['sources']})")
                if r.get("genes"):
                    d["proteins"].update(g for g in r["genes"].split("; ") if g)
    return motifs


def motif_sites(seqs, motif):
    """{(contig, pos0, strand): (index in the motif, base on that strand)} for every base of every occurrence,
    on both strands (the motif read 5'->3' on the + strand, or on the - strand = reverse complement on +)."""
    out = {}
    L = len(motif)
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    for orient, pat in (("fwd", motif), ("rc", revcomp(motif))):
        rx = re.compile("(?=" + "".join("[" + IUPAC[c] + "]" for c in pat) + ")")
        for ctg, s in seqs.items():
            for m in rx.finditer(s):
                i = m.start()
                for k in range(L):
                    b = s[i + k]
                    if b not in comp:
                        continue
                    if orient == "fwd":
                        out.setdefault((ctg, i + k, "+"), (k, b))
                    else:
                        out.setdefault((ctg, i + k, "-"), (L - 1 - k, comp[b]))
    return out


def occurrences(seqs, motif):
    """motif occurrences on both strands (a palindrome counts once per site)"""
    n = 0
    for pat in {motif, revcomp(motif)}:
        rx = re.compile("(?=" + "".join("[" + IUPAC[c] + "]" for c in pat) + ")")
        n += sum(len(rx.findall(s)) for s in seqs.values())
    return n


def stream_pb(path, wanted, seqs):
    """ipdRatio + score at the wanted positions, and a random background sample per base (A, C)."""
    got, bg = {}, {b: [] for b in "ACGT"}
    seen = {b: 0 for b in "ACGT"}
    rnd = random.Random(1)
    with gzip.open(path, "rt") as f:
        h = f.readline().strip().split(",")
        ix = {k: i for i, k in enumerate(h)}
        for line in f:
            c = line.rstrip("\n").split(",")
            b = c[ix["base"]]
            if b not in seen:
                continue
            key = (c[ix["refName"]].strip('"'), int(c[ix["tpl"]]) - 1, "+" if c[ix["strand"]] == "0" else "-")
            val = (float(c[ix["ipdRatio"]]), int(c[ix["score"]]))
            if key in wanted:
                got[key] = val
            else:   # reservoir sample
                seen[b] += 1
                if len(bg[b]) < BG_SAMPLE:
                    bg[b].append(val)
                elif rnd.random() < BG_SAMPLE / seen[b]:
                    bg[b][rnd.randrange(BG_SAMPLE)] = val
    return got, bg


def stream_modkit(path, wanted, seqs):
    got, bg, seen = {}, {"A": [], "C": []}, {"A": 0, "C": 0}
    rnd = random.Random(2)
    with open(path) as f:
        for line in f:
            c = line.split("\t")
            if int(c[9]) < 10:          # valid coverage
                continue
            base = "A" if c[3] in MODKIT_CODES["A"] else "C" if c[3] in MODKIT_CODES["C"] else None
            if not base:
                continue
            key = (c[0], int(c[1]), c[5]); pct = float(c[10])
            if key in wanted:
                got[key] = max(pct, got.get(key, 0))    # several C codes: keep the highest
            else:
                seen[base] += 1
                if len(bg[base]) < BG_SAMPLE:
                    bg[base].append(pct)
                elif rnd.random() < BG_SAMPLE / seen[base]:
                    bg[base][rnd.randrange(BG_SAMPLE)] = pct
    return got, bg


def pb_stats(vals):
    if not vals:
        return {}
    r = [v[0] for v in vals]; sc = [v[1] for v in vals]
    return {"pb_sites": len(vals), "pb_median_ipd": round(st.median(r), 3),
            "pb_frac_ipd_gt2": round(sum(x > 2 for x in r) / len(r), 4),
            "pb_frac_score13": round(sum(x >= 13 for x in sc) / len(sc), 4),
            "pb_frac_score30": round(sum(x >= SCORE_HI for x in sc) / len(sc), 4)}


def mk_stats(vals):
    if not vals:
        return {}
    return {"mk_sites": len(vals), "mk_median_pct": round(st.median(vals), 2),
            "mk_frac_gt10": round(sum(x > 10 for x in vals) / len(vals), 4),
            "mk_frac_gt50": round(sum(x > 50 for x in vals) / len(vals), 4)}


def verdict(row, bg):
    b = bg.get(row["base"], {})
    if row.get("pb_frac_score30", 0) >= 0.5 or row.get("mk_median_pct", 0) >= 50:
        return "methylated"
    pb_part = row.get("pb_frac_score30", 0) >= 0.1 and row["pb_frac_score30"] >= 5 * max(b.get("pb_frac_score30", 0), 1e-4)
    mk_part = row.get("mk_median_pct", 0) >= 10 and row["mk_median_pct"] >= 5 * max(b.get("mk_median_pct", 0), 0.1)
    return "partial" if pb_part or mk_part else "not methylated"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome", required=True); ap.add_argument("--per-protein")
    ap.add_argument("--mtase-pieces", help="rm_domains.py *_<e>_pieces_rebase.tsv: score each piece's best motif hit")
    ap.add_argument("--plotted"); ap.add_argument("--pb-csv"); ap.add_argument("--modkit-bed")
    ap.add_argument("--control-motifs", default=CONTROL_MOTIFS,
                    help=f"comma-separated motifs always scored (default {CONTROL_MOTIFS}; '' for none)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if not a.pb_csv and not a.modkit_bed:
        sys.exit("ERROR: give --pb-csv and/or --modkit-bed")
    seqs = read_genome(a.genome)
    controls = [expand_n(m) for m in a.control_motifs.split(",") if m.strip()]
    motifs = collect_motifs(a.per_protein, a.plotted, controls, a.mtase_pieces)
    sites = {m: motif_sites(seqs, m) for m in motifs}
    wanted = set().union(*sites.values()) if sites else set()
    pb, pb_bg = stream_pb(a.pb_csv, wanted, seqs) if a.pb_csv else ({}, {})
    mk, mk_bg = stream_modkit(a.modkit_bed, wanted, seqs) if a.modkit_bed and os.path.exists(a.modkit_bed) else ({}, {})

    rows, bg = [], {}
    for base in "ACGT":
        r = {"row": "background", "motif": f"all other {base}", "base": base}
        r.update(pb_stats(pb_bg.get(base, []))); r.update(mk_stats(mk_bg.get(base, [])))
        bg[base] = r; rows.append(r)
    for m in sorted(motifs):
        per = {}
        for key, (k, b) in sites[m].items():
            per.setdefault((k, b), []).append(key)
        pos_rows = []
        for (k, b), keys in sorted(per.items()):
            r = {"row": "position", "motif": m, "position": k, "base": b, "genome_sites": len(keys)}
            r.update(pb_stats([pb[x] for x in keys if x in pb])); r.update(mk_stats([mk[x] for x in keys if x in mk]))
            r["verdict"] = verdict(r, bg) if m[k] != "N" else "N position"
            pos_rows.append(r)
        order = {"methylated": 2, "partial": 1, "not methylated": 0, "N position": -1}
        best = max([r for r in pos_rows if r["verdict"] != "N position"], key=lambda r: (order[r["verdict"]], r.get("pb_frac_score30", 0), r.get("mk_median_pct", 0)),
                   default=None)
        summary = {"row": "motif", "motif": m, "proteins": "; ".join(sorted(motifs[m]["proteins"])),
                   "motif_source": "; ".join(sorted(motifs[m]["kinds"])),
                   "genome_occurrences": occurrences(seqs, m)}
        if best:
            summary.update({k: v for k, v in best.items() if k not in ("row", "motif")})
            summary["best_position"] = f"{best['position']}{best['base']}"
        best_a = max((r for r in pos_rows if r["base"] == "A" and r["verdict"] != "N position"),
                     key=lambda r: (order[r["verdict"]], r.get("pb_frac_score30", 0), r.get("mk_median_pct", 0)), default=None)
        if best_a:
            summary.update({"A_verdict": best_a["verdict"], "A_best_position": f"{best_a['position']}A",
                            "A_pb_frac_score30": best_a.get("pb_frac_score30", ""), "A_mk_median_pct": best_a.get("mk_median_pct", "")})
        else:
            summary["A_verdict"] = "no A in motif"
        rows.append(summary); rows.extend(pos_rows)

    cols = ["row", "motif", "verdict", "A_verdict", "motif_source", "proteins", "genome_occurrences", "best_position",
            "A_best_position", "A_pb_frac_score30", "A_mk_median_pct", "position", "base", "genome_sites",
            "pb_sites", "pb_median_ipd", "pb_frac_ipd_gt2", "pb_frac_score13", "pb_frac_score30",
            "mk_sites", "mk_median_pct", "mk_frac_gt10", "mk_frac_gt50"]
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    for r in rows:
        if r["row"] == "background":
            print(f"background {r['base']}: PacBio score>=30 {r.get('pb_frac_score30', '-')}, median IPD {r.get('pb_median_ipd', '-')}; "
                  f"modkit median {r.get('mk_median_pct', '-')}%")
    print(f"{'motif':<18} {'verdict':<15} {'best':<5} {'PB>=30':>7} {'med IPD':>7} | {'m6A verdict':<15} {'A pos':<5} "
          f"{'PB>=30':>7} {'6mA %':>6}  source")
    for r in rows:
        if r["row"] == "motif":
            print(f"{r['motif']:<18} {r['verdict']:<15} {r.get('best_position', ''):<5} {str(r.get('pb_frac_score30', '-')):>7} "
                  f"{str(r.get('pb_median_ipd', '-')):>7} | {r.get('A_verdict', ''):<15} {r.get('A_best_position', ''):<5} "
                  f"{str(r.get('A_pb_frac_score30', '-')):>7} {str(r.get('A_mk_median_pct', '-')):>6}  {r['motif_source']}")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
