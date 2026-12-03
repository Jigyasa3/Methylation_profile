#!/usr/bin/env python3
"""Replay and trace MicrobeMod's motif discovery (microbe_motif.find_motifs, default "python" caller) on the
ORIGINAL discovery inputs written by call_methylation (<prefix>_<mod>_pos.fasta / _control.fasta), without
modifying MicrobeMod.

1. Replay: run microbe_motif.run_from_fastas exactly as call_methylation does; compare the new streme.xml
   byte-for-byte with the original one.
2. Trace: run find_motifs again under a Python line tracer (sys.settrace) that only observes the
   find_motifs frame. For every round of the discovery loop it records how the round ended (motif accepted,
   seed rejected, or loop stopped), the gate that decided it, and the seed / site counts at that point.
   The traced result must equal the untraced one (the tracer only reads local variables).
3. Check motif (optional, e.g. EcoKI AACNNNNNNGTGC): how many discovery sites contain it, how much seed
   support it has in the sites left after the last accepted motif, and which gate it would pass or fail.

Usage:
  python3 trace_MicrobeMod_motif_discovery.py --pos P_a_pos.fasta --control P_a_control.fasta \
      --genome genome.fna --mod-type a --original-xml P_a_pos_microbe_motif/streme.xml --outdir OUT --label 6mA \
      [--check-motif AACNNNNNNGTGC --check-name EcoKI]
"""
import argparse
import contextlib
import filecmp
import hashlib
import inspect
import io
import math
import os
import re
import sys
from collections import Counter

import numpy as np
from MicrobeMod import microbe_motif as mm

BASES = "ACGT"


def kmer_str(code, k):
    return "".join(BASES[b] for b in mm.decode_kmer(code, k))


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


class LoopTracer:
    """Observes find_motifs line by line; records how each discovery-loop round ended."""

    def __init__(self):
        src, self.first = inspect.getsourcelines(mm.find_motifs)
        self.src = {self.first + i: s.rstrip("\n") for i, s in enumerate(src)}
        find = lambda pat: [n for n, s in self.src.items() if re.search(pat, s)]
        self.L_while = find(r"^\s+while attempts <")[0]
        self.L_iter = find(r"^\s+attempts \+= 1")[0]
        self.L_after = find(r"^\s+if bg is None:")[0]
        self.L_accept_end = find(r"^\s+seed_canon_blacklist\.clear\(\)")[0]
        self.assign = {v: set(find(r"^\s*(\w+\s*,\s*)*%s(\s*,\s*\w+)*\s*=[^=]" % v))
                       for v in ("best_seed", "filtered", "iupac_str", "pos_match", "neg_match", "neg_rate",
                                 "log10_e", "bipartite", "rescue_active")}
        self.rounds, self.executed, self.prev, self.last_body = [], set(), None, None
        self.active_start = None
        self.final_active = None
        self.done = False

    def reason_for(self, line):
        """The decision line itself if it is a one-line 'if', else the nearest enclosing if/elif above it."""
        s = self.src[line]
        if re.match(r"^\s*(if|elif)\b", s):
            return s.strip()
        ind = len(s) - len(s.lstrip())
        for n in range(line - 1, self.first, -1):
            t = self.src[n]
            ti = len(t) - len(t.lstrip())
            if t.strip() and ti < ind and re.match(r"^\s*(if|elif|else)\b", t):
                return t.strip()
            if t.strip() and ti < ind:
                ind = ti
        return ""

    def record(self, end_line, f):
        L = f.f_locals
        ok = lambda v: bool(self.assign[v] & self.executed)
        s = self.src[end_line].strip()
        if end_line == self.L_accept_end:
            outcome = "ACCEPTED"
        elif "break" in s:
            outcome = "STOP"
        elif "continue" in s:
            outcome = "seed rejected"
        else:
            outcome = "?"
        r = {"round": len(self.rounds) + 1, "active_sites": self.active_start, "outcome": outcome,
             "decided_by": "" if outcome == "ACCEPTED" else self.reason_for(end_line),
             "line": end_line, "rescue_mode": L.get("rescue_active", "") if ok("rescue_active") else ""}
        if ok("best_seed") and L.get("best_seed"):
            k, st, can = L["best_seed"]
            pc = mm.count_canonical_kmers(self._active_before, st, k).get(can, 0)  # active at round start
            r.update({"seed": kmer_str(can, k), "seed_k": k, "seed_window_start": st,
                      "seed_sites": pc, "seed_score": round(L["best_score"], 2)})
        elif ok("best_seed"):
            r.update({"seed": "none"})
        if ok("filtered"):
            r["seed_filtered_sites"] = int(L["filtered"].shape[0])
        if ok("iupac_str"):
            r["candidate_motif"] = L["iupac_str"]
        if ok("pos_match"):
            r["candidate_sites"] = int(L["pos_match"])
        if ok("neg_rate"):
            r["background_rate"] = round(L["neg_rate"], 5)
            eff = max(L["neg_rate"], mm.ENRICH_NEG_FLOOR)
            r["enrichment"] = round((L["pos_match"] / self.active_start) / eff, 2)
        if ok("log10_e"):
            r["log10_evalue"] = round(L["log10_e"], 2)
        self.rounds.append(r)

    def local(self, f, event, arg):
        if event != "line" or self.done:
            return self.local
        n = f.f_lineno
        if n == self.L_while:
            self.last_body = self.prev
        elif n == self.L_iter:
            if self.active_start is not None:
                self.record(self.last_body, f)
            self.active_start = int(f.f_locals["active"].shape[0])
            self._active_before = f.f_locals["active"]
            self.executed = set()
        elif n == self.L_after:
            end = self.prev if self.prev != self.L_while else self.last_body
            self.record(end, f)
            if self.prev == self.L_while:
                self.rounds[-1]["outcome"] += " (then loop limit reached)"
            self.final_active = f.f_locals["active"].copy()
            self.done = True
        self.executed.add(n)
        self.prev = n
        return self.local

    def global_(self, f, event, arg):
        if event == "call" and f.f_code is mm.find_motifs.__code__:
            return self.local
        return None


def check_motif(motif, name, pos, neg, final_active, out):
    """Where a known motif stands against MicrobeMod's gates."""
    pb, prb = mm.iupac_to_bits_array(motif), mm.iupac_to_bits_array(mm.revcomp_iupac(motif))
    w = []
    p = lambda s="": w.append(s)
    p(f"Check motif {name} {motif} (MicrobeMod constants: MIN_SEED_COUNT={mm.MIN_SEED_COUNT}, "
      f"MIN_MOTIF_SITES={mm.MIN_MOTIF_SITES}, MIN_ENRICH_RATIO={mm.MIN_ENRICH_RATIO}, "
      f"MAX_NEG_MATCH_RATE={mm.MAX_NEG_MATCH_RATE}, max log10 E-value={mm.MAX_LOG10_EVAL})")
    neg_mask = mm.matches_centered_mask(neg, pb, prb)
    neg_n, neg_m = neg.shape[0], int(neg_mask.sum())
    for label, S in (("all discovery sites", pos), ("sites left after the last accepted motif", final_active)):
        mask = mm.matches_centered_mask(S, pb, prb)
        pm, n = int(mask.sum()), S.shape[0]
        rate = neg_m / neg_n
        enr = (pm / n) / max(rate, mm.ENRICH_NEG_FLOOR) if n else 0
        l10 = mm.fisher_log10_pvalue(pm, n - pm, neg_m, neg_n - neg_m) + math.log10(mm.N_TESTS) if n else 0
        p(f"  {label}: {pm}/{n} contain {name} over the methylated centre; background {neg_m}/{neg_n} "
          f"(rate {rate:.5f}); enrichment {enr:.1f}x; log10 E {l10:.1f}")
        p(f"    gates if proposed as a motif: sites>={mm.MIN_MOTIF_SITES}: {'PASS' if pm >= mm.MIN_MOTIF_SITES else 'FAIL'}"
          f" | background rate<={mm.MAX_NEG_MATCH_RATE}: {'PASS' if rate <= mm.MAX_NEG_MATCH_RATE else 'FAIL'}"
          f" | enrichment>={mm.MIN_ENRICH_RATIO}: {'PASS' if enr >= mm.MIN_ENRICH_RATIO else 'FAIL'}"
          f" | E-value: {'PASS' if l10 <= mm.MAX_LOG10_EVAL else 'FAIL'}")
    # where the motif sits in the 26-nt windows, and its best possible seed in the remaining sites
    S = final_active[mm.matches_centered_mask(final_active, pb, prb)]
    offs = Counter()
    for s in S:
        for st in range(mm.SEQ_LEN - len(motif) + 1):
            win = s[st:st + len(motif)]
            for strand, bits in (("+", pb), ("-", prb)):
                if all(mm._MATCH_TABLE[bits[j], win[j]] for j in range(len(motif))):
                    offs[(st, strand)] += 1
    p(f"  {name} sites left: {S.shape[0]}; motif start in window (offset, strand): "
      + ", ".join(f"{o}{s}: {c}" for (o, s), c in sorted(offs.items())))
    best = []
    pos_n, nn = float(final_active.shape[0]), float(neg_n)
    for k in range(3, mm.MAX_W + 1):
        for st in range(mm.SEQ_LEN - k + 1):
            sub = mm.count_canonical_kmers(S, st, k)
            if not sub:
                continue
            allc = mm.count_canonical_kmers(final_active, st, k)
            negc = mm.count_canonical_kmers(neg, st, k)
            for can, c_motif in sub.items():
                pc, nc = allc.get(can, 0), negc.get(can, 0)
                lo = math.log2((pc / pos_n) / ((nc + mm.PSEUDO) / (nn + mm.PSEUDO)))
                best.append((c_motif, pc * lo + k * 0.01, k, st, kmer_str(can, k), pc))
    best.sort(key=lambda x: (-x[0], -x[1]))
    p(f"  best seeds coming from {name} sites (seed needs >= {mm.MIN_SEED_COUNT} identical k-mers at one window start):")
    for c_motif, score, k, st, km, pc in best[:8]:
        p(f"    {km:15} k={k:2} start={st:2}  {name} sites with it: {c_motif:2}  all remaining sites with it: {pc:3}"
          f"  seed score {score:7.2f}")
    with open(out, "w") as f:
        f.write("\n".join(w) + "\n")
    return w


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pos", required=True)
    ap.add_argument("--control", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--mod-type", required=True, help="modkit code as call_methylation passes it: a, m, 21839, h")
    ap.add_argument("--original-xml", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--check-motif")
    ap.add_argument("--check-name", default="check_motif")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rep = []
    p = lambda s="": (rep.append(s), print(s))
    p(f"== {a.label} (mod code {a.mod_type}) ==")
    p(f"MicrobeMod module: {mm.__file__} sha256 {sha256(mm.__file__)}")
    p(f"pos {a.pos} sha256 {sha256(a.pos)}")
    p(f"control {a.control} sha256 {sha256(a.control)}")

    # 1. replay exactly as call_methylation
    rdir = os.path.join(a.outdir, f"replay_{a.label}")
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        mm.run_from_fastas(a.pos, a.control, rdir, output_type="xml", genome_path=a.genome, mod_type=a.mod_type)
    with open(os.path.join(a.outdir, f"replay_{a.label}_log.txt"), "w") as f:
        f.write(err.getvalue())
    same = filecmp.cmp(os.path.join(rdir, "streme.xml"), a.original_xml, shallow=False)
    p(f"Replay streme.xml == original: {'IDENTICAL' if same else 'DIFFERENT'}")
    p("Replay log (MicrobeMod's own lines):")
    for line in err.getvalue().splitlines():
        p("  " + line)

    # 2. traced run (same arguments as run_from_fastas)
    pos, neg = mm.load_fasta(a.pos), mm.load_fasta(a.control)
    bg = mm.compute_genome_bg(a.genome)
    kw = dict(bg=bg, allowed_center_bits=mm._allowed_center_bits(a.mod_type),
              modifiable_bits=mm._modifiable_base_bits(a.mod_type))
    with contextlib.redirect_stderr(io.StringIO()):
        plain = [m.iupac for m in mm.find_motifs(pos, neg, **kw)]
        t = LoopTracer()
        sys.settrace(t.global_)
        try:
            traced = [m.iupac for m in mm.find_motifs(pos, neg, **kw)]
        finally:
            sys.settrace(None)
    p(f"Final motifs untraced: {plain} | traced: {traced} -> "
      f"{'SAME (tracer did not change the result)' if plain == traced else 'DIFFERENT'}")
    p(f"Discovery input: {pos.shape[0]} sites, {neg.shape[0]} background windows; loop rounds: {len(t.rounds)}")
    cols = ["round", "active_sites", "rescue_mode", "seed", "seed_k", "seed_window_start", "seed_sites", "seed_score",
            "seed_filtered_sites", "candidate_motif", "candidate_sites", "background_rate", "enrichment",
            "log10_evalue", "outcome", "decided_by", "line"]
    with open(os.path.join(a.outdir, f"trace_{a.label}_rounds.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in t.rounds:
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    p("Rounds (accepted motifs, and how the loop ended):")
    for r in t.rounds:
        if r["outcome"] == "ACCEPTED" or r is t.rounds[-1]:
            p(f"  round {r['round']:3} active {r['active_sites']:4} seed {r.get('seed', '-'):>10} "
              f"(sites {r.get('seed_sites', '-')}) motif {r.get('candidate_motif', '-'):>15} "
              f"sites {r.get('candidate_sites', '-')} -> {r['outcome']} {r['decided_by']}")
    rej = Counter(r["decided_by"] for r in t.rounds if r["outcome"] == "seed rejected")
    if rej:
        p("  rejected seeds by gate: " + "; ".join(f"{c}x {g}" for g, c in rej.most_common()))
    p(f"Sites left unexplained after the last accepted motif: {t.final_active.shape[0]}")

    if a.check_motif:
        p()
        for line in check_motif(a.check_motif, a.check_name, pos, neg, t.final_active,
                                os.path.join(a.outdir, f"check_{a.check_name}_{a.label}.txt")):
            p(line)
    with open(os.path.join(a.outdir, f"report_{a.label}.txt"), "w") as f:
        f.write("\n".join(rep) + "\n")
    return 0 if same and plain == traced else 1


if __name__ == "__main__":
    sys.exit(main())
