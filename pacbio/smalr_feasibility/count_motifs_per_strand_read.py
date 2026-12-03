#!/usr/bin/env python3
"""Step (a) of the SMALR SMp feasibility check (2026-11-09): motif occurrences per strand-read.

Input: SAM text on stdin (samtools view of the SMRT Link ccs-kinetics-bystrandify aligned BAM), primary
alignments only (caller passes -F 0x904). Each HiFi molecule <movie>/<zmw>/ccs is two records, /fwd and /rev,
each with its own per-strand consensus kinetics (ip tag, native read orientation).

Sampling: the caller pre-filters on the ZMW number (samtools -e '[zm] % K == 0', content-independent); here the
molecules are ranked by md5(molecule name) and the --n molecules with the smallest hash are kept (bottom-k
sampling: a reproducible uniform random sample of the pre-filtered molecules; both strand records stay together).

Per strand-read and motif:
  occ      sequence occurrences of the motif on the strand whose kinetics the record measures (see --orient)
  usable   occurrences whose modified base (a) is an aligned match to the reference (no clip/indel/mismatch),
           (b) is >= --edge nt from both alignment ends, (c) has a non-zero ip value
--orient: 'read'     motif searched on the record's native read sequence
          'template' motif searched on its reverse complement (the template strand)
          'both'     report both (orientation test: mean ip at the modified base vs. the read's mean ip)
No methylation calls are made.
"""
import argparse, hashlib, re, sys, json
import numpy as np

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[CG]", "W": "[AT]", "K": "[GT]",
         "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]"}
# motif -> 0-based index of the modified base (from analysis/rebase_motifs/*_motif_methylation_evidence.tsv;
# ATCN5GAAT: the A of ATC, the m6A position of a Type I site)
MOTIFS = {"GNCYGVNCR": 2, "GNGGTVSCRNB": 2, "SCYCYGVNCA": 3, "ATCNNNNNGAAT": 1}
COMP = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(COMP)[::-1]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def aligned_match_mask(cigar, seq_len, flag):
    """bool per base of the NATIVE read: base is an '=' / matching 'M' aligned base. M treated as match
    (pbmm2 writes =/X)."""
    m = np.zeros(seq_len, bool)
    q = 0
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in "=M":
            m[q:q + n] = True; q += n
        elif op in "XIS":
            q += n
    if flag & 16:      # SAM SEQ/CIGAR are in reference orientation; native read is the reverse
        m = m[::-1]
    return m


def edge_mask(mask, edge):
    """also exclude bases within `edge` nt of the first/last aligned base"""
    idx = np.flatnonzero(mask)
    if not len(idx):
        return mask
    out = mask.copy()
    out[:idx[0] + edge] = False
    out[max(idx[-1] - edge + 1, 0):] = False
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=100000, help="molecules to keep (bottom-k by md5)")
    ap.add_argument("--orient", choices=["read", "template", "both"], default="both")
    ap.add_argument("--edge", type=int, default=10)
    ap.add_argument("--out", required=True, help="per strand-read TSV")
    ap.add_argument("--summary", required=True, help="JSON summary")
    a = ap.parse_args()
    pats = {m: re.compile("(?=(" + "".join(IUPAC[c] for c in m) + "))") for m in MOTIFS}
    orients = ["read", "template"] if a.orient == "both" else [a.orient]

    recs = {}   # molecule -> list of per-strand result rows (keep everything, trim to bottom-k at the end)
    # orientation test accumulators: sum of ip at modified base / n, and sum of read-mean ip
    ot = {(m, o): [0.0, 0, 0.0] for m in MOTIFS for o in orients}
    n_lines = 0
    for line in sys.stdin:
        n_lines += 1
        f = line.rstrip("\n").split("\t")
        name, flag, cigar, seq = f[0], int(f[1]), f[5], f[9]
        mol, strand = name.rsplit("/", 1)
        ip = None
        for t in f[11:]:
            if t.startswith("ip:B:C,"):
                ip = np.array(t[7:].split(","), dtype=np.int32); break
        native = rc(seq) if flag & 16 else seq
        L = len(native)
        ok_ip = ip is not None and len(ip) == L
        mm = edge_mask(aligned_match_mask(cigar, L, flag), a.edge)
        if ok_ip:
            good = mm & (ip > 0)
            read_mean = float(ip[ip > 0].mean()) if (ip > 0).any() else 0.0
        else:
            good = np.zeros(L, bool); read_mean = 0.0
        row = {"molecule": mol, "strand": strand, "read_len": L, "has_ip": int(ok_ip),
               "frac_ip_zero": round(float((ip == 0).mean()), 4) if ok_ip else ""}
        for o in orients:
            s = native if o == "read" else rc(native)
            for m, k in MOTIFS.items():
                starts = np.array([x.start() for x in pats[m].finditer(s)], dtype=np.int64)
                pos = starts + k
                if o == "template":
                    pos = L - 1 - pos      # template index -> native-read index (where its ip is stored)
                use = good[pos] if len(pos) else np.zeros(0, bool)
                row[f"{m}_{o}_occ"] = len(pos)
                row[f"{m}_{o}_usable"] = int(use.sum())
                if ok_ip and use.any() and read_mean > 0:
                    acc = ot[(m, o)]
                    acc[0] += float(ip[pos[use]].sum()); acc[1] += int(use.sum()); acc[2] += read_mean * int(use.sum())
        recs.setdefault(mol, []).append(row)

    h = lambda s: int(hashlib.md5(s.encode()).hexdigest()[:15], 16)
    keep = sorted(recs, key=h)[:a.n]
    rows = [r for mol in keep for r in recs[mol]]
    cols = list(rows[0].keys())
    with open(a.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    summ = {"sam_records_read": n_lines, "molecules_seen": len(recs), "molecules_kept": len(keep),
            "strand_reads_kept": len(rows),
            "orientation_test": {f"{m}|{o}": {"sites": v[1], "mean_ip_modbase": round(v[0] / v[1], 2) if v[1] else None,
                                              "mean_ip_read": round(v[2] / v[1], 2) if v[1] else None,
                                              "ratio": round(v[0] / v[2], 3) if v[2] else None}
                                 for (m, o), v in ot.items()}}
    json.dump(summ, open(a.summary, "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
