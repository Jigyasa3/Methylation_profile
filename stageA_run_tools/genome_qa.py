#!/usr/bin/env python3
"""Genome quality assessment of the reference used for the homology searches (DefenseFinder, PADLOC,
MicrobeMod annotate_rm, REBASE BLASTP): is it a circular, complete, well-supported assembly?

Called by run_genome_qa.sh, which first runs the external tools (seqkit, QUAST, CheckM2, prodigal + hmmsearch
dnaA) and passes their outputs here. This script adds the read-level checks on the aligned methylation BAM
(step 1, minimap2) and writes the report. Python standard library only (+ samtools and minimap2 on PATH).

Checks
  1 assembly statistics     seqkit stats -a, N bases, the FASTA header topology tag, QUAST report
  2 completeness            CheckM2 completeness / contamination (MIMAG-style cut-offs, see VERDICTS below)
  3 circularity (per contig)
      * junction reads: primary alignments within END_WINDOW of one end whose supplementary alignment (SA tag)
        is within END_WINDOW of the other end = reads that run off the end and continue at the start.
        All reads, region queries only (fast).
      * end clipping: reads reaching the last / first 1 kb with >= MIN_CLIP bp soft/hard-clipped off the end,
        and how far from the contig end the clip point is (0 = ends trimmed exactly; a clip point well inside
        the contig means duplicated or missing sequence at the junction).
      * end overlap: the longest exact suffix == prefix, and minimap2 dovetail alignment of the last vs the
        first END_OVERLAP_SPAN bp (an un-trimmed circular assembly repeats its start at its end).
      * dnaA: prodigal + hmmsearch with KEGG K02313; finished genomes conventionally start at dnaA. An
        arbitrary start is not an error, only a convention.
  4 read support along the genome (all primary alignments)
      * coverage in WINDOW bp windows, scaled back to the full data: windows < LOW x median or > HIGH x median.
        Low = possible misassembly / deletion; high = collapsed repeat (rRNA operons, IS elements) or
        duplication. Contig-end windows of a circular contig are expected to be low (reads cannot span a
        linear cut), and are labelled so.
      * clip hotspots: windows where >= CLIP_FRAC of the reads (and >= CLIP_MIN reads) are clipped by
        >= MIN_CLIP bp at the same place = breakpoint (misassembly, structural variant or invertible region).
  5 alignment quality (all alignments; added 2026-11-09)
      * mapping summary: primary mapped / unmapped, secondary and supplementary alignments, split (chimeric)
        reads = primary alignments with an SA tag, strand balance, MAPQ distribution.
      * read length + clipping (primary alignments): read length distribution (from the CIGAR, so hard clips
        count), aligned fraction of each read, reads with >= MIN_CLIP bp clipped at one or both ends.
  Checks 4 and 5 share one pass over the BAM (samtools view without SEQ/QUAL and the MM/ML tags).

Outputs, all under --outdir (run_genome_qa.sh fills 1_assembly/, 2_checkm2/ and 3_circularity/dnaA files):
  <prefix>_genome_qa_report.txt, <prefix>_genome_qa_summary.tsv (one row per check), <prefix>_contigs.tsv
  1_assembly/      <prefix>_seqkit_stats.tsv, quast/
  2_checkm2/       checkm2/quality_report.tsv
  3_circularity/   <prefix>.faa (prodigal), <prefix>_K02313.tblout (dnaA)
  4_read_support/  <prefix>_coverage_windows.tsv, <prefix>_flagged_regions.tsv
  5_alignment/     <prefix>_alignment_summary.tsv, <prefix>_read_length_hist.tsv, <prefix>_mapq_hist.tsv,
                   <prefix>_aligned_fraction_hist.tsv
"""
import argparse
import array
import csv
import os
import re
import statistics as st
import subprocess
import sys

END_WINDOW = 20000      # bp from a contig end searched for junction reads
END_REACH = 1000        # a read "reaches" an end if its alignment ends within this many bp of it
MIN_CLIP = 500          # clipped bases that count as a clip (HiFi reads are ~10-20 kb)
END_OVERLAP_SPAN = 50000
WINDOW = 1000
READLEN_BIN = 1000      # read length histogram bin (bp)
LOW, HIGH = 0.25, 2.5
CLIP_FRAC, CLIP_MIN = 0.05, 10
# VERDICTS: CheckM2 -> MIMAG (Bowers et al. 2017) high quality >90% complete and <5% contaminated
# (MIMAG high quality also needs 23S/16S/5S rRNA and >=18 tRNAs, which this script does not check);
# medium >=50% and <10%.

CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def sh(cmd, stderr=subprocess.PIPE):
    return subprocess.run(cmd, check=True, text=True, stdout=subprocess.PIPE, stderr=stderr).stdout


def read_fasta(path):
    seqs, heads, name, buf = {}, {}, None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
                heads[name] = line[1:]
            elif line:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs, heads


def cigar_parts(cigar):
    """(left clip, reference span, right clip)"""
    ops = CIG.findall(cigar)
    lc = sum(int(n) for n, o in ops[:2] if o in "SH") if ops and ops[0][1] in "SH" else 0
    rc = sum(int(n) for n, o in ops[-2:] if o in "SH") if ops and ops[-1][1] in "SH" else 0
    span = sum(int(n) for n, o in ops if o in "MDN=X")
    return lc, span, rc


def sam_lines(cmd):
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        yield line.split("\t", 11)
    if p.wait():
        sys.exit(f"ERROR: {' '.join(cmd)} exited {p.returncode}")


# ---- 3. circularity ----------------------------------------------------------------------------------------
def junction_reads(bam, ctg, L, threads):
    w = min(END_WINDOW, L // 2)
    split, reach = set(), {"end": 0, "start": 0}
    clipped, clip_dist = {"end": 0, "start": 0}, {"end": [], "start": []}
    for side, region in (("end", f"{ctg}:{L - w + 1}-{L}"), ("start", f"{ctg}:1-{w}")):
        for c in sam_lines(["samtools", "view", "-@", str(threads), "-F", "0x904", bam, region]):
            pos = int(c[3]); lc, span, rc = cigar_parts(c[5]); end = pos + span - 1
            tags = c[11] if len(c) > 11 else ""
            m = re.search(r"SA:Z:([^\t\n]+)", tags)
            if m:
                for sa in m.group(1).rstrip(";").split(";"):
                    r, p = sa.split(",")[:2]
                    if r == ctg and ((side == "end" and int(p) <= w) or (side == "start" and int(p) > L - w)):
                        split.add(c[0])
            if side == "end" and end > L - END_REACH:
                reach["end"] += 1
                if rc >= MIN_CLIP:
                    clipped["end"] += 1; clip_dist["end"].append(L - end)
            if side == "start" and pos <= END_REACH:
                reach["start"] += 1
                if lc >= MIN_CLIP:
                    clipped["start"] += 1; clip_dist["start"].append(pos - 1)
    return len(split), reach, clipped, {k: (st.median(v) if v else None) for k, v in clip_dist.items()}


def end_overlap(seq, outdir, ctg):
    L = len(seq); span = min(END_OVERLAP_SPAN, L // 2)
    exact = 0
    for k in range(span, 9, -1):
        if seq.endswith(seq[:k]):
            exact = k
            break
    a, b = os.path.join(outdir, f".{ctg}_start.fa"), os.path.join(outdir, f".{ctg}_end.fa")
    with open(a, "w") as f:
        f.write(f">start\n{seq[:span]}\n")
    with open(b, "w") as f:
        f.write(f">end\n{seq[-span:]}\n")
    best = None
    try:   # query = last span bp, target = first span bp; a dovetail = query runs to its end, target from its start
        for line in sh(["minimap2", "-c", "-x", "asm5", "--secondary=no", a, b], stderr=subprocess.DEVNULL).splitlines():
            q = line.split("\t")
            qlen, qe, ts, alen, nmatch = int(q[1]), int(q[3]), int(q[7]), int(q[10]), int(q[9])
            if q[4] == "+" and qe >= qlen - 100 and ts <= 100 and alen >= 500:
                if not best or alen > best[0]:
                    best = (alen, round(100 * nmatch / alen, 2))
    finally:
        for f in (a, b):
            os.remove(f)
    return exact, best


def dnaa_hit(tblout, faa, threshold):
    """best K02313 hit >= threshold: (protein, contig, start, end, strand, score)"""
    if not tblout or not os.path.exists(tblout):
        return None
    best = None
    for line in open(tblout):
        if line.startswith("#"):
            continue
        f = line.split()
        if float(f[5]) >= threshold and (not best or float(f[5]) > best[1]):
            best = (f[0], float(f[5]))
    if not best:
        return None
    for line in open(faa):
        if line.startswith(">" + best[0] + " "):
            _, s, e, strand = [x.strip() for x in line[1:].split("#")[:4]]
            return best[0], best[0].rsplit("_", 1)[0], int(s), int(e), "+" if strand == "1" else "-", best[1]
    return None


# ---- 4. read support along the genome ------------------------------------------------------------------------
def full_pass(bam, seqs, threads):
    """One pass over every alignment record: per-window coverage and clip counts (primary alignments) and the
    alignment-quality statistics. SEQ, QUAL and the MM/ML tags are dropped before Python sees the records."""
    cov = {c: [0] * (len(s) // WINDOW + 1) for c, s in seqs.items()}
    clips = {c: [0] * (len(s) // WINDOW + 1) for c, s in seqs.items()}
    q = {"records": 0, "primary": 0, "primary_unmapped": 0, "secondary": 0, "supplementary": 0, "split": 0,
         "forward": 0, "reverse": 0, "clip_one_end": 0, "clip_both_ends": 0}
    mapq = [0] * 256
    lens, afrac = array.array("I"), array.array("f")
    view = subprocess.Popen(["samtools", "view", "-@", str(threads), "-x", "MM", "-x", "ML", bam],
                            stdout=subprocess.PIPE)
    cut = subprocess.Popen(["cut", "-f1-6,12-"], stdin=view.stdout, stdout=subprocess.PIPE, text=True,
                           bufsize=1 << 20)
    view.stdout.close()
    for line in cut.stdout:
        c = line.split("\t", 6)
        q["records"] += 1
        flag = int(c[1])
        if flag & 0x100:
            q["secondary"] += 1; continue
        if flag & 0x800:
            q["supplementary"] += 1; continue
        q["primary"] += 1
        if flag & 0x4:
            q["primary_unmapped"] += 1; continue
        ctg = c[2]; mapq[int(c[4])] += 1
        q["reverse" if flag & 0x10 else "forward"] += 1
        if len(c) > 6 and "SA:Z:" in c[6]:
            q["split"] += 1
        ops = CIG.findall(c[5])
        lc = rc = span = qlen = 0
        for k, (n, o) in enumerate(ops):
            n = int(n)
            if o in "MDN=X":
                span += n
            if o in "MI=XSH":
                qlen += n
            if o in "SH":
                if k <= 1 and all(x[1] in "SH" for x in ops[:k + 1]):
                    lc += n
                else:
                    rc += n
        lens.append(qlen); afrac.append((qlen - lc - rc) / qlen if qlen else 0)
        big = (lc >= MIN_CLIP) + (rc >= MIN_CLIP)
        if big == 1:
            q["clip_one_end"] += 1
        elif big == 2:
            q["clip_both_ends"] += 1
        if ctg not in cov:
            continue
        pos = int(c[3]) - 1; end = pos + span
        for w in range(pos // WINDOW, (end - 1) // WINDOW + 1):
            cov[ctg][w] += min(end, (w + 1) * WINDOW) - max(pos, w * WINDOW)
        if lc >= MIN_CLIP:
            clips[ctg][pos // WINDOW] += 1
        if rc >= MIN_CLIP:
            clips[ctg][(end - 1) // WINDOW] += 1
    if cut.wait() or view.wait():
        sys.exit(f"ERROR: samtools view | cut failed on {bam}")
    return cov, clips, q, mapq, lens, afrac


def n50(values):
    v = sorted(values, reverse=True); half, run = sum(v) / 2, 0
    for x in v:
        run += x
        if run >= half:
            return x
    return 0


def flag_windows(seqs, cov, clips, frac):
    rows, regions = [], []
    for ctg, s in seqs.items():
        L = len(s); nw = len(cov[ctg])
        wlen = [min(WINDOW, L - i * WINDOW) for i in range(nw)]
        depth = [cov[ctg][i] / wlen[i] / frac if wlen[i] else 0 for i in range(nw)]
        inner = [d for i, d in enumerate(depth) if 0 < i < nw - 1 and wlen[i] == WINDOW] or depth
        med = st.median(inner)
        for i in range(nw):
            if not wlen[i]:
                continue
            read_depth = cov[ctg][i] / wlen[i] / frac
            flags = []
            if depth[i] < LOW * med:
                flags.append("low_coverage")
            if depth[i] > HIGH * med:
                flags.append("high_coverage")
            if clips[ctg][i] >= max(CLIP_MIN, CLIP_FRAC * read_depth):
                flags.append("clip_hotspot")
            at_end = i == 0 or i >= nw - 1 or (i == nw - 2 and wlen[nw - 1] < WINDOW // 2)
            rows.append({"contig": ctg, "start": i * WINDOW + 1, "end": i * WINDOW + wlen[i],
                         "depth": round(depth[i], 1), "depth_vs_median": round(depth[i] / med, 3) if med else "",
                         "clipped_reads": clips[ctg][i], "reads": round(read_depth, 1),
                         "flags": ",".join(flags), "contig_end": "yes" if at_end else ""})
        # merge adjacent flagged windows with the same flags
        cur = None
        for r in [r for r in rows if r["contig"] == ctg]:
            if r["flags"] and cur and cur["flags"] == r["flags"] and cur["end"] + 1 == r["start"]:
                cur["end"] = r["end"]; cur["min_depth"] = min(cur["min_depth"], r["depth"])
                cur["max_depth"] = max(cur["max_depth"], r["depth"]); cur["clipped"] += r["clipped_reads"]
                cur["contig_end"] = cur["contig_end"] or r["contig_end"]
            else:
                if cur:
                    regions.append(cur)
                cur = ({"contig": ctg, "start": r["start"], "end": r["end"], "flags": r["flags"],
                        "min_depth": r["depth"], "max_depth": r["depth"], "clipped": r["clipped_reads"],
                        "contig_end": r["contig_end"], "median_depth": round(med, 1)} if r["flags"] else None)
        if cur:
            regions.append(cur)
    return rows, regions


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader(); w.writerows(rows)


def read_tsv(path):
    if not path or not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True); ap.add_argument("--bam", required=True)
    ap.add_argument("--outdir", required=True); ap.add_argument("--prefix", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--seqkit-stats"); ap.add_argument("--quast-report"); ap.add_argument("--checkm2-report")
    ap.add_argument("--dnaa-tblout"); ap.add_argument("--proteins"); ap.add_argument("--dnaa-threshold", type=float, default=129.33)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    seqs, heads = read_fasta(a.ref)
    G = sum(len(s) for s in seqs.values())
    for d in ("3_circularity", "4_read_support", "5_alignment"):
        os.makedirs(os.path.join(a.outdir, d), exist_ok=True)
    out = lambda n, sub="": os.path.join(a.outdir, sub, f"{a.prefix}_{n}")
    R, summary = [], []
    add = lambda check, value, verdict, note="": summary.append({"check": check, "value": value, "verdict": verdict, "note": note})

    R += [f"Genome quality assessment: {a.prefix}", f"reference: {a.ref}", f"reads:     {a.bam}", ""]

    # 1. assembly statistics
    R.append("== 1. Assembly statistics")
    contigs = []
    for c, s in seqs.items():
        topo = re.search(r"\[topology=(\w+)\]", heads[c])
        nN = s.count("N"); other = len(s) - sum(s.count(b) for b in "ACGTN")
        contigs.append({"contig": c, "length": len(s), "GC_percent": round(100 * (s.count("G") + s.count("C")) / max(1, len(s) - nN), 2),
                        "N_bases": nN, "other_IUPAC_bases": other, "header_topology": topo.group(1) if topo else "not stated",
                        "header": heads[c]})
    for k in contigs:
        R.append(f"  {k['contig']}: {k['length']:,} bp, GC {k['GC_percent']}%, N {k['N_bases']}, other IUPAC {k['other_IUPAC_bases']}, "
                 f"header topology: {k['header_topology']}")
    st_rows = read_tsv(a.seqkit_stats)
    if st_rows:
        r = st_rows[0]
        R.append(f"  seqkit: {r.get('num_seqs')} sequence(s), total {int(r.get('sum_len', 0)):,} bp, N50 {int(r.get('N50', 0)):,}, "
                 f"longest {int(r.get('max_len', 0)):,}")
    if a.quast_report and os.path.exists(a.quast_report):
        keep = ("# contigs", "Total length", "Largest contig", "N50", "L50", "GC (%)", "# N's per 100 kbp")
        for line in open(a.quast_report):
            k, _, v = line.rstrip("\n").partition("\t")
            if k in keep:
                R.append(f"  QUAST {k}: {v}")
    gaps = sum(k["N_bases"] for k in contigs)
    add("contigs", len(contigs), "single contig" if len(contigs) == 1 else f"{len(contigs)} contigs")
    add("total length", G, "")
    add("N bases (gaps)", gaps, "no gaps" if gaps == 0 else "has gaps")
    R.append("")

    # 2. completeness / contamination
    R.append("== 2. CheckM2 completeness / contamination")
    cm = read_tsv(a.checkm2_report)
    if cm:
        r = cm[0]; comp, cont = float(r["Completeness"]), float(r["Contamination"])
        v = ("high quality (>90% complete, <5% contamination)" if comp > 90 and cont < 5 else
             "medium quality (>=50%, <10%)" if comp >= 50 and cont < 10 else "low quality")
        R.append(f"  completeness {comp}% | contamination {cont}% | model {r.get('Completeness_Model_Used', '')}")
        R.append(f"  coding density {r.get('Coding_Density', '')} | genome size {r.get('Genome_Size', '')} | GC {r.get('GC_Content', '')}")
        R.append(f"  -> {v} (MIMAG thresholds; rRNA/tRNA presence, also part of MIMAG high quality, not checked)")
        add("CheckM2 completeness %", comp, v.split(" (")[0]); add("CheckM2 contamination %", cont, "")
    else:
        R.append("  CheckM2 report not found"); add("CheckM2", "", "not run")
    R.append("")

    # 3. circularity
    R.append("== 3. Circularity (per contig)")
    dn = dnaa_hit(a.dnaa_tblout, a.proteins, a.dnaa_threshold) if a.proteins else None
    for k in contigs:
        c, L = k["contig"], k["length"]
        nsplit, reach, clipped, cdist = junction_reads(a.bam, c, L, a.threads)
        exact, mm = end_overlap(seqs[c], os.path.join(a.outdir, "3_circularity"), c)
        circ = "circular (reads span the end-to-start junction)" if nsplit >= 10 else (
            "weak support for circularity" if nsplit > 0 else "no read evidence for circularity")
        k.update({"junction_split_reads": nsplit, "reads_reaching_end": reach["end"], "end_clipped": clipped["end"],
                  "reads_reaching_start": reach["start"], "start_clipped": clipped["start"],
                  "median_clip_offset_end": cdist["end"], "median_clip_offset_start": cdist["start"],
                  "exact_end_overlap_bp": exact, "minimap2_end_overlap": f"{mm[0]} bp at {mm[1]}%" if mm else "none",
                  "circularity": circ})
        R.append(f"  {c} ({L:,} bp; header says {k['header_topology']}): {circ}")
        R.append(f"    split reads joining the last {min(END_WINDOW, L // 2):,} bp to the first: {nsplit}")
        R.append(f"    reads reaching the end: {reach['end']}, of which clipped >= {MIN_CLIP} bp past it: {clipped['end']}"
                 f" (median clip point {cdist['end']} bp before the end)")
        R.append(f"    reads reaching the start: {reach['start']}, of which clipped >= {MIN_CLIP} bp before it: {clipped['start']}"
                 f" (median clip point {cdist['start']} bp after the start)")
        trimmed = (exact < 10 and not mm)
        R.append(f"    end overlap: exact suffix==prefix {exact} bp; minimap2 dovetail {k['minimap2_end_overlap']} -> "
                 + ("ends are trimmed (no duplicated sequence at the junction)" if trimmed else
                    "the start is repeated at the end: trim this overlap before treating the contig as circular"))
        add(f"{c} circularity", nsplit, circ.split(" (")[0], f"header topology={k['header_topology']}")
        add(f"{c} end overlap bp", max(exact, mm[0] if mm else 0), "trimmed" if trimmed else "duplicated junction")
    if dn:
        prot, ctg, s, e, strand, score = dn
        dist = s - 1 if strand == "+" else None
        R.append(f"  dnaA (KEGG K02313, score {score} >= {a.dnaa_threshold}): {prot} on {ctg}, {s:,}-{e:,} ({strand} strand)")
        at_start = (strand == "+" and s <= 1000)
        R.append("    -> sequence starts at dnaA (conventional)" if at_start else
                 "    -> sequence does not start at dnaA: the start is arbitrary. Not an error; finished genomes are usually "
                 "rotated to start at dnaA (e.g. circlator fixstart, dnaapler).")
        add("dnaA position", f"{ctg}:{s}-{e}({strand})", "starts at dnaA" if at_start else "arbitrary start")
    else:
        R.append("  dnaA: no K02313 hit above the threshold"); add("dnaA position", "", "not found")
    R.append("")

    # 4. coverage / clip hotspots
    R.append(f"== 4. Read support along the genome (primary alignments, {WINDOW} bp windows)")
    frac = 1.0   # all primary alignments (flag_windows keeps the scaling factor)
    cov, clips, q, mapq, lens, afrac = full_pass(a.bam, seqs, a.threads)
    rows, regions = flag_windows(seqs, cov, clips, frac)
    write_tsv(out("coverage_windows.tsv", "4_read_support"), rows, ["contig", "start", "end", "depth", "depth_vs_median",
              "reads", "clipped_reads", "flags", "contig_end"])
    write_tsv(out("flagged_regions.tsv", "4_read_support"), regions, ["contig", "start", "end", "flags", "min_depth", "max_depth",
              "median_depth", "clipped", "contig_end"])
    R.append(f"  all {q['primary'] - q['primary_unmapped']:,} primary alignments (no subsampling)")
    for k in contigs:
        d = [r["depth"] for r in rows if r["contig"] == k["contig"]]
        inner = d[1:-1] or d
        med = st.median(inner); cv = st.pstdev(inner) / st.mean(inner) if st.mean(inner) else 0
        k.update({"median_depth": round(med, 1), "depth_cv": round(cv, 3)})
        R.append(f"  {k['contig']}: median depth {med:,.0f}x, coefficient of variation {cv:.3f}, "
                 f"min window {min(inner):,.0f}x, max window {max(inner):,.0f}x")
    inner_regions = [r for r in regions if not r["contig_end"]]
    end_regions = [r for r in regions if r["contig_end"]]
    R.append(f"  flagged regions (low < {LOW}x median, high > {HIGH}x median, clip hotspot >= {int(100 * CLIP_FRAC)}% "
             f"of reads clipped >= {MIN_CLIP} bp): {len(inner_regions)} inside contigs, {len(end_regions)} at contig ends")
    for r in regions:
        R.append(f"    {r['contig']}:{r['start']:,}-{r['end']:,}  {r['flags']:<28} depth {r['min_depth']:,.0f}-{r['max_depth']:,.0f}x "
                 f"(median {r['median_depth']:,.0f}x), clipped reads {r['clipped']}"
                 + ("  [contig end: expected at the cut of a circular contig]" if r["contig_end"] else ""))
    add("median depth", contigs[0].get("median_depth"), "")
    add("flagged regions inside contigs", len(inner_regions),
        "none" if not inner_regions else "inspect (possible misassembly, repeat or structural variant)",
        "; ".join(f"{r['contig']}:{r['start']}-{r['end']} {r['flags']}" for r in inner_regions))
    R.append("")

    # 5. alignment quality
    R.append("== 5. Alignment quality (all alignments in the BAM)")
    pm = q["primary"] - q["primary_unmapped"]; pct = lambda x, n: 100 * x / n if n else 0
    mq0, mq60 = mapq[0], sum(mapq[60:]); mq20 = sum(mapq[20:])
    sl = sorted(lens); ln = len(sl)
    pctl = lambda v, p: v[min(len(v) - 1, int(p / 100 * len(v)))] if v else 0
    af = sorted(afrac)
    metrics = [
        ("alignment records", q["records"], ""), ("primary reads", q["primary"], ""),
        ("primary mapped", pm, f"{pct(pm, q['primary']):.3f}%"),
        ("primary unmapped", q["primary_unmapped"], f"{pct(q['primary_unmapped'], q['primary']):.3f}%"),
        ("secondary alignments", q["secondary"], f"{pct(q['secondary'], q['primary']):.2f}% of primary reads"),
        ("supplementary alignments", q["supplementary"], f"{pct(q['supplementary'], q['primary']):.2f}% of primary reads"),
        ("split reads (primary with SA tag)", q["split"], f"{pct(q['split'], pm):.2f}% of mapped reads"),
        ("forward / reverse strand", f"{q['forward']} / {q['reverse']}", f"{pct(q['forward'], pm):.2f}% forward"),
        ("MAPQ 0", mq0, f"{pct(mq0, pm):.2f}%"), ("MAPQ >= 20", mq20, f"{pct(mq20, pm):.2f}%"),
        ("MAPQ >= 60", mq60, f"{pct(mq60, pm):.2f}%"),
        ("read length mean", round(sum(sl) / ln) if ln else 0, "bp"), ("read length median", pctl(sl, 50), "bp"),
        ("read length N50", n50(sl), "bp"), ("read length 5th / 95th percentile", f"{pctl(sl, 5)} / {pctl(sl, 95)}", "bp"),
        ("read length min / max", f"{sl[0] if ln else 0} / {sl[-1] if ln else 0}", "bp"),
        ("total read bases (primary)", sum(sl), "bp"),
        ("aligned fraction median", round(pctl(af, 50), 4), "of read length"),
        ("aligned fraction 5th percentile", round(pctl(af, 5), 4), ""),
        ("reads with aligned fraction < 0.9", sum(1 for x in af if x < 0.9), f"{pct(sum(1 for x in af if x < 0.9), ln):.2f}%"),
        (f"reads clipped >= {MIN_CLIP} bp at one end", q["clip_one_end"], f"{pct(q['clip_one_end'], pm):.2f}%"),
        (f"reads clipped >= {MIN_CLIP} bp at both ends", q["clip_both_ends"], f"{pct(q['clip_both_ends'], pm):.2f}%"),
    ]
    write_tsv(out("alignment_summary.tsv", "5_alignment"), [{"metric": m, "value": v, "note": n} for m, v, n in metrics],
              ["metric", "value", "note"])
    for m, v, n in metrics:
        R.append(f"  {m:<40} {v:>14}  {n}")
    mapped_ok = pct(pm, q["primary"]) >= 99
    R.append(f"  -> {'nearly all reads map' if mapped_ok else 'many reads do not map'} "
             f"({pct(pm, q['primary']):.2f}%); {pct(mq60, pm):.1f}% of mapped reads have MAPQ >= 60; "
             f"{pct(q['split'], pm):.2f}% are split; median {100 * pctl(af, 50):.1f}% of each read aligns")
    add("primary reads mapped %", round(pct(pm, q["primary"]), 3),
        "nearly all reads map (>= 99%)" if mapped_ok else "below 99%: check for contamination or a wrong reference")
    add("MAPQ >= 60 %", round(pct(mq60, pm), 2), "")
    add("split reads %", round(pct(q["split"], pm), 2), "")
    add("read length N50", n50(sl), "")
    add("aligned fraction median", round(pctl(af, 50), 4), "")
    hist = {}
    for x in sl:
        hist[x // READLEN_BIN] = hist.get(x // READLEN_BIN, 0) + 1
    write_tsv(out("read_length_hist.tsv", "5_alignment"), [{"bin_start": b * READLEN_BIN, "bin_end": (b + 1) * READLEN_BIN - 1, "reads": n}
              for b, n in sorted(hist.items())], ["bin_start", "bin_end", "reads"])
    write_tsv(out("mapq_hist.tsv", "5_alignment"), [{"mapq": i, "reads": n} for i, n in enumerate(mapq) if n], ["mapq", "reads"])
    ah = {}
    for x in af:
        b = min(99, int(x * 100)) if x >= 0.5 else -1
        ah[b] = ah.get(b, 0) + 1
    write_tsv(out("aligned_fraction_hist.tsv", "5_alignment"), [{"aligned_fraction": ("<0.50" if b < 0 else f"{b / 100:.2f}-{(b + 1) / 100:.2f}"),
              "reads": n} for b, n in sorted(ah.items())], ["aligned_fraction", "reads"])
    R.append("")

    write_tsv(out("contigs.tsv"), contigs, list(contigs[0].keys()))
    write_tsv(out("genome_qa_summary.tsv"), summary, ["check", "value", "verdict", "note"])
    R.append("== Summary")
    R += [f"  {s['check']:<34} {str(s['value']):<22} {s['verdict']}" + (f"  ({s['note']})" if s["note"] else "") for s in summary]
    with open(out("genome_qa_report.txt"), "w") as f:
        f.write("\n".join(R) + "\n")
    print("\n".join(R))


if __name__ == "__main__":
    main()
