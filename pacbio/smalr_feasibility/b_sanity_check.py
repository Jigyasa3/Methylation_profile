# Python 2.7 (SMALR env). Step (b) of the SMALR SMp feasibility check (2026-11-09): does the Elen2243 data load
# through the exact pbcore/pysam calls SMALR uses for BAM input? No SMp run, no methylation calls.
# Mirrors: smalr_multicontig.get_reference_contigs / check_contig_names, parse_mol_aligns.load_entries
# (get_fps, per-alignment attributes) and the BAM read filter (rq >= minAcc, len(ip) >= minSubreadLen, useZMW).
# Usage: python b_sanity_check.py <subset.bam (with .pbi)> <reference.fasta> [<reference.fasta> ...]
import sys
from collections import defaultdict, Counter
from itertools import groupby
import numpy as np
import pysam
from pbcore.io import openIndexedAlignmentFile

bam_fn, refs = sys.argv[1], sys.argv[2:]
res = []
def codecv1(v):   # PacBio CodecV1 8-bit -> frames (Ipd:CodecV1=ip in @RG DS)
    v = np.asarray(v, int); out = v.copy()
    for lo, base, step in ((64, 64, 2), (128, 192, 4), (192, 448, 8)):
        m = v >= lo; out[m] = base + step * (v[m] - lo)
    return out.astype(float)
def check(name, ok, detail=""):
    res.append((name, ok)); print "%-4s %-55s %s" % ("PASS" if ok else "FAIL", name, detail)

def fasta_headers(fn):   # smalr_multicontig.fasta_iter
    fh = open(fn)
    for is_h, grp in groupby(fh, lambda l: l[0] == ">"):
        if is_h:
            yield grp.next()[1:].strip()

ref_ok = None
for ref in refs:
    try:
        reader = openIndexedAlignmentFile(bam_fn, ref)
        contigs = set(map(lambda x: (x[3], x[2]), reader.referenceInfoTable))
        names = set(c[0] for c in contigs)
        missing = [h for h in fasta_headers(ref) if h not in names]
        check("contig names match (%s)" % ref.split("/")[-1], not missing,
              "BAM %s; FASTA headers not in BAM: %s" % (sorted(names), missing))
        if not missing: ref_ok = ref
    except Exception as e:
        check("open with pbcore + %s" % ref.split("/")[-1], False, repr(e))
if ref_ok is None:
    sys.exit("no usable reference")

# frame rate, exactly as get_fps() for BAM
h = pysam.AlignmentFile(bam_fn, "rb").header
rg_ds_l = h.as_dict()["RG"][0]["DS"].split(";")
try:
    fps = float(dict([(x.split("=")[0], x.split("=")[1]) for x in rg_ds_l])["FRAMERATEHZ"])
    check("FRAMERATEHZ parsed from @RG DS", fps > 0, "%s Hz" % fps)
except Exception as e:
    check("FRAMERATEHZ parsed from @RG DS", False, repr(e)); fps = None
check("single read group (SMALR reads RG[0] only)", len(h.as_dict()["RG"]) == 1, "%d RG" % len(h.as_dict()["RG"]))

reader = openIndexedAlignmentFile(bam_fn, ref_ok)
n = len(reader)
mols, strands, errs = defaultdict(list), Counter(), []
ip_orient = Counter(); passed_filter = 0; fails = Counter()
for i in range(n):
    aln = reader[i]
    try:
        tags = dict(aln.peer.tags)
        rq, ipt = tags["rq"], tags["ip"]
        if rq >= 0.8 and len(ipt) >= 100: passed_filter += 1
        mol = "%s_%s" % (aln.HoleNumber, aln.movieName)
        mols[mol].append(aln.peer.query_name.rsplit("/", 1)[-1])
        strands[0 if aln.isForwardStrand else 1] += 1
        ref_bases, read_bases = aln.reference(), aln.read()
        calls, rpos = aln.transcript(), list(aln.referencePositions())
        ipd = np.array(list(aln.IPD()), float)
        _ = aln.referenceInfo[3], min(aln.aStart, aln.aEnd), max(aln.aStart, aln.aEnd)
        L = len(calls)
        if not (len(ref_bases) == len(read_bases) == L == len(rpos) == len(ipd)):
            fails["array lengths differ"] += 1
        # raw ip tag = native read orientation, whole read. pbcore IPD(aligned=False) = native orientation,
        # aligned (clipped) part of the read. Native coords of the aligned part: fwd [qs,qe), rev [L-qe, L-qs).
        raw = codecv1(np.array(ipt, int)); Lr = len(raw)
        qs = aln.peer.query_alignment_start; qe = aln.peer.query_alignment_end
        nat = raw[qs:qe] if aln.isForwardStrand else raw[Lr - qe:Lr - qs]
        ipd_u = np.array(list(aln.IPD(aligned=False)), float)
        ip_orient["match" if len(ipd_u) == len(nat) and np.allclose(ipd_u, nat) else
                  "mismatch(len %d vs %d)" % (len(ipd_u), len(nat))] += 1
    except Exception as e:
        errs.append(repr(e))

check("pbcore opened BAM + .pbi", n > 0, "%d alignments" % n)
check("all SMALR alignment calls succeed", not errs, "%d errors %s" % (len(errs), errs[:2]))
check("per-alignment arrays consistent", not fails, dict(fails))
check("passes SMALR read filter (rq>=0.8, len(ip)>=100)", passed_filter == n, "%d / %d" % (passed_filter, n))
check("both strands present", strands[0] > 0 and strands[1] > 0, "fwd-aligned %d, rev-aligned %d" % (strands[0], strands[1]))
per_mol = Counter(len(v) for v in mols.values())
check("useZMW groups fwd+rev of a molecule together", per_mol.get(2, 0) > 0,
      "%d molecules; records per molecule: %s; record names per molecule e.g. %s" % (len(mols), dict(per_mol), mols.values()[0]))
check("pbcore IPD() == CodecV1-decoded ip tag", set(ip_orient) == {"match"}, dict(ip_orient))
ipd_all = np.concatenate([np.array(list(reader[i].IPD(aligned=False)), float) for i in range(n)])
check("IPD values non-degenerate", ipd_all.std() > 0, "aligned read bases, frames: median %.0f, zero %.1f%%, max %.0f" %
      (np.median(ipd_all), 100 * (ipd_all == 0).mean(), ipd_all.max()))
print "\n%d/%d checks passed" % (sum(ok for _, ok in res), len(res))
