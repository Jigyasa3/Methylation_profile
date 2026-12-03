"""Compare DefenseFinder systems.tsv vs PADLOC padloc.csv.

A system is shared when both tools call it on overlapping proteins (gene IDs).
Types are harmonised names; a type is "common" if at least one locus is shared.
PADLOC PDC-S## candidates are kept and counted as PADLOC types.
Harmonised type: a DefenseFinder system takes DF_NAMES[subtype] (else its subtype). A PADLOC system that
overlaps DefenseFinder systems takes their type; an unpaired PADLOC system takes the type its PADLOC name
was paired with elsewhere in this genome, else PL_NAMES[system] (else its own name). So PADLOC RM_type_II
loci DefenseFinder missed are counted under the shared type, not listed as a separate PADLOC-only type.
Loci are written _<first>-_<last>, prefixed with the contig when the genome has more than one.
DefenseFinder and PADLOC must use the same gene ids: pass the remap_defensefinder_ids.py systems.tsv when
DefenseFinder's own gene call numbered the genes differently (JMH).
Usage: compare_DefenseFinder_vs_PADLOC_defense_types.py <df_systems.tsv> <padloc.csv> <outdir> [prefix=ecoli_MG1655]
"""
import csv
import re
import sys
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

df_path, pl_path, outdir = sys.argv[1], sys.argv[2], Path(sys.argv[3])
prefix = sys.argv[4] if len(sys.argv) > 4 else "ecoli_MG1655"
SHARED = f"{prefix}_defense_types_shared_DefenseFinder_and_PADLOC.csv"
ONE_TOOL = f"{prefix}_defense_types_found_by_only_one_tool_DefenseFinder_vs_PADLOC.csv"
SHARED_COLS = ["defense_type", "defensefinder_name", "padloc_name", "shared_loci", "defensefinder_count",
               "padloc_count", "note"]
ONE_TOOL_COLS = ["tool", "defense_type", "tool_name", "count", "loci", "padloc_candidate_PDC"]

# tool-specific name -> harmonised type
DF_NAMES = {
    "Lit": "Lit", "Other_Type_IV": "RM Type IV", "McrBC": "RM Type IV (McrBC)",
    "Hachiman": "Hachiman", "RnlAB": "RnlAB", "CAS_Class1-Subtype-I-E": "Cas Type I-E",
    "MazEF": "MazEF", "N6_RM_Type_I": "RM Type I",
}
PL_NAMES = {
    "Lit": "Lit", "RM_type_IV": "RM Type IV", "RM_type_I": "RM Type I",
    "hachiman_type_I": "Hachiman", "cas_type_I-E": "Cas Type I-E",
    "VSPR": "VSPR", "druantia_type_III": "Druantia Type III",
}


def contig(g):
    return g.rsplit("_", 1)[0].removeprefix("DFonly-")


def gene_num(g):
    return int(g.rsplit("_", 1)[1])


def natural(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


def gene_span(genes):
    parts = []
    for c in sorted({contig(g) for g in genes}, key=natural):
        n = sorted(gene_num(g) for g in genes if contig(g) == c)
        span = f"_{n[0]}" if n[0] == n[-1] else f"_{n[0]}-_{n[-1]}"
        parts.append(f"{c}:{span}" if MULTI_CONTIG else span)
    return ", ".join(parts)


df_sys = []
for r in csv.DictReader(open(df_path), delimiter="\t"):
    df_sys.append({"tool_name": r["subtype"], "type": DF_NAMES.get(r["subtype"], r["subtype"]),
                   "genes": set(r["protein_in_syst"].split(","))})

pl_by_id = OrderedDict()
for r in csv.DictReader(open(pl_path)):
    s = pl_by_id.setdefault(r["system.number"], {"tool_name": r["system"], "genes": set(),
                                                 "start": int(r["start"]), "end": int(r["end"])})
    s["genes"].add(r["target.name"])
    s["start"], s["end"] = min(s["start"], int(r["start"])), max(s["end"], int(r["end"]))
pl_sys = list(pl_by_id.values())

MULTI_CONTIG = len({contig(g) for s in df_sys + pl_sys for g in s["genes"]}) > 1

# pair systems by gene overlap
pairs = []
for d in df_sys:
    for p in pl_sys:
        if d["genes"] & p["genes"]:
            pairs.append((d, p))
            d["matched"] = p["matched"] = True

# PADLOC types: from the DefenseFinder partner(s), else what the same PADLOC name paired with, else PL_NAMES
partner_types = defaultdict(Counter)
name_types = defaultdict(Counter)
for d, p in pairs:
    partner_types[id(p)][d["type"]] += 1
    name_types[p["tool_name"]][d["type"]] += 1
for s in pl_sys:
    if s.get("matched"):
        s["type"] = partner_types[id(s)].most_common(1)[0][0]
    elif s["tool_name"] in name_types:
        s["type"] = name_types[s["tool_name"]].most_common(1)[0][0]
    else:
        s["type"] = PL_NAMES.get(s["tool_name"], s["tool_name"])  # PDC-S## kept as-is

# harmonised type for a shared locus: DefenseFinder subtype name family
common = OrderedDict()
for d, p in pairs:
    t = d["type"]
    common.setdefault(t, {"df_names": set(), "pl_names": set(), "loci": []})
    common[t]["df_names"].add(d["tool_name"])
    common[t]["pl_names"].add(p["tool_name"])
    common[t]["loci"].append(gene_span(d["genes"] | p["genes"]))


def count(systems, t):
    return sum(1 for s in systems if s["type"] == t)


common_rows = []
for t, c in common.items():
    extra_pl = [gene_span(p["genes"]) for p in pl_sys if p["type"] == t and not p.get("matched")]
    extra_df = [gene_span(d["genes"]) for d in df_sys if d["type"] == t and not d.get("matched")]
    note = []
    if extra_df:
        note.append("DefenseFinder-only extra locus " + ", ".join(extra_df))
    if extra_pl:
        note.append("PADLOC-only extra locus " + ", ".join(extra_pl))
    common_rows.append({
        "defense_type": t,
        "defensefinder_name": "; ".join(sorted(c["df_names"])),
        "padloc_name": "; ".join(sorted(c["pl_names"] | {p["tool_name"] for p in pl_sys if p["type"] == t})),
        "shared_loci": "; ".join(c["loci"]),
        "defensefinder_count": count(df_sys, t),
        "padloc_count": count(pl_sys, t),
        "note": "; ".join(note),
    })

unique_rows = []
for tool, systems in (("DefenseFinder", df_sys), ("PADLOC", pl_sys)):
    by_type = OrderedDict()
    for s in systems:
        if s["type"] in common:
            continue
        by_type.setdefault(s["type"], []).append(s)
    for t, ss in by_type.items():
        unique_rows.append({
            "tool": tool,
            "defense_type": t,
            "tool_name": "; ".join(sorted({s["tool_name"] for s in ss})),
            "count": len(ss),
            "loci": "; ".join(gene_span(s["genes"]) for s in ss),
            "padloc_candidate_PDC": "yes" if t.startswith("PDC-") else "no",
        })

outdir.mkdir(parents=True, exist_ok=True)
for name, cols, rows in ((SHARED, SHARED_COLS, common_rows), (ONE_TOOL, ONE_TOOL_COLS, unique_rows)):
    with open(outdir / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

n_df_u = sum(r["tool"] == "DefenseFinder" for r in unique_rows)
n_pl_u = sum(r["tool"] == "PADLOC" for r in unique_rows)
print(f"systems: DefenseFinder {len(df_sys)}, PADLOC {len(pl_sys)}; shared loci {len(pairs)}")
print(f"types: common {len(common_rows)}, DefenseFinder-only {n_df_u}, PADLOC-only {n_pl_u} "
      f"(of which PDC {sum(r['padloc_candidate_PDC'] == 'yes' for r in unique_rows)})")
for name in (SHARED, ONE_TOOL):
    print("\n" + name)
    print(open(outdir / name).read())
