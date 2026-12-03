# Methylation_profile

Scripts to annotate a bacterial genome for **anti-phage defense systems**,
**restriction–modification (RM) genes**, and **DNA methylation motifs** — both
the motifs *observed* from nanopore or PacBio modified-base calls and the motifs
*predicted* from RM-gene homology to REBASE.

The workflow and the order of the steps are documented in
[`docs/RUN_ORDER.md`](docs/RUN_ORDER.md), which is the authoritative reference;
this README is the orientation layer on top of it.

---

## What it produces

For one genome:

* the defense systems called by **two independent tools**, DefenseFinder and
  PADLOC, and a reconciliation of the two;
* **RM genes** from MicrobeMod `annotate_rm`;
* **predicted recognition motifs**, by BLASTP of the defense proteins against
  REBASE;
* **observed methylation motifs** from nanopore reads (6mA, 5mC, 4mC), or from
  PacBio HiFi reads (jasmine 6mA + SMRT Link kinetics: m6A, m4C) with the
  [`pacbio/`](pacbio/) pipeline;
* heatmaps combining the evidence sources, plus cross-checks that
  recompute every plotted value from the inputs;
* (added 2026-11-09) a genome-QA report on the assembly, per-site methylation
  evidence at every candidate motif, a DNA-defense-system heatmap, the domain
  architecture of every DNA MTase / restriction endonuclease, and R-M system maps.

Motifs are labelled by evidence source: `MM-obs` (observed methylation, MicrobeMod),
`PB-obs` (observed methylation, PacBio kinetics; PacBio only), `MM-REBASE` and
`PAD+DF` (both homology). **Keep that distinction in any figure** — a predicted
motif is not an observed one.

---

## Two routes, depending on your data

| You have | Steps you can run | Motif evidence |
|---|---|---|
| Assembly only (e.g. a RefSeq genome) | 2, 3, 4, 6, 7, 9, 10, 14, 15 | predicted only (`MM-REBASE`, `PAD+DF`) |
| Assembly **+ nanopore reads with MM/ML tags** | all steps, 1–21 (main folders) | predicted **and** observed |
| Assembly **+ PacBio HiFi BAM** (jasmine MM/ML tags, `--keep-kinetics`) | all steps + 5k, 8p, 16 ([`pacbio/`](pacbio/)) | predicted **and** observed (two independent methylation callers) |

Steps 1, 1q (read checks), 5 and 17 are the ones that need reads. Everything else works from
sequence alone.

---

## Layout

| Folder | Contents |
|---|---|
| `stageA_run_tools/` | thin wrappers that run DefenseFinder, PADLOC, MicrobeMod `annotate_rm`, MicrobeMod `call_methylation`, and the BAM alignment |
| `stageB_postprocess/` | per-tool post-processing: filter PADLOC to complete systems, compare DefenseFinder with PADLOC, combine MicrobeMod motifs with its RM genes, methylation-run comparisons |
| `stageC_motifs_plots/` | REBASE motif assignment, the motif-informative filter, tool-vs-MicrobeMod comparison, the heatmaps and the cross-checks |
| `drivers/` | end-to-end drivers that run a whole sample through the ordered steps |
| nanopore (`stageA_run_tools/`, `stageB_postprocess/`, `stageC_motifs_plots/`, `drivers/`) | **the nanopore pipeline** (also for assembly-only runs): the four folders above, steps 1, 1q, 2–21; cluster paths (`/tools`, `/camo`) |
| `pacbio/` | **self-contained PacBio pipeline**: the same stage layout and drivers, plus SMRT Link kinetics (5k), PB-obs motifs (8p, 16), one `env.sh` for all paths, `bin/` tool wrappers and `smalr_feasibility/`. Runs nanopore data exactly like the main folders. See [`pacbio/README.md`](pacbio/README.md) |
| `docs/RUN_ORDER.md` | the step-by-step reference: inputs, outputs and rationale for every step |
| `MANIFEST.sha256` | sha256 of every script as published |

---

## Requirements

The wrappers expect the tools on `PATH` and the databases at fixed locations.
Versions below are the ones these scripts were developed and verified against;
pin them if you want comparable results.

| Tool | Version | Database |
|---|---|---|
| DefenseFinder | models 3.1.0 + CasFinder 3.1.0 | MacSyFinder models directory |
| PADLOC | v2.0.0 | PADLOC-DB v2.0.0 |
| MicrobeMod | 1.5.1 | its HMMs + REBASE BLAST DB |
| REBASE | 2023-10-29 (540,579 proteins) | BLAST database built from `all_rebase_proteins.faa` |
| minimap2 / samtools | — | only for step 1 |
| seqkit, QUAST, CheckM2 1.0.1, prodigal, HMMER | — | step 1q (genome QA); CheckM2 DB + KEGG KOfam K02313 (dnaA) HMM |
| Pfam | 37.0 | steps 19–21 (`PFAM_HMM`; skipped with a warning if absent) |
| SMRT Link SMRT Tools | 26.2 | PacBio only (step 5k): pbmm2, ipdSummary, pbmotifmaker, ccs-kinetics-bystrandify |

**Paths are cluster-oriented.** The wrappers use `/tools/bin` for executables
and `/tools/db/...` for databases, and the drivers expect the working data under
`/camo`. If you run elsewhere, edit the `export PATH=` line at the top of each
`stageA_run_tools/*.sh` wrapper and the path variables at the top of the
drivers; each script states its inputs and outputs in its header comment.

---

## Running it

Nanopore and assembly-only runs use the main folders (below); **PacBio HiFi runs use
`pacbio/`** — jump to [PacBio HiFi data](#pacbio-hifi-data).

A single genome, assembly only:

```bash
export PATH=/tools/bin:$PATH

# 2. defense systems, two tools
stageA_run_tools/run_defensefinder.sh  genome.fasta  out/defensefinder  8
stageA_run_tools/run_padloc.sh         genome.fasta  out/padloc         8

# 4. RM genes
stageA_run_tools/run_microbemod_annotate_rm.sh genome.fasta out/microbemod PREFIX 8

# 6-7. post-process and reconcile the two defense callers
Rscript   stageB_postprocess/filter_padloc_complete_systems.R  out/padloc/<g>_padloc.csv  out/padloc_filtered.csv
python3   stageB_postprocess/compare_DefenseFinder_vs_PADLOC_defense_types.py \
          out/defensefinder/<g>_defense_finder_systems.tsv  out/padloc/<g>_padloc.csv  out/

# 9. predicted motifs from REBASE
python3   stageC_motifs_plots/rebase_motif_assignment.py \
          --padloc-csv out/padloc/<g>_padloc.csv --padloc-faa out/padloc/<g>_prodigal.faa \
          --df-genes out/defensefinder/<g>_defense_finder_genes.tsv --df-prt out/defensefinder/<g>.prt \
          --rebase-db /tools/db/microbemod/rebase_blast/all_rebase_proteins.faa \
          --outdir out/rebase --prefix PREFIX --threads 8

# 10. keep only the specificity-determining subunits
Rscript   stageC_motifs_plots/defensefinder_padloc_rebase_motif_filter.R \
          out/padloc_filtered.csv out/defensefinder/<g>_defense_finder_genes.tsv \
          out/rebase/PREFIX_rebase_blastp_hits.tsv out/PREFIX
```

**Nanopore data**

With nanopore reads, add steps 1 and 5 first:

```bash
stageA_run_tools/align_methylation_bam.sh  unaligned.bam  genome.fasta  out/alignment  PREFIX  8
stageA_run_tools/run_microbemod_call_methylation.sh \
          out/alignment/PREFIX.aligned.sorted.bam  genome.fasta  out/call_methylation  PREFIX  8
```

then steps 8, 11, 12 and 13 to combine, compare and plot.
`drivers/run_motif_steps_sample.sh` runs the ordered sequence for one sample:

```bash
bash drivers/run_defense_methylation_sample.sh <sample_dir> 8           # steps 1, 1q, 2-5
bash drivers/run_motif_steps_sample.sh <sample_dir> <prefix> 8 '<heatmap label>' [exclude motifs, e.g. RC]   # 5b-21
```

The 5th argument of the second driver (added 2026-11-09) lists motifs never drawn
on the heatmaps; motifs seen only in the methylation data are otherwise drawn in an
"Unassigned (methylation only)" facet.

### PacBio HiFi data

Use [`pacbio/`](pacbio/). Fill in `pacbio/env.sh` once (tool and database
locations), then:

```bash
bash pacbio/drivers/run_defense_methylation_sample.sh <sample_dir> 12   # 1, 1q, 2-5, 5k
bash pacbio/drivers/run_motif_steps_sample.sh <sample_dir> <prefix> 12 '<heatmap label>' [exclude motifs]   # 5b-21 (+8p, 16)
```

The platform is detected from the BAM (`@RG PL:PACBIO`; override with
`PLATFORM=pacbio|ont`).

**Changes between pipelines**

On PacBio data the pipeline differs from the nanopore one in these places:

| Step | Nanopore | PacBio |
|---|---|---|
| 1 | `minimap2 -ax map-ont -y` | `minimap2 -ax map-hifi -y` (MM/ML tags kept the same way) |
| 5 | MicrobeMod `call_methylation`, 6mA + 5mC + 4mC + 5hmC | MicrobeMod **`-m 6mA` only**: jasmine's 5mC is CpG-only and it makes no 4mC calls |
| 5k | — | SMRT Link kinetics: `ccs-kinetics-bystrandify` → `pbmm2 --preset HIFI` → `ipdSummary --identify m6A,m4C --pvalue 0.05 --methylFraction --maxCoverage 1000` → `pbmotifmaker` at Qmod ≥ 100 (default) **and** ≥ 13 (p < 0.05) |
| 8p | — | SMRT Link motifs linked to MicrobeMod R-M genes with step 8's rules (`pacbio_combined/`) |
| 12–13 | sources MM-obs, MM-REBASE, PAD+DF | + **PB-obs** (Qmod 100 motifs) in `motif_plots/`; a second set with the Qmod 13 motifs in `motif_plots_pb13/`; both cross-checked |
| 16 | — | one table of every motif from PB-100, PB-13, MM-obs, MM-REBASE, PAD+DF (`<P>_pacbio_vs_microbemod_motifs.tsv`) |
| 17 | modkit per-site calls | + PacBio per-base kinetics (`basemods.csv.gz`) |

Two PacBio-specific points:
* The input BAM must be the HiFi BAM **with kinetics** (`ccs`/`jasmine --keep-kinetics`: fi/fp/ri/rp tags) for
  step 5k; a FASTQ or a BAM without MM/ML tags cannot be used for methylation.
* The bystrandified reads of step 5k are **never** given to MicrobeMod: their reverse-strand reads are
  reverse-complemented but keep the original MM/ML tags, so the 6mA positions on them would be wrong.
  MicrobeMod uses the step-1 minimap2 BAM.

---

## Things that will bite you

Each of these cost real debugging time; they are stated here so they cost you none.

* **MicrobeMod `annotate_rm` needs `--fasta` or `--genbank`.** The `--faa`
  option is only an auxiliary flag to skip prodigal, and passing it alone fails
  with *"You need to specify either a FASTA or GENBANK file."* For a RefSeq
  assembly, pass the GBFF with `--genbank`: it reads CDS features directly and
  avoids any header-format mismatch.
* **`rebase_motif_assignment.py` raises `KeyError: 'n_hits_passing'` on genomes
  with no defense hits.** Reduced genomes (symbionts, obligate intracellular
  species) hit this. Check that the PADLOC CSV or the DefenseFinder genes table
  has at least one data row before invoking it.
* **PADLOC runs without `--crispr`** here (CRISPRDetect is not installed), so
  the output has **no `CRISPR_array` rows** — which is why the step-6 filter
  drops cas genes.
* **Type I MTase and REase subunits are excluded on purpose** by the step-10
  filter. They are similar across enzymes of differing specificity and drag in
  unrelated motifs; only `Specificity_I` sets the recognition site.
* **A RefSeq `protein.faa` is non-redundant** — identical proteins appear once
  even when the gene occurs several times, so it has fewer records than the GFF
  has CDS features (seen: 968 fewer in a 5,186-CDS genome). That matters for
  DefenseFinder's default `ordered_replicon` mode, which assumes proteins in
  genome order.
* **BLASTP `max_target_seqs 500`** is a cap, not a filter: proteins that hit it
  may have incomplete motif lists. The run-info file records which ones did.
* **Minimal container images have no CA certificates.** Anything that downloads
  from NCBI inside e.g. `ubuntu:22.04` fails TLS verification
  (*"certificate signed by unknown authority"*). Install `ca-certificates` or
  use an image that ships them.
* **MicrobeMod can list a fused R-M protein once per domain** (e.g. a Type I MT+SP
  fusion as two rows of the same gene). Step 11 now keeps one row per gene with the
  gene types joined (`MT/SP`); before 2026-11-09 it failed on such genomes.
* **R output must sort in byte order.** Inside the PADLOC container `LC_ALL=C.UTF-8`
  makes R sort with ICU (`MM-obs` < `MM-REBASE`); `pacbio/bin/Rscript` loads
  `bin/Rprofile.R` to restore byte order, which the cross-check (step 13) assumes.
* **Keep the MM/ML tags in step 1.** `samtools fastq -T MM,ML,MN` and
  `minimap2 -y` are what preserve the modified-base tags; without them step 5
  finds no methylation at all.

---

## Reproducibility

The 2026-11-09 additions (steps 1q, 17–21 and the `pacbio/` pipeline) were run
on *Eggerthella lenta* 2243 (PacBio Revio, 1 contig). On 2026-12-02 the `pacbio/`
drivers **as published here** were rerun on that sample (steps 1–5 + 5k outputs
reused, everything from 5b to 21 recomputed): **57/59** output files byte-identical
to the original run, the other 2 differing only in their run-date and input-path
lines. The main-folder plot + crosscheck scripts (steps 12–13) were smoke-tested on
the same inputs: 0 crosscheck problems.

These scripts were re-run from scratch against stored outputs in October 2026:
**34/34** outputs byte-identical for the defense + REBASE subset, and **72/78**
for the full pipeline on two genomes, the six differences being input-path and
date lines only. `MANIFEST.sha256` lists the sha256 of every file as published
here, so you can confirm you have the same code that produced those results.

Note that R output can be **locale-dependent**: run with `LC_ALL=C` to
reproduce the published figures exactly.

## Licence

MIT — see [`LICENSE`](LICENSE).
