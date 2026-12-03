# Methylation_profile

Scripts to annotate a bacterial genome for **anti-phage defense systems**,
**restriction–modification (RM) genes**, and **DNA methylation motifs** — both
the motifs *observed* from nanopore modified-base calls and the motifs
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
* **observed methylation motifs** from nanopore reads (6mA, 5mC, 4mC), if you
  have modified-basecalled data;
* heatmaps combining the three evidence sources, plus cross-checks that
  recompute every plotted value from the inputs.

Motifs are labelled by evidence source: `MM-obs` (observed methylation),
`MM-REBASE` and `PAD+DF` (both homology). **Keep that distinction in any
figure** — a predicted motif is not an observed one.

---

## Two routes, depending on your data

| You have | Steps you can run | Motif evidence |
|---|---|---|
| Assembly only (e.g. a RefSeq genome) | 2, 3, 4, 6, 7, 9, 10, 14, 15 | predicted only (`MM-REBASE`, `PAD+DF`) |
| Assembly **+ nanopore reads with MM/ML tags** | all steps, 1–15 | predicted **and** observed |

Steps 1 and 5 are the only ones that need reads. Everything else works from
sequence alone.

---

## Layout

| Folder | Contents |
|---|---|
| `stageA_run_tools/` | thin wrappers that run DefenseFinder, PADLOC, MicrobeMod `annotate_rm`, MicrobeMod `call_methylation`, and the BAM alignment |
| `stageB_postprocess/` | per-tool post-processing: filter PADLOC to complete systems, compare DefenseFinder with PADLOC, combine MicrobeMod motifs with its RM genes, methylation-run comparisons |
| `stageC_motifs_plots/` | REBASE motif assignment, the motif-informative filter, tool-vs-MicrobeMod comparison, the heatmaps and the cross-checks |
| `drivers/` | end-to-end drivers that run a whole sample through the ordered steps |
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

**Paths are cluster-oriented.** The wrappers use `/tools/bin` for executables
and `/tools/db/...` for databases, and the drivers expect the working data under
`/camo`. If you run elsewhere, edit the `export PATH=` line at the top of each
`stageA_run_tools/*.sh` wrapper and the path variables at the top of the
drivers; each script states its inputs and outputs in its header comment.

---

## Running it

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

With nanopore reads, add steps 1 and 5 first:

```bash
stageA_run_tools/align_methylation_bam.sh  unaligned.bam  genome.fasta  out/alignment  PREFIX  8
stageA_run_tools/run_microbemod_call_methylation.sh \
          out/alignment/PREFIX.aligned.sorted.bam  genome.fasta  out/call_methylation  PREFIX  8
```

then steps 8, 11, 12 and 13 to combine, compare and plot.
`drivers/run_motif_steps_sample.sh` runs the ordered sequence for one sample.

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
* **Keep the MM/ML tags in step 1.** `samtools fastq -T MM,ML,MN` and
  `minimap2 -y` are what preserve the modified-base tags; without them step 5
  finds no methylation at all.

---

## Reproducibility

These scripts were re-run from scratch against stored outputs in October 2026:
**34/34** outputs byte-identical for the defense + REBASE subset, and **72/78**
for the full pipeline on two genomes, the six differences being input-path and
date lines only. `MANIFEST.sha256` lists the sha256 of every file as published
here, so you can confirm you have the same code that produced those results.

Note that R output can be **locale-dependent**: run with `LC_ALL=C` to
reproduce the published figures exactly.

## Licence

MIT — see [`LICENSE`](LICENSE).
