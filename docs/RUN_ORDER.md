# Defense + methylation analysis: order of the run

From raw nanopore reads and an assembly to the two motif heatmaps, on the NRP cluster
(namespace `ucb-rubin-lab`). Written 2026-10-08.

**PacBio HiFi data:** use the `pacbio/` pipeline — see [PacBio pipeline (`pacbio/`)](#pacbio-pipeline-pacbio) at the
end of this file. Steps added on 2026-11-09 (1q, 17-21, the Unassigned facet): [Additions of 2026-11-09](#additions-of-2026-11-09-main-folders-and-pacbio).

Every step was verified on 2026-10-08: **40/40 declared inputs and outputs present, 0 missing,
no stale outputs.** Paths below are the ones that actually exist — JMH for steps 1-5 (the only
sample with a real alignment), E. coli K-12 MG1655 for steps 6-13 (the only one taken to the plots).

## Volumes

| Mount | PVC | Why |
|---|---|---|
| `/camo` | `camouflage-plasmid-project` (500Gi, RWX) | data, scripts, outputs |
| `/tools` (read-only) | `rubinlab-tools` (100Gi, RWX) | the installed software and databases |

Software on `rubinlab-tools` (installed 2026-10-07): `/tools/bin/{defense-finder,padloc,MicrobeMod}`
wrappers, R in `/tools/padloc/bin`, python in `/tools/microbemod/bin`, minimap2/samtools in
`/tools/metag/bin`, REBASE BLAST DB at `/tools/db/microbemod/rebase_blast/`.

Scripts live in `/camo/scripts/`. Use **Jobs, not bare Pods** — NRP nodes fail routinely.

**The volume is the single source of truth for scripts.** Local copies on a laptop are scratch and may be
deleted at any time; check against `/camo/scripts/` before relying on one. Step 15 is the only step that
does not need the `rubinlab-tools` mount.

---

## Stage A — run the three tools (steps 1-5)

All five are driven by one wrapper, which skips any step already marked `.done`, so the Job is
safe to retry:

```
scripts/run_defense_methylation_sample.sh <sample_dir> [threads=8]     # e.g. /camo/JMH
scripts/defense-methylation-job.yaml                                   # the Job that runs it
```
It finds `<sample>/*_results/*/*_1_reference.fasta` and `<sample>/*_bam/*.bam`, writes everything
under `<sample>/analysis/`, and logs to `<sample>/analysis/logs/`.

### 1. Align the methylation BAM
- **Script** `scripts/align_methylation_bam.sh <unaligned.bam> <reference.fasta> <outdir> <prefix> [threads]`
- **In** `JMH/QBT26P_bam/QBT26P_1_rerun_JMH_UTEX3086_1.bam` (dorado, unaligned, MM/ML tags),
  `JMH/QBT26P_results/QBT26P_1_rerun_JMH_UTEX3086_1/QBT26P_1_rerun_JMH_UTEX3086_1_1_reference.fasta`
- **Out** `JMH/analysis/alignment/<prefix>.aligned.sorted.bam` + `.bai`, `.flagstat.txt`, `.coverage.tsv`
- `samtools fastq -T MM,ML,MN` → `minimap2 -ax map-ont -y` → `samtools sort`. The `-T`/`-y` flags are what
  keep the modified-base tags; without them step 5 finds no methylation.
- **MG1655 skips this step** — its reads are MicrobeMod's already-aligned `tests/test_data/test.bam`
  (NC_000913.3:1,000,000-1,050,000), copied to `smoke_test_ecoli_MG1655/inputs/`.

### 2. DefenseFinder
- **Script** `scripts/run_defensefinder.sh <reference.fasta> <outdir> [threads]`
- **Out** `JMH/analysis/defensefinder/<ref>_defense_finder_{systems,genes,hmmer}.tsv`, `<ref>.prt`
- Plain MacSyFinder models, no `-e`/`-g` ML (those are slow on CPU; use a GPU pod if ever needed).

### 3. PADLOC
- **Script** `scripts/run_padloc.sh <reference.fasta> <outdir> [threads]`
- **Out** `JMH/analysis/padloc/<ref>_padloc.csv`, `<ref>_prodigal.faa`, `.gff`, `.domtblout`
- Run without `--crispr` (CRISPRDetect is not installed), **so there are no `CRISPR_array` rows** —
  which is why step 6 drops cas genes. The outdir must exist first; the script creates it.

### 4. MicrobeMod annotate_rm
- **Script** `scripts/run_microbemod_annotate_rm.sh <reference.fasta> <outdir> <prefix> [threads]`
- **Out** `JMH/analysis/microbemod_annotate_rm/<prefix>.rm.genes.tsv`, `<prefix>.faa`, `.blast`, `.resolved.hits`

### 5. MicrobeMod call_methylation
- **Script** `scripts/run_microbemod_call_methylation.sh <aligned.bam> <reference.fasta> <outdir> <prefix> [threads]`
- **In** the BAM from step 1
- **Out** `<prefix>_motifs.tsv`, `<prefix>_methylated_sites.tsv`, `<prefix>_low.bed`,
  `<prefix>_{a,m}_{pos,control}.fasta`, `<prefix>_{a,m}_pos_microbe_motif/`
- v1.5 python motif caller by default (`--motif_caller streme` for the legacy one).

---

## Stage B — per-tool post-processing (steps 6-8)

### 6. Filter PADLOC to complete systems
- **Script** `Rscript smoke_test_ecoli_MG1655/defense_comparison/scripts/filter_padloc_complete_systems.R <padloc.csv> <out.csv> [max_gene_distance=5]`
- **Job** `scripts/padloc-filter/padloc-filter-job.yaml` · **Tests** `test_filter_padloc_complete_systems.R`
- **In** `smoke_test_ecoli_MG1655/padloc/<G>_padloc.csv`
- **Out** `smoke_test_ecoli_MG1655/defense_comparison/ecoli_MG1655_padloc_complete_systems_filtered.csv` (18 proteins)
- Keeps CRISPR-Cas only when a cas operon and a CRISPR array sit within `max_gene_distance` genes on the
  same contig. With no array rows (step 3), **all 8 cas genes are dropped** — expected, and harmless for
  motifs, but re-run PADLOC with CRISPR detection if you need them.

### 7. DefenseFinder vs PADLOC defense types
- **Script** `python3 scripts/compare_DefenseFinder_vs_PADLOC_defense_types.py <df_systems.tsv> <padloc.csv> <outdir> [prefix=ecoli_MG1655]`
  (the copy in `smoke_test_ecoli_MG1655/defense_comparison/scripts/` is the original, without the prefix argument)
- **Job** `scripts/defense-comparison-job.yaml`
- **Out** `ecoli_MG1655_defense_types_shared_DefenseFinder_and_PADLOC.csv`,
  `ecoli_MG1655_defense_types_found_by_only_one_tool_DefenseFinder_vs_PADLOC.csv`
- Side branch: feeds no later step, answers "which systems do the two tools agree on".
- **Fixed 2026-10-08 for multi-contig genomes** (old version in `scripts/history/`): loci carry the contig
  (`contig_1:_36-_37`) when there is more than one; a PADLOC system takes the harmonised type of the
  DefenseFinder system(s) it overlaps, and an unpaired PADLOC system the type its name was paired with elsewhere
  in the genome, so e.g. JMH's PADLOC RM_type_II loci that DefenseFinder missed count under the shared Type II
  type (3 DF vs 5 PADLOC, extra loci in `note`) instead of a separate PADLOC-only type. MG1655 output unchanged.

### 8. Combine MicrobeMod motifs with its R-M genes
- **Script** `python3 scripts/microbemod-combine/combine_MicrobeMod_motifs_with_RM_genes.py --motifs <X_motifs.tsv> --rm-genes <X.rm.genes.tsv> --sites <X_methylated_sites.tsv> [--genome <genome.fna>] --outdir OUT --prefix NAME`
- **Job** `scripts/microbemod-combine/microbemod-combine-job.yaml`
- **Out** in `smoke_test_ecoli_MG1655/microbemod_combined/`:
  `ecoli_MG1655_MicrobeMod_RM_genes_with_observed_motifs.tsv` (→ steps 12, 13),
  `ecoli_MG1655_MicrobeMod_motifs_with_RM_genes.tsv` (→ steps 12, 13),
  `ecoli_MG1655_MicrobeMod_methylated_sites_check.tsv`
- Matches motifs to genes by IUPAC compatibility on either strand, requires the methylation type to
  agree, and never matches Type IV genes (they cut modified DNA, they do not methylate).
- Its site check ("labelled sites whose context does not contain their motif") first looks at MicrobeMod's
  26-nt context, then (with `--genome`) at the genome: a long motif whose modified base sits near one end
  does not fit in 26 nt (JMH: 30 sites of the 24-mer `SAAGCCRGACATTCGGTTTCCCTA`). Patched 2026-10-08;
  the original is in `scripts/history/`. MG1655 outputs unchanged.

### 8b. (optional) Verify MicrobeMod's motif discovery
- **Script** `python3 scripts/microbemod-discovery-check/trace_MicrobeMod_motif_discovery.py --pos <X_a_pos.fasta> --control <X_a_control.fasta> --genome <genome.fna> --mod-type a --original-xml <X_a_pos_microbe_motif/streme.xml> --outdir OUT --label 6mA [--check-motif AACNNNNNNGTGC]`
- **Job** `scripts/microbemod-discovery-check/discovery-check-job.yaml`
- **Out** `smoke_test_ecoli_MG1655/microbemod_discovery_check/trace_{6mA,5mC}_rounds.tsv`
- Replays the discovery loop and records why each round accepted or rejected a motif. Nothing depends on it.

### 8c. (optional) Re-run call_methylation with relaxed thresholds, compare with step 5
- **Script** `bash scripts/run_microbemod_call_methylation_8c.sh <aligned.bam> <reference.fasta> <outdir> <prefix> [min_strand_coverage=3] [percent_cutoff_streme=0.8] [threads=8]`
  then `python3 scripts/compare_call_methylation_runs.py --old <step5 dir> --new <8c dir> --prefix <prefix> --out <outdir>/comparison_vs_step5.tsv`
- **Job** `scripts/call-methylation-8c-job.yaml` (JMH only; ConfigMap `call-methylation-8c-files`)
- **In** the same BAM + reference as step 5, and step 5's outputs (read-only) for the comparison
- **Out** `JMH/analysis/microbemod_call_methylation_cov3_pct0.8/`: the step-5 file set, `params.txt`,
  `comparison_vs_step5.tsv`, `step5_checksums_{before,after}.sha256`, `logs/`
- Step 5 used MicrobeMod's defaults: `--min_strand_coverage 10` (per strand; gates both the methylated-site
  calls and motif discovery) and `--percent_cutoff_streme 0.9` (fraction of methylated reads a site needs to
  enter motif discovery). 8c lowers them to 3 and 0.8; everything else is unchanged.
- The comparison TSV has sections `params`, `discovery_input` (sites sent to motif discovery per type),
  `sites` (shared / new_only / old_only), `new_only_sites` (coverage <10x, percent-modified bands, assigned to a
  motif), `motifs` (matched on motif or reverse complement: shared / new_only / old_only), `motif_summary`.
- Side branch: steps 8-15 still read step 5's folder; nothing downstream uses 8c.
- **8c downstream** — steps 8, 12, 13 on the 8c output (the only steps that read call_methylation; 5b-7, 9-11,
  14-15 would be identical, so their step-5-run outputs are reused):
  `DOWN=<outdir> bash scripts/run_8c_downstream.sh <sample_dir> <8c dir> <prefix> <step5_prefix> [row label]`,
  then `scripts/compare_8c_downstream_vs_step5.py`. **Job** `scripts/8c-downstream-job.yaml` (Job `jmh-8c-downstream`,
  ConfigMap `8c-downstream-files`; /camo read-only, only `downstream/` + `scripts/` writable, inputs sha256-checked).
  **Out** `JMH/analysis/microbemod_call_methylation_cov3_pct0.8/downstream/`: `microbemod_combined/JMH_cov3_pct0.8_MicrobeMod_*`,
  `motif_plots/JMH_cov3_pct0.8_motif_{presence,by_source}_heatmap.png` (+ plotted data, crosscheck, proteins_not_plotted),
  `JMH_cov3_pct0.8_downstream_vs_step5.tsv` (sections observed_motif, rm_gene, plotted_motif, crosscheck, summary).
  A fresh 8c re-run (no `.done`) empties the 8c folder, `downstream/` included — rerun this after it.
- **DIK**: one Job does all of 8c (call_methylation + comparison + downstream 8/12/13 + comparison) with the same
  scripts: `scripts/8c-full-dik-job.yaml` (Job `dik-8c-full`, ConfigMap `8c-full-dik-files`). Out
  `DIK/analysis/microbemod_call_methylation_cov3_pct0.8/` (+ `downstream/`, prefix `DIK_cov3_pct0.8`).

---

## Stage C — REBASE motifs and the plots (steps 9-13)

### 9. BLASTP the defense proteins against REBASE
- **Script** `python3 scripts/rebase_motif_assignment.py --padloc-csv … --padloc-faa … --df-genes … --df-prt … --rebase-db … --outdir … --prefix ecoli_MG1655 --threads 8`
- **Job** `scripts/rebase-motif-job.yaml`
- **In** step 3 `<G>_padloc.csv` + `<G>_prodigal.faa`, step 2 `<G>_defense_finder_genes.tsv` + `<G>.prt`,
  and `/tools/db/microbemod/rebase_blast/all_rebase_proteins.faa` (540,579 proteins, 2023-10-29)
- **Out** in `defense_comparison/`: `ecoli_MG1655_rebase_blastp_hits.tsv` (→ step 10),
  `_rebase_blastp_raw.tsv`, `_query_proteins.faa`, `_rebase_motif_assignment.tsv`, `_run_info.txt`
- Filters recorded in `_run_info.txt`: e-value ≤ 1e-5, identity > 50%, query coverage ≥ 50%,
  `max_target_seqs 500`. **10 proteins hit that 500 cap**, so their motif lists may be incomplete.

### Steps 10-14 run together
```
kubectl apply -f scripts/defense-motifs-pipeline-job.yaml
```

### 10. Motif-informative filter, PADLOC + DefenseFinder
- **Script** `Rscript scripts/defensefinder_padloc_rebase_motif_filter.R <padloc_complete_filtered.csv> <defense_finder_genes.tsv> <rebase_blastp_hits.tsv> <out_prefix>`
- **In** step 6 + step 2 + step 9
- **Out** `ecoli_MG1655_defensefinder_padloc_rebase_motifs_per_protein.csv` (6 proteins) and
  `_defensefinder_padloc_motif_informative.csv`, `_defensefinder_padloc_rebase_motifs_hits.csv`
- Keeps only the subunit that sets the recognition site — PADLOC `Specificity_I`, `REase_II`/`MTase_II`,
  `MTase_III`, `REase_MTase_IIG`, `mREase_IV`, PglX/DrmM; DefenseFinder `RM__Type_I_S_*`,
  `RM_Type_II__Type_II_(REase|MTases)*`, `RM_Type_III__Type_III_MTases*`, `RM_Type_IIG__*`, `RM_Type_IV__*`.
  Type I MTase/REase subunits are excluded on purpose: they are similar across enzymes with different
  specificities and drag in unrelated motifs. `found_by` = padloc / defensefinder / both.

### 11. Compare the tool motifs with MicrobeMod
- **Updated 2026-10-08** to treat DefenseFinder like PADLOC (old version in `scripts/history/`): PADLOC and
  DefenseFinder labels side by side (`padloc_system`/`padloc_protein`, `df_subtype`/`df_gene_name`, plus
  `informative_by`); the "same system as …" note also recognises DefenseFinder specificity subunits;
  `motif_summary` is given three times, column `tool` = `padloc+defensefinder` / `padloc` / `defensefinder`
  (`padloc_check_alternatives` renamed `check_alternatives`); coordinates come from a file that has them.
  New runs write `<prefix>_tools_vs_microbemod_motifs.tsv`; MG1655's old `_padloc_vs_microbemod_motifs.tsv` is kept as it was.
- **Script** `python3 scripts/compare_tools_vs_microbemod_motifs.py --tool-motifs … --padloc-faa … --df-prt … --mm-rm-genes … --mm-faa … --df-genes … --out …`
- **Out** `ecoli_MG1655_padloc_vs_microbemod_motifs.tsv` — sections `shared` / `microbemod_only` /
  `tool_only` / `motif_summary`. Asserts a shared protein id really is the same sequence in both gene calls.

### 12. The two heatmaps
- Optional 8th argument `strain_label` = the row label (default `E. coli K-12 MG1655`; pass `"" ""` for the two
  ECOR files when there are no ECOR strains). Figure size follows the content (fixed 2026-10-08 after JMH captions
  were clipped): the caption spans the whole figure and is wrapped to its width, the height is measured from
  ggplot's own layout (`fit_height` in `motif_sources_common.R`), and the width grows ~1 in per motif (min 9 in).
- **Scripts** `Rscript scripts/plot_motif_presence.R` and `Rscript scripts/plot_motif_by_source.R`,
  both taking `<observed.tsv> <rm.genes.tsv> <per_protein.csv> <motifs_with_RM_genes.tsv> <out_prefix> [ecor_metadata.txt] [ecor_phylogroups.tsv]`
  and both sourcing `scripts/motif_sources_common.R` (shared parsing, N-run normalisation, captions, PNG writer)
- **In** step 8 (both tables), step 4 `rm.genes.tsv`, step 10 per-protein csv
- **Out** `ecoli_MG1655_motif_presence_heatmap.png`, `_motif_by_source_heatmap.png`,
  `_motif_presence_plotted_data.csv`, `_motif_by_source_plotted_data.csv` (carries the `fill_color` drawn),
  `_proteins_not_plotted.csv`
- Three sources: `MM-obs` (methylation data), `MM-REBASE` (homology), `PAD+DF` (homology).
  A motif seen as both 5mC and 6mA is kept once, as 5mC. PADLOC `check` proteins contribute only their
  best motif. The ECOR metadata join is guarded and skips automatically when there are no ECOR strains.
- PNG, not SVG: `svglite` is not installed in the PADLOC R env (`patchwork` is missing too, which is why
  the host/phylogroup side strips of the original lab script were dropped).

### 13. Cross-check the plots against the inputs
- **Script** `python3 scripts/crosscheck_plotted_motifs.py --observed … --mm-rm-genes … --padloc <per_protein.csv> --motifs-with-genes … --plotted <by_source_plotted_data.csv> --out …`
- **Out** `ecoli_MG1655_motif_crosscheck.tsv` — `source_inventory`, `plotted_vs_sources`, `unassigned`,
  `motif_check`, `colour_check`, `note`
- Recomputes every motif's sources, genes and colour from the input files and compares with what was
  plotted. Last run: 5/5 motifs OK, 0 problems, 4 combinations → 4 distinct colours, none reused.

### 14. No-motif sanity check — run this for every genome
- **Script** `python3 scripts/check_no_motif_proteins.py --hits <prefix>_rebase_blastp_hits.tsv --per-protein <prefix>_defensefinder_padloc_rebase_motifs_per_protein.csv --out <prefix>_no_motif_diagnosis.tsv [--max-target-seqs 500]`
- **Out** `ecoli_MG1655_no_motif_diagnosis.tsv`
- Answers, per protein, **why** it did or did not get a motif. Four causes look identical in the
  per-protein table but mean different things:

  | `diagnosis` | Meaning | Action |
  |---|---|---|
  | `motif_assigned` | a motif was assigned | none |
  | `no_rebase_hit` | BLASTP returned nothing | check the gene call |
  | `all_hits_below_filter` | only distant REBASE relatives | are the thresholds right for this genome? |
  | `homologs_carry_no_motif` | good homologs, but REBASE records **no recognition sequence** for them | none — this is the enzyme's biology |
  | `motif_only_below_filter` | motif-bearing homologs exist but **all failed the filter** | **investigate** — a real motif was dropped by the thresholds |
  | `UNEXPECTED_check_pipeline` | should not happen | pipeline bug |

- The script prints a WARNING for the last two, and flags any protein whose hit count equals
  `--max-target-seqs` (BLAST truncated the list, so its motif set may be incomplete).

- **Worked example — why only one Type IV protein has a motif (MG1655, 2026-10-08).** All four Type IV
  proteins match REBASE *abundantly*; the difference is the motif field inside the REBASE header, not
  database coverage and not the filter:

  | Protein | Enzyme | Hits | Passing | Max id | Hits with a motif | Diagnosis |
  |---|---|---|---|---|---|---|
  | _1130 | McrA | 500 | 402 | 100% | **341** → `YCGR` | `motif_assigned` |
  | _4262 | McrB | 500 | **500** | 100% | **0** | `homologs_carry_no_motif` |
  | _4263 | McrC | 500 | **500** | 100% | **0** | `homologs_carry_no_motif` |
  | _4268 | Mrr | 500 | **500** | 100% | **0** | `homologs_carry_no_motif` |

  McrA cuts a defined short site, **Y^mCGR**, so REBASE records `YCGR`. McrBC needs **two R^mC half-sites
  40-3000 bp apart** and Mrr has **no defined sequence context**, so REBASE leaves their motif field empty —
  for every one of their 500 hits, passing or not. Empty motif fields are normal: only **48%** of the
  5,007 hits in that run carry one.

  Note `YCGR` is tagged `motif_kind = restriction_target`: it is the **modified site McrA destroys**, not a
  site anything methylates. Both heatmaps print `restriction_target` in small type on such tiles.

### 15. Pipeline sanity check — run this after step 14, for every genome
- **Script** `scripts/check_typeii_singleton_status.py` · **Job** `scripts/sanity-check-job.yaml`
  (standalone — it is *not* part of `defense-motifs-pipeline-job.yaml`; launch it after that Job finishes)
- **Run** `kubectl apply -f /camo/scripts/sanity-check-job.yaml` then `kubectl logs job/defense-sanity-check`
- **In** (all read-only) raw `*_padloc.csv`, step 6 filtered csv, PADLOC `*_prodigal.faa`, DefenseFinder
  `*_genes.tsv` / `*_systems.tsv` / `*.prt`, MicrobeMod `*.rm.genes.tsv` / `*.faa`, step 9
  `*_query_proteins.faa` + `*_rebase_blastp_hits.tsv`, step 10 per-protein csv
- **Out** `defense_comparison/<prefix>_sanity_check_report.txt` and `<prefix>_rm_type_II_by_method.tsv`
- **Exit code 1 if any check fails**, so the Job status itself carries the verdict. Last run: `NO PROBLEMS`.
- **Per-sample since 2026-10-08** (old version in `scripts/history/`): `--df-id-map` (step 5b map) lets check 3
  accept start-codon differences of remapped genes and require that every DefenseFinder defense gene has a
  PADLOC/MicrobeMod counterpart (instead of equal protein counts); check 1 accepts rows the step-6 filter drops
  as incomplete (`_other`, `_partial`, ...); check 4 compares `<id>|defensefinder` queries with DefenseFinder's
  own sequence; check 7 groups MicrobeMod genes per contig, as MicrobeMod does. MG1655: NO PROBLEMS, TSV identical.
- Runs on `python:3.12-slim` and is **standard-library only**, so unlike every other step it needs **no
  `rubinlab-tools` mount** — only `camouflage-plasmid-project`.

Despite the file name it runs **seven** checks; the Type II comparison is only the last one:

| # | Check |
|---|---|
| 1 | PADLOC: raw `*_padloc.csv` vs the step-6 complete-systems filter — and that *only* CRISPR-Cas rows were dropped |
| 2 | DefenseFinder: `genes.tsv` proteins == proteins listed in `systems.tsv`, and `genes_count` agrees |
| 3 | Same protein id → identical sequence across all three gene callers (PADLOC prodigal, DefenseFinder `.prt`, MicrobeMod `.faa`) |
| 4 | REBASE query set == every PADLOC + DefenseFinder protein, with the right sequence |
| 5 | `passes_filter` recomputed from evalue / pident / qcovs; reports the 500-hit cap |
| 6 | The whole per-protein table recomputed from the passing hits (counts, assignment, category, confidence) |
| 7 | `RM_Type_II` across the three methods: who calls Singleton vs operon, reproducing MicrobeMod's own 10-gene operon rule |

Check 7 is what justifies the `RM_Type_II (Singleton)` facet label in the heatmaps: **only MicrobeMod has a
Singleton/Operon concept.** PADLOC and DefenseFinder report systems and neither calls a stand-alone Type II
system here, so that label comes from MicrobeMod's `Operon` column alone.

`--prefix` was added on 2026-10-08 so several genomes can share one `--outdir` without overwriting each
other; without it the two files keep their original unprefixed names.

### Reference-strain checks: JMH vs *Limnospira (Arthrospira) platensis* NIES-39 (2026-10-08)

Two checks of JMH against the closest reference strain. Reference genome: NIES-39 GenBank assembly GCA_026000695.2
(ASM2600069v2 = AP026945.2, 6,818,856 bp, one circular chromosome; the genome REBASE #62799 is built on), in
`/camo/genomes/limnospira_platensis_NIES39/` (Job `scripts/genomes/download-nies39-genome-job.yaml`, every file md5-checked).

**a) Whole-genome identity (ANI)** — `scripts/compare_genome_identity.sh <query> <reference> <outdir> <prefix>`
(fastANI both ways + minimap2 `-x asm10 -c --secondary=no`, summarised by `scripts/summarize_paf_identity.py`);
Job `scripts/genome-identity-jmh-nies39-job.yaml` (configmap `genome-identity-files`).
Out: `JMH/analysis/genome_comparison_NIES39/JMH_vs_NIES39_*` (`identity_summary.tsv`, `identity_report.txt`, `per_contig.tsv`, ...).

| Measure | Result |
|---|---|
| fastANI JMH → NIES-39 | **99.98 %** ANI, 1,150 / 1,195 JMH fragments mapped (96.2 %) |
| fastANI NIES-39 → JMH | 99.83 % ANI, 1,144 / 2,272 NIES-39 fragments mapped (50.4 %) |
| minimap2 alignment identity (gaps count) | **99.83 %** (3,829,008 / 3,835,517 alignment columns) |
| coverage | 99.96 % of JMH (150/150 contigs) aligns; it covers **53.9 % of NIES-39** |

Same species, near-identical strain; the JMH assembly (3.82 Mb, 150 contigs, CheckM 68 %) covers only about half of the
NIES-39 genome, so genes - and motifs - absent from JMH's annotation may simply lie in the unassembled half.

**b) Motifs vs REBASE** — `scripts/compare_motifs_to_rebase_reference.py` · Job `scripts/rebase-reference-compare-job.yaml`
(configmap `rebase-reference-files`). Compares JMH's three step-12 sources — MM-obs (**all 13** motifs in the methylation
data, gene-linked or not), MM-REBASE, PAD+DF (best motifs **and** 'check' alternatives) — with the motif lists of REBASE
organisms **62799** and **6010**, both NIES-39 (genomes AP026945 / AP011615; 18 motifs each, 17 shared; nearly all
entries putative, `…P`). It compares motif lists, not genomes. Pages fetched over **http** (the https server sends an
incomplete certificate chain), saved in `reference/`. Common = exact / reverse complement, else same-length
IUPAC-compatible; "related" (not common) = one motif inside the other in a stretch without N.
Outputs in `JMH/analysis/rebase_reference_comparison/`:
`JMH_motifs_common_with_REBASE_NIES39.tsv` (9: ACCGGT, CCTNAGG, CTGCAG, GATC, GCTNAGC, GGWCC, GGYRCC, GRCGYC, TTCGAA),
`JMH_REBASE_NIES39_motifs_not_in_annotation.tsv` (10: ATGCAT, CCGCGG, CGATCG, CGTACG, CTGGAG, GACNNNGTC, GCSGC, GGTNACC,
RCATGY, TACGTA), `JMH_motifs_not_in_REBASE_NIES39.tsv` (21), `JMH_REBASE_NIES39_reference_motifs.tsv` (parsed pages).
Related: JMH's observed 5mC GCGATCG / RGCGATCGC contain CGATCG (M.AplORF480P, m5C), GGCGGCG contains GCSGC
(M.AplORF610P, m5C), GGACCG contains GGWCC; observed GATC (6mA) = REBASE M.AplORF4920P GATC.

---

## JMH and DIK: steps 5b-15 (2026-10-08)

One driver per sample, the two Jobs run in parallel. Step 8b is not run.
```
kubectl apply -f scripts/motif-steps-jmh-job.yaml   # run_motif_steps_sample.sh /camo/JMH JMH 8 'Limnospira platensis UTEX3086 (JMH)'
kubectl apply -f scripts/motif-steps-dik-job.yaml   # run_motif_steps_sample.sh /camo/DIK DIK 8 'Bacillus amyloliquefaciens DSM7 (DIK)'
```
(Labels: species from the provider's sourmash call, strain from the file names.)
Retry-safe: each finished step leaves `<sample>/analysis/.motif_steps/<step>.done` and is skipped; a rerun
step clears the markers of the steps after it, except the side steps 7, 13, 14, 15. To redo one step, delete
its marker and start the Job again. Log: `<sample>/analysis/logs/motif-steps-*.log`.

| Step | Script | Output in `<sample>/analysis/` |
|---|---|---|
| 5b | `scripts/remap_defensefinder_ids.py` | `defensefinder_remapped/` (genes.tsv, systems.tsv, .prt with PADLOC/MicrobeMod ids; `<P>_defensefinder_id_map.tsv`) |
| 6 | `filter_padloc_complete_systems.R` | `padloc_filter/<P>_padloc_complete_systems_filtered.csv` |
| 7 | `scripts/compare_DefenseFinder_vs_PADLOC_defense_types.py` | `defense_comparison/<P>_defense_types_*.csv` |
| 8 | `combine_MicrobeMod_motifs_with_RM_genes.py` | `microbemod_combined/<P>_MicrobeMod_*.tsv` |
| 9 | `scripts/rebase_motif_assignment.py` | `rebase_motifs/<P>_rebase_*` |
| 10 | `scripts/defensefinder_padloc_rebase_motif_filter.R` | `rebase_motifs/<P>_defensefinder_padloc_*` |
| 11 | `scripts/compare_tools_vs_microbemod_motifs.py` | `rebase_motifs/<P>_tools_vs_microbemod_motifs.tsv` |
| 12 | `scripts/plot_motif_presence.R`, `plot_motif_by_source.R` | `motif_plots/<P>_motif_presence_heatmap.png`, `<P>_motif_by_source_heatmap.png` (+ plotted data, proteins_not_plotted) |
| 13 | `scripts/crosscheck_plotted_motifs.py` | `motif_plots/<P>_motif_crosscheck.tsv` |
| 14 | `scripts/check_no_motif_proteins.py` | `rebase_motifs/<P>_no_motif_diagnosis.tsv` |
| 15 | `scripts/check_typeii_singleton_status.py` (with `--df-id-map`) | `rebase_motifs/<P>_sanity_check_report.txt`, `<P>_rm_type_II_by_method.tsv` |

**Step 5b — why.** DefenseFinder calls genes itself. On JMH (149 contigs) it called 3,441 genes vs 3,547 for
PADLOC/MicrobeMod (which are identical), so ids drift: DefenseFinder `contig_1_34` is PADLOC/MicrobeMod
`contig_1_36`. Steps 7-11 join tools on id, so without 5b they would pair different genes. 5b renames each
DefenseFinder protein to the id at the same contig/start/end/strand (`exact`), else the same stop codon
(`same_stop_codon`), else keeps it as `DFonly-<id>`. JMH: 22 of 38 defense genes renamed (36 exact, 2
same_stop_codon). DIK and MG1655: every id maps to itself. Steps 7-11 all use the 5b files.

Results:
- **DIK**: 3 motif-informative proteins, all `match`. Shared motifs GGATCC (Type II R+M) and GCWGC (VSPR MTase,
  PADLOC only); MicrobeMod-only GCSGC. DefenseFinder alone misses GCWGC (it does not call VSPR).
- **JMH**: 13 motif-informative proteins (both 6, PADLOC 4, DefenseFinder 3). Shared CTGCAG, GGYRCC, GRCGYC,
  TTCGAA; MicrobeMod-only CCTNAGG, CYCGRG, GCTNAGC, GGWCC (orphan MTases); tool-only ACCGGT (PADLOC) and
  CAACNNNNNNTCC (DefenseFinder Type I S, 55% id, low confidence). 3 shared proteins are `mismatch`.
- Plots: DIK 3 motifs (GCWGC supported by all three sources: observed + MM-REBASE + PAD+DF); JMH 10 motifs,
  **none supported by the methylation data** — all 13 observed JMH motifs (GATC 7,680 sites, GCGATCG 5,127, ...)
  match no R-M gene and are listed in the caption instead. Step 13: 0 problems on both.
- Step 14 on JMH: WARNING `motif_only_below_filter` for contig_113_13 (DefenseFinder-only Type IIG): 12 of its
  500 REBASE hits carry a motif but none passes the filter - a real motif may have been dropped. DIK: all assigned.
- Step 15: NO PROBLEMS on both (JMH: PADLOC = MicrobeMod 3,547 genes; every DF defense gene has a counterpart).

## Current state

- **MG1655** has been through steps 2-13 (step 1 not applicable).
- **JMH** and **DIK** have been through steps 1-15 (5b included, 8b not); their step-12 plots were redrawn after
  the 2026-10-08 layout fix.
- **MG1655** PNGs on the volume predate the layout fix (caption still clipped on the right); its plotted data is
  unchanged, so the next `defense-motifs-pipeline-job.yaml` run only redraws the figures.
- **JMH** step 8c (2026-10-08, cov 3 / streme cutoff 0.8 vs step 5's 10 / 0.9): methylated sites 6mA 9,428 ->
  28,237, 5mC 5,390 -> 14,973 (every step-5 site kept; all new sites have <10x per-strand coverage). Sites into
  motif discovery 6mA 5,951 -> 21,648, 5mC 3,624 -> 12,265. Motifs: 6mA 5 shared (GATC, CGAG, GTCCAA, GCGKAG,
  CCAGGAG), 8 new (SGANNNNNNNNTCS 2,608 sites, MMANNNNNNNTCC, KARNNNTGATC, GKAWTMC, ATGCAT + 3 long low-count),
  3 lost (GATNNNNNNNTCS, ACATYMNNNWTCC, the 24-mer); 5mC 3 shared (GKCCG, GGCGGCG, GGACCG),
  GCGATCG + RGCGATCGC merged into GCGATCGC. "No Motif Assigned" 6mA 1,389 -> 4,212, 5mC 284 -> 4,482.
  Step 5 verified unchanged.
  8c downstream (steps 8, 12, 13): still NO observed motif matches an R-M gene (MM-obs 0 in both runs), so the
  plots show the same 10 homology motifs with the same sources and colours; only the caption's list of
  unassigned observed motifs grows 13 -> 17. Step 8 site check ALL MATCH; step 13 0 problems.
- **DIK** step 8c (2026-10-08, same settings): sites barely change (5mC 17,554 -> 17,558, 4mC 318 -> 323; DIK has
  ~731x coverage), but sites into motif discovery rise (5mC 3,964 -> 10,945, 4mC 10 -> 85) and the 0.8 cutoff finds
  a new motif: **GGATCC 4mC** (386 sites), matched exactly to the Type II R-M pair contig_1_3232 (REase, IIM) +
  contig_1_3234 (MTase), whose REBASE homolog motif is GGATCC. 4mC "No Motif Assigned" 318 -> 13. GCWGC 5mC unchanged.
  Plots: GGATCC now supported by all three sources (MM-obs + MM-REBASE + PAD+DF, like GCWGC); GCSGC still
  MM-REBASE only. Step 8 ALL MATCH; step 13 0 problems; step 5 verified unchanged (49 files).

Two stale Job manifests still reference `ecoli_MG1655_padloc_rebase_motifs_per_protein.csv`, which was
deleted on 2026-10-08: `scripts/motif-heatmaps-job.yaml` and `scripts/compare-motifs-job.yaml`. Both are
superseded by `scripts/defense-motifs-pipeline-job.yaml`; they would fail if run.

## Host motifs on the vectors (2026-10-08)

Everything for this lives in `/vectors/` (vectors, scripts, outputs, logs). Each vector is scanned for its **own
host's** motifs: `DIK_pjoe9282-with-guide-and-template.gb` vs DIK, `JMH_pJMH224.gb` vs JMH.
```
kubectl create -f /camo/vectors/scripts/vector-motif-counts-job.yaml   # Job vector-motif-counts, ConfigMap vector-motif-files
```
Per vector, `vectors/scripts/run_vector_motif_counts.sh <vector.gb> <sample> <8c prefix> <outdir> <label>`:
- **a) motifs.csv** — `make_motifs_csv.R`: the step-12 motifs from the three sources (MM-obs, MM-REBASE, PAD+DF; 8c run),
  read with step 12's own `motif_sources_common.R`, plus the methylation-observed motifs with no R-M gene (the ones
  step 12 lists only in its caption). Column `assignment` = motif; also family, sources, on_step12_plot.
- **b) counts** — `gb_to_fasta.py`, then the lab's `count_motifs.py` (unchanged; both strands, palindromes once,
  overlapping, IUPAC) → `<V>_motif_counts_linear.csv`; `circular_junction_counts.py` adds sites across the circular
  junction → `<V>_motif_counts.csv`.
- **c) plot** — `plot_vector_motif_counts.R` (lab heatmap without the ECOR strips) → `<V>_motif_counts_heatmap.png`.
  Figure size comes from measured text widths (fixed 2026-10-08: the 60° motif labels ran off the top-right corner,
  the DIK title was clipped, one-tile family strips were too narrow): right margin = how far the angled labels reach
  past the panel, tile width ≥ widest family label, title wrapped from the left edge. Old version in
  `vectors/scripts/history/`;
  motifs with count 0 are listed at the bottom.
- **sanity** — `sanity_check_vector_motifs.py` → `sanity_check.txt`: motifs.csv == PNG motifs; count-0 caption ==
  count-0 motifs; on-plot rows == step-12 plotted data; unassigned rows == step 13; FASTA == GenBank; counts recomputed.

Results (all checks passed; no site crosses either junction):
- **DIK** pJOE9282 + guide + template (11,030 bp): GCWGC 20, GCSGC 11, GGATCC 3 — every DIK motif present.
- **JMH** pJMH224 (6,714 bp), 27 motifs: all 10 R-M-gene motifs present (1-4 each); methylation-only motifs include
  GATC 36, CGAG 24, MMAN7TCC 16, GKCCG 14; count 0: ATGCAT, CCAGGAG and the three long 6mA motifs.
- PNGs also on the Mac: `~/Downloads/kubernetes/output_files_plots/<V>_motif_counts_heatmap.png`.

### pJMH224 vs JMH motifs + REBASE NIES-39 motifs (2026-10-08)
`vectors/scripts/run_vector_motif_counts_extra.sh` · Job `vectors/scripts/vector-motif-counts-rebase-nies39-job.yaml`.
Takes the first run's `JMH_pJMH224/motifs.csv` (27) and adds the 10 motifs of
`JMH/analysis/rebase_reference_comparison/JMH_REBASE_NIES39_motifs_not_in_annotation.tsv` (see "Reference-strain
checks" b) with `add_rebase_motifs.py`: one family `REBASE NIES-39 (not in JMH annotation)`; a motif in both lists
(ATGCAT) keeps its JMH family and lists both sources → 36 motifs. Then the same count_motifs.py / junction / plot steps.
Outputs in `vectors/JMH_pJMH224/` with prefix `JMH_pJMH224_mymotifs_REBASE_NIES39_` (`_motifs.csv`, `_motif_counts.csv`,
`_motif_counts_heatmap.png`, `_sanity_check.txt`, ...); the first run's files are untouched (sha-checked).
`plot_vector_motif_counts.R` gained an optional 5th argument (extra caption line) and `sanity_check_vector_motifs.py`
a check 7 (`--extra-tsv`, `--base-motifs-csv`: merged list == base + TSV, each once); both reproduce the first run
byte-identically without them. Old versions in `vectors/scripts/history/*.20261008-before-extra-motifs`.
Result (all 7 checks passed): REBASE NIES-39 motifs on pJMH224 — GCSGC 11, CGATCG 9, CTGGAG 2, GGTNACC 2, RCATGY 1;
count 0: CCGCGG, CGTACG, GACNNNGTC, TACGTA, and ATGCAT (shared with JMH MM-obs). PNG also in `output_files_plots/`.

---

## Additions of 2026-11-09 (main folders and `pacbio/`)

Developed on *Eggerthella lenta* 2243 (PacBio Revio, 1 contig). The drivers run them automatically. Steps 17-21
are side steps of driver B: no earlier step reads their output, so rerunning one clears no other step's marker
(step 21 reads 19-20: delete `21.done` too after rerunning those).

### 1q. Genome QA of the reference (report only)
- **Script** `stageA_run_tools/run_genome_qa.sh <genome.fasta> <aligned.sorted.bam> <outdir> <prefix> [threads]`
  (+ `genome_qa.py`, standard library + samtools/minimap2); driver A runs it after step 1 → `analysis/genome_qa/`
- 1 assembly stats (seqkit, QUAST without reference) · 2 completeness (CheckM2 1.0.1, `CHECKM2DB`) ·
  3 circularity (junction-spanning reads, end clipping, end overlap, dnaA position: prodigal + hmmsearch with KEGG
  K02313, `DNAA_HMM`, adaptive threshold 129.33) · 4 read support (coverage + clip hotspots in 1 kb windows) ·
  5 alignment quality (mapping summary, MAPQ, split reads, read length + clipping)
- **Out** `<P>_genome_qa_report.txt`, `_genome_qa_summary.tsv`, `_contigs.tsv`, and `1_assembly/` … `5_alignment/`.
  The reference is never changed. The CheckM2 container's DIAMOND needs a CPU with AVX2.

### 12-13 changed. Methylation-only motifs are plotted; `--exclude`
- Motifs observed in the methylation data with **no matching R-M gene** were only named in the caption; they are
  now drawn in their own facet, **"Unassigned (methylation only)"** (tile number 0, modification type in the axis
  label). Likely crosstalk (same motif assigned as another type, or flagged `likely_5mC_crosstalk`) stays in the
  caption. Every such motif and what was done with it: `motif_plots/<P>_methylation_only_motifs.csv`.
- Driver B's optional 5th argument `[exclude motifs]` (e.g. `RC`) is passed to steps 12-13 as `--exclude=M1,M2`:
  those motifs are never drawn and are named in the caption. Changing it does not reset markers: delete
  `analysis/.motif_steps/12.done` to redraw. Step 13 applies the same rules when recomputing the plot.

### 11 fixed. Fused proteins listed once per domain
MicrobeMod can list one protein twice (E. lenta `contig_1_1069`: Type I MT and SP rows, same operon and homolog);
step 11 now keeps one row per gene with the gene types joined (`MT/SP`) instead of failing.

### 17. Per-site methylation evidence at every candidate motif
- **Script** `stageC_motifs_plots/motif_methylation_evidence.py --genome … --per-protein … --plotted … --modkit-bed <X>_low.bed [--pb-csv <X>.basemods.csv.gz] --out …`
- **Out** `rebase_motifs/<P>_motif_methylation_evidence.tsv`
- The reverse question to motif calling: for every REBASE-predicted motif (best hits and `check` alternatives),
  every plotted motif (methylation-only ones are positive controls) and the controls GATC / CCWGG / GANTC, is the
  modifiable base methylated at its genome occurrences, even weakly? Verdict per motif from its best position:
  `methylated` (PacBio ≥ 50 % of sites with score ≥ 30, or modkit median ≥ 50 %), `partial` (≥ 10 % and ≥ 5x
  background), `not methylated`. N positions get no verdict.

### 18. DNA-modification defense systems heatmap
- **Script** `Rscript stageC_motifs_plots/plot_dna_defense_presence.R <padloc_filtered.csv> <df_systems.tsv> <df_genes.tsv> <out_prefix> [label]`
- **Out** `motif_plots/<P>_dna_defense_presence_heatmap.png` + `_plotted_data.csv`
- Complete Pt-Dnd (DndA-E + DndF-H), Pt-Ssp (SspA-D + SspF-H), BREX, Vsr/VSPR, Hachiman, DdmDE, coloured by which
  tool called them. Only systems a tool called count, never single HMM hits.

### 19-20. Domain architecture of every DNA MTase (19) and restriction endonuclease (20)
- **Script** `stageC_motifs_plots/rm_domains.py --enzyme mtase|rease …` + `plot_rm_domains.R`, then
  `motif_methylation_evidence.py --mtase-pieces …` → `analysis/mtase_domains/`, `analysis/rease_domains/`
- Enzyme set: MicrobeMod MT/RE genes, PADLOC/DefenseFinder MTase/REase names, and any protein with a Pfam DNA-MTase
  (19) or REase-specific (20) domain, so MTases outside R-M loci are included. Domains: Pfam 37 (`--cut_ga`) +
  MicrobeMod R-M HMMs. Overlapping domains become one piece, unannotated stretches ≥ 100 aa are pieces too; each
  piece is BLASTP-searched against REBASE (best hit + best motif-bearing hit), and that motif's per-site evidence
  is reported.
- **Out** `<P>_<e>_proteins.tsv`, `_domains.tsv`, `_pieces_rebase.tsv`, `_domains_report.txt`, `_domains.png`,
  `_motif_methylation_evidence.tsv`. Needs `PFAM_HMM` (Pfam-A.hmm 37.0); skipped with a warning without it.

### 21. R-M system maps (last step)
- **Script** `stageC_motifs_plots/rm_systems.py` + `plot_rm_systems.R` → `analysis/rm_systems/`
- Every MTase/REase of 19-20 that has other R-M proteins: grouped by a tool (MicrobeMod operon, PADLOC or
  DefenseFinder system) or as R-M neighbours ≤ 3 genes apart on the same strand. All members get the step-19
  analysis; one gene map with domains and motifs.
- **Out** `<P>_rm_systems.tsv`, `_rm_systems_genes.tsv`, `_rm_systems_pieces_rebase.tsv`, `_rm_systems_report.txt`,
  `_rm_systems.png`.

---

## PacBio pipeline (`pacbio/`)

For PacBio HiFi BAMs from `ccs` + `jasmine --6ma --keep-kinetics`: MM/ML tags `A+a.` (6mA, both strands) and
`C+m?` (5mC, **CpG only**), no 4mC, plus per-base kinetics (fi/fp/ri/rp). Self-contained copy of the pipeline;
nanopore samples run through it exactly as through the main folders. Overview: [`../pacbio/README.md`](../pacbio/README.md).

### Configuration: `pacbio/env.sh`
All locations in one file (a value already exported wins). `bin/` wraps the tools behind fixed names:
`defense-finder` adds `--models-dir`, `padloc` runs the container with `--data`, `MicrobeMod` puts the newer
modkit first, `Rscript` runs the PADLOC container's R with `Rprofile.R` (byte-order sort, see README).

Example: the values used for the *E. lenta* 2243 run on the Rubin lab cluster (2026-10-26 / 2026-11-09):
```bash
DB=/groups/rubin/databases
MICROBEMOD_ENV=$DB/microbemod/envs                      # MicrobeMod 1.5.0, prodigal 2.6.3, HMMER 3.4, BLAST+ 2.16.0
MODKIT_ENV=$DB/ont_modkit/env                           # modkit 0.6.3 (the MicrobeMod env has 0.4.0)
DEFENSEFINDER_ENV=$DB/DefenseFinder                     # DefenseFinder 3.0.0 / MacSyFinder 2.1.4
DEFENSEFINDER_MODELS=$DB/DefenseFinder_models/3.1.0     # defense-finder-models 3.1.0 + CasFinder 3.1.0
PADLOC_SIF=/shared/software/padloc/2/container/padloc.sif   # PADLOC 2.0.0, R 4.3.1
PADLOC_DB=$DB/padloc_dependencies/padloc-db-ver2        # PADLOC-DB v2.0.0
SMRT_BIN=$DB/smrtlink/26.2/smrtcmds/bin                 # SMRT Link 26.2
PFAM_HMM=/shared/software/interproscan/5.69-101.0/data/pfam/37.0/pfam_a.hmm
CHECKM2DB=/shared/db/checkm2/1.0.1/CheckM2_database/uniref100.KO.1.dmnd
DNAA_HMM=$DB/KEGG_kofamscan/profiles/K02313.hmm
# REBASE_DB default (inside the MicrobeMod env): 540,579 proteins, 2023-10-29 - identical to the cluster copy
```

### Platform detection
`detect_platform` (env.sh): `PLATFORM` if set, else `platform.txt` next to the BAM (written by step 1), else the
`@RG PL:PACBIO` header tag. Steps 1 and 5 and driver B branch on it.

### Steps that differ on PacBio data
| Step | Script | What changes |
|---|---|---|
| 1 | `stageA_run_tools/align_methylation_bam.sh` | `minimap2 -ax map-hifi -y` (tags kept as for nanopore); writes `alignment/platform.txt` |
| 5 | `stageA_run_tools/run_microbemod_call_methylation.sh` | `MicrobeMod call_methylation -m 6mA` (5mC is CpG-only, no 4mC); same for 8c |
| 5k | `stageA_run_tools/run_smrtlink_basemods.sh <bam> <ref> <outdir> <prefix> [threads] [maxCoverage=1000]` | SMRT Link kinetics, see below |
| 8p | `stageB_postprocess/pbmotifs_with_RM_genes.py` | SMRT Link motifs → MicrobeMod R-M genes |
| 12-13 | plot scripts (9th argument = PB-obs table), crosscheck `--pb-observed` | 4th source **PB-obs**; second plot set at Qmod 13 |
| 16 | `stageB_postprocess/compare_pacbio_vs_microbemod_motifs.py` | all motif sources side by side |
| 17 | `motif_methylation_evidence.py --pb-csv` | kinetics evidence as well as modkit |

### 5k. SMRT Link base modifications and motifs (driver A)
`ccs-kinetics-bystrandify` (one pseudo-read per strand, ip/pw tags) → `pbmm2 align --preset HIFI --sort` +
`pbindex` → `ipdSummary --identify m6A,m4C --pvalue 0.05 --methylFraction --maxCoverage $MAXCOV` (default 1000) →
`pbmotifmaker find` + `reprocess` at two cut-offs: **Qmod ≥ 100** (PacBio default) and **Qmod ≥ 13** (p < 0.05,
the usual site threshold in methods sections).
**Out** `smrtlink_basemods/<X>.basemods.gff/.csv.gz`, `<X>.motifs_score{100,13}.csv/.gff`,
`<X>.sites_p0.05_m6A_modified_base.tsv`, `<X>.sites_p0.05_m4C.tsv`, `params.txt`, per-substep markers in `.steps/`.
The bystrandified reads must **not** go to MicrobeMod: reverse-strand reads are reverse-complemented but keep the
original MM/ML tags. Disk: the aligned bystrand BAM is about the size of the input (253 GB BAM → 269 GB folder).

### 8p. PB-obs: SMRT Link motifs linked to R-M genes
`pbmotifs_with_RM_genes.py --motifs <X>.motifs_score{100,13}.csv --rm-genes <X>.rm.genes.tsv --outdir pacbio_combined --prefix <P>_PBkinetics[_score13]`.
Step 8's rules (imported from `combine_MicrobeMod_motifs_with_RM_genes.py`): same length, IUPAC-compatible on
either strand, type must agree (m6A↔6mA, m4C↔4mC), never Type IV. A `modified_base` motif (kinetic signal not
classified) matches on motif alone, marked "motif methylation type unknown". pbmotifmaker's two strands of a
non-palindromic motif are collapsed to one row. Outputs have step 8's columns, so the plot scripts read them as is.

### 12-13 on PacBio
Heatmaps with four sources (MM-obs, **PB-obs** = Qmod 100, MM-REBASE, PAD+DF) → `motif_plots/`, and the same with
the Qmod 13 motif set → `motif_plots_pb13/` (row label gets "(PacBio Qmod>=13)"); step 13 cross-checks both sets.
Methylation-only PB-obs motifs are drawn in the Unassigned facet with PacBio's own type names (m4C, ...).

### 16. PacBio vs MicrobeMod motif table
`compare_pacbio_vs_microbemod_motifs.py --pb100 … --pb13 … --mm-motifs … --mm-rm-genes … --per-protein … --out pacbio_combined/<P>_pacbio_vs_microbemod_motifs.tsv`:
one row per motif from PB-100, PB-13, MM-obs, MM-REBASE, PAD+DF (identical or reverse complement = same motif),
`found_by`, `iupac_compatible_with` (e.g. a degenerate PB-13 motif covering a specific REBASE one, not merged),
and a short `verdict`.

### SMALR feasibility (`pacbio/smalr_feasibility/`, not in the drivers)
Two scripts from the 2026-11-09 check of whether SMALR's single-molecule (SMp) mode can use HiFi per-strand
kinetics: (a) `count_motifs_per_strand_read.py` counts usable motif occurrences per strand-read on a reproducible
sample of the step-5k bystrandified BAM; (b) `b_sanity_check.py` (Python 2.7, SMALR env) checks that a subset BAM
loads through the exact pbcore/pysam calls SMALR makes. No methylation calls. Usage in `pacbio/README.md`.

### Reproducibility of `pacbio/` (2026-12-02)
`pacbio/drivers/run_defense_methylation_sample.sh` + `run_motif_steps_sample.sh <sample> Elen2243wt 12 '<label>' RC`,
run from this repository with `env.sh` set to the example values above, on a scratch copy of the E. lenta 2243
sample whose step 1-5, 1q and 5k folders were links to the original run (so drivers A's steps were skipped and
5b-21 recomputed): 59 output files, **57 byte-identical** to the original 2026-11-09 run; the other two
(`rebase_motifs/<P>_run_info.txt`, the step-8 `*_methylated_sites_check_report.txt`) differ only in the date and
input-path lines. Not rerun: steps 1-5, 1q, 5k themselves.
