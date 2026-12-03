# PacBio pipeline (`pacbio/`)

The defense + methylation pipeline of the main folders, extended for **PacBio HiFi** reads
(Revio/Sequel II, `ccs`/`jasmine --6ma --keep-kinetics`). It is self-contained: every script its drivers call is
in this folder, and all tool and database paths live in one file, `env.sh`. On **nanopore** data it runs exactly
the main pipeline's steps (the platform is detected per sample).

Step-by-step reference: [`../docs/RUN_ORDER.md`](../docs/RUN_ORDER.md), section "PacBio pipeline".

## Layout

| Folder | Contents |
|---|---|
| `env.sh` | **edit once**: tool/database locations (or export them), `detect_platform`, MicrobeMod methylation types per platform |
| `bin/` | wrappers that put the tools behind fixed names: `defense-finder` (pins `--models-dir`), `padloc` (container + `--data`), `MicrobeMod` (newer modkit first on `PATH`), `Rscript` (PADLOC container R; `Rprofile.R` restores byte-order sorting) |
| `stageA_run_tools/` | steps 1, 1q, 2-5, 5k (`run_smrtlink_basemods.sh`), 8c |
| `stageB_postprocess/` | 5b-8, 8b, 8p (`pbmotifs_with_RM_genes.py`), 16 (`compare_pacbio_vs_microbemod_motifs.py`), 8c comparisons |
| `stageC_motifs_plots/` | 9-15, 17-21 |
| `drivers/` | `run_defense_methylation_sample.sh` (1, 1q, 2-5, 5k), `run_motif_steps_sample.sh` (5b-21), `run_8c_downstream.sh` |
| `smalr_feasibility/` | one-off checks of whether SMALR single-molecule (SMp) analysis is possible on HiFi kinetics (not part of the drivers) |

Copies of scripts that are byte-identical to the main folders are listed as such in `../MANIFEST.sha256`
(same sha256).

## Run

```bash
# 1. fill in env.sh (or export MICROBEMOD_ENV, SMRT_BIN, ... before running)
# 2. one folder per sample:
#      <sample>/<anything>_results/<NAME>/<NAME>_1_reference.fasta
#      <sample>/<anything>_bam/<reads>.bam          HiFi BAM with jasmine MM/ML tags AND kinetics (fi/fp/ri/rp)
bash pacbio/drivers/run_defense_methylation_sample.sh <sample> 12
bash pacbio/drivers/run_motif_steps_sample.sh <sample> <prefix> 12 '<heatmap row label>' [exclude motifs, e.g. RC]
```
`MAXCOV` (default 1000) sets ipdSummary's `--maxCoverage`; `PLATFORM=pacbio|ont` overrides detection. Both drivers
are retry-safe (`.done` markers); logs go to `<sample>/analysis/logs/`. Everything is written to `<sample>/analysis/`.

## What differs from nanopore

| Step | PacBio |
|---|---|
| 1 | `minimap2 -ax map-hifi -y` (instead of `map-ont`); writes `alignment/platform.txt` |
| 5 | MicrobeMod `call_methylation -m 6mA`: jasmine's 5mC is CpG-only and there are no 4mC calls |
| 5k | SMRT Link: `ccs-kinetics-bystrandify` → `pbmm2 align --preset HIFI` → `ipdSummary --identify m6A,m4C --pvalue 0.05 --methylFraction --maxCoverage 1000` → `pbmotifmaker` at Qmod ≥ 100 and ≥ 13 → `smrtlink_basemods/` |
| 8p | SMRT Link motifs linked to MicrobeMod R-M genes with step 8's rules → `pacbio_combined/<P>_PBkinetics[_score13]_*` |
| 12-13 | heatmaps + crosscheck with the extra **PB-obs** source (Qmod 100) → `motif_plots/`; the Qmod 13 set → `motif_plots_pb13/` |
| 16 | `pacbio_combined/<P>_pacbio_vs_microbemod_motifs.tsv`: PB-100, PB-13, MM-obs, MM-REBASE, PAD+DF side by side |
| 17 | per-site evidence from the PacBio kinetics (`basemods.csv.gz`) as well as the modkit pileup |

Step 5k needs about 2x the input BAM in disk space (the bystrandified, aligned BAM); for a 253 GB Revio BAM the
`smrtlink_basemods/` folder was 269 GB. Never feed the bystrandified BAM to MicrobeMod (wrong 6mA positions on
the reverse-strand reads).

## SMALR feasibility (`smalr_feasibility/`)

Two stand-alone scripts from the 2026-11-09 check of whether SMALR's single-molecule mode could be run on HiFi
per-strand kinetics. No methylation calls are made.
- `count_motifs_per_strand_read.py` (Python 3): from `samtools view -F 0x904` of the step-5k bystrandified,
  aligned BAM on stdin, counts per strand-read how many occurrences of each candidate motif are usable
  (aligned match, ≥ `--edge` nt from the ends, non-zero `ip`); reproducible bottom-k sample of `--n` molecules.
  The motif list is set in `MOTIFS` at the top of the script.
  `samtools view -F 0x904 -e '[zm] % 79 == 0' <bystrand.aligned.bam> | python count_motifs_per_strand_read.py --n 100000 --orient template --edge 10 --out a_per_strand_read_counts.tsv --summary a_summary.json`
  (the ZMW pre-filter `% 79` was chosen to leave a little over 100,000 molecules of the E. lenta run)
- `b_sanity_check.py` (Python 2.7, SMALR env): does a subset BAM load through the exact pbcore/pysam calls SMALR
  uses? `python b_sanity_check.py <subset.bam with .pbi> <reference.fasta> [<reference.fasta> ...]`. SMALR needs
  FASTA headers that are exactly the BAM contig names (strip e.g. ` [gcode=11] [topology=linear]`).
