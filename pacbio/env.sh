# Tool and database locations for the pacbio/ pipeline. Sourced by every shell script in pacbio/ (and by the
# bin/ wrappers). EDIT THE VALUES BELOW for your system, or export the variables before running: a value already
# set in the environment wins. docs/RUN_ORDER.md ("PacBio pipeline") lists the versions used.
SC=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)          # this pacbio/ folder

# --- software ---
MICROBEMOD_ENV=${MICROBEMOD_ENV:-/path/to/envs/microbemod}       # MicrobeMod 1.5.x, prodigal, HMMER, BLAST+, cath-resolve-hits; its python has pandas, biopython
MODKIT_ENV=${MODKIT_ENV:-$MICROBEMOD_ENV}                        # modkit >= 0.6 (put a newer one here if the MicrobeMod env has an old one)
DEFENSEFINDER_ENV=${DEFENSEFINDER_ENV:-/path/to/envs/defensefinder}   # DefenseFinder 3.0.0 / MacSyFinder 2.1.4
PADLOC_SIF=${PADLOC_SIF:-/path/to/padloc.sif}                    # PADLOC 2.0.0 container; its R 4.3.1 has the plotting packages
SMRT_BIN=${SMRT_BIN:-/path/to/smrtlink/smrtcmds/bin}             # SMRT Link SMRT Tools (pbmm2, ipdSummary, pbmotifmaker, ccs-kinetics-bystrandify, samtools)

# --- databases ---
DEFENSEFINDER_MODELS=${DEFENSEFINDER_MODELS:-/path/to/DefenseFinder_models/3.1.0}   # defense-finder-models 3.1.0 + CasFinder 3.1.0
PADLOC_DB=${PADLOC_DB:-/path/to/padloc-db/v2.0.0}                # PADLOC-DB v2.0.0
REBASE_DB=${REBASE_DB:-$MICROBEMOD_ENV/lib/python3.11/site-packages/MicrobeMod/db/rebase_blast/all_rebase_proteins.faa}
PFAM_HMM=${PFAM_HMM:-/path/to/pfam/37.0/Pfam-A.hmm}              # steps 19-21 (skipped with a warning if missing)
CHECKM2DB=${CHECKM2DB:-/path/to/CheckM2_database/uniref100.KO.1.dmnd}   # step 1q
DNAA_HMM=${DNAA_HMM:-/path/to/kofam/profiles/K02313.hmm}         # step 1q (KEGG KOfam dnaA profile)
export PFAM_HMM CHECKM2DB DNAA_HMM

R=${R:-$SC/bin/Rscript}; PY=${PY:-$MICROBEMOD_ENV/bin/python}
# wrappers first (defense-finder, padloc, MicrobeMod, Rscript); minimap2, samtools, seqkit, quast, checkm2 from PATH
export PATH=$SC/bin:$MICROBEMOD_ENV/bin:$PATH

# Sequencing platform of a reads BAM: pacbio or ont. In order: PLATFORM in the environment; platform.txt
# next to the BAM (written by align_methylation_bam.sh, since the minimap2 BAM has no @RG); the @RG PL tag.
#   pacbio: HiFi + jasmine tags (6mA genome-wide, 5mC CpG-only, no 4mC) -> map-hifi, MicrobeMod -m 6mA
#   ont:    the original pipeline, unchanged (map-ont, MicrobeMod defaults 6mA,5mC,4mC,5hmC)
detect_platform() {
  if [ -n "${PLATFORM:-}" ]; then echo "$PLATFORM"; return; fi
  if [ -f "$(dirname "$1")/platform.txt" ]; then cat "$(dirname "$1")/platform.txt"; return; fi
  if samtools view -H "$1" | grep -q $'^@RG.*\tPL:PACBIO'; then echo pacbio; else echo ont; fi
}
# MicrobeMod --methylation_types per platform
microbemod_mod_types() { [ "$1" = pacbio ] && echo 6mA || echo 6mA,5mC,4mC,5hmC; }
