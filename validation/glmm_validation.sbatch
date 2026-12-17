#!/bin/bash
#SBATCH --job-name=glmm_validation
#SBATCH --output=/mnt/projects_tn03/these_emilie/snakemake/slurm_launch/logs/glmm_validation_%j.out
#SBATCH --error=/mnt/projects_tn03/these_emilie/snakemake/slurm_launch/logs/glmm_validation_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --qos=normal

# Validation GLMMs (2026-12-15): alternative reference at the short thresholds, fixed
# thresholds in bp, exact p0, permutation null. Host Rscript (glmmTMB), as for the other
# GLMM scripts. Nothing existing is touched: a new OUT folder, refused if it exists.
#
#   MODE=noargmrg sbatch glmm_validation.sbatch     # now: needs only distance_contig_reference
#   MODE=exact    sbatch glmm_validation.sbatch     # after contig_reference_validation.sbatch
#   MODE=kb       sbatch glmm_validation.sbatch     # after contig_reference_validation.sbatch
#   MODE=perm     sbatch glmm_validation.sbatch     # after contig_reference_validation.sbatch
#
# Settings (sbatch --export=ALL,VAR=...):  MODE [noargmrg]  PARTS [1,2]  OUT [glmm_validation_<MODE>_20261215]
#   RSCRIPT  the Rscript that has glmmTMB [found automatically]
set -euo pipefail
BASE=/mnt/projects_tn03/these_emilie
AR=$BASE/snakemake/all_refseq/output
ANA=$AR/blast_distance_analysis
PAIRS=$ANA/glmm_median_random_genes_couple_species_ncbi_gtdb_single_substrate_20261207/PAIRS_classified_random.csv.gz
SPECIES=$ANA/species_ncbi_gtdb_20261207/GENOME_species_ncbi_gtdb.csv
SCRIPT=$BASE/snakemake/scripts/blast_glmm_validation_60k.R
MODE=${MODE:-noargmrg}
PARTS=${PARTS:-1,2}
if [[ "$MODE" == "noargmrg" ]]; then CREF=${CREF:-$AR/distance_contig_reference}
else CREF=${CREF:-$AR/distance_contig_validation_20261215}; fi
OUT=${OUT:-$ANA/glmm_validation_${MODE}_20261215}
export TMPDIR=$BASE/snakemake/tmp/glmm_validation_${SLURM_JOB_ID:-manual}; export TMP=$TMPDIR TEMP=$TMPDIR
mkdir -p "$TMPDIR" "$BASE/snakemake/slurm_launch/logs"; trap 'rm -rf "$TMPDIR"' EXIT
echo "host: $(hostname)  job: ${SLURM_JOB_ID:-manual}  mode: $MODE  ref: $CREF  output: $OUT  started: $(date)"
for f in "$PAIRS" "$SPECIES" "$SCRIPT"; do [[ -s "$f" ]] || { echo "MISSING OR EMPTY: $f" >&2; exit 1; }; done
[[ -d "$CREF/_status" ]] || { echo "No reference yet in $CREF" >&2; exit 1; }
if grep -qh FAILED "$CREF"/_status/*.tsv 2>/dev/null; then echo "Some genomes FAILED in $CREF/_status" >&2; exit 1; fi
# An earlier attempt may have left an OUT holding nothing but its run.log: that one is reused.
if [[ -e "$OUT" ]]; then
  left=$(ls -A "$OUT" | grep -v '^run\.log$' || true)
  [[ -z "$left" ]] || { echo "OUT exists and holds results: $OUT (choose another OUT; nothing deleted)" >&2; exit 1; }
  echo "reusing the empty folder left by a failed run: $OUT"
fi
mkdir -p "$OUT"

# glmmTMB, data.table and optparse are in your own R, not in /usr/lib/R: a job submitted from a
# shell without that R on its PATH gets the bare system R and stops at the first library() call.
# RSCRIPT=/path/to/Rscript overrides the search below.
has_pkgs() { "$1" -e 'q(status = as.integer(!all(sapply(c("optparse", "data.table", "glmmTMB"), requireNamespace, quietly = TRUE))))' >/dev/null 2>&1; }
if [[ -n "${RSCRIPT:-}" ]]; then
  has_pkgs "$RSCRIPT" || { echo "RSCRIPT=$RSCRIPT has no optparse, data.table or glmmTMB" >&2; exit 1; }
else
  for cand in "$(command -v Rscript || true)" "$HOME"/miniconda3/envs/*/bin/Rscript "$HOME"/miniconda3/bin/Rscript /usr/local/bin/Rscript; do
    [[ -x "$cand" ]] || continue
    if has_pkgs "$cand"; then RSCRIPT=$cand; break; fi
  done
fi
[[ -n "${RSCRIPT:-}" ]] || { echo "No Rscript with optparse, data.table and glmmTMB was found. Submit from the shell (or conda environment) you used for glmm_rank_paper.sbatch, or pass RSCRIPT=/path/to/Rscript." >&2; exit 1; }
echo "Rscript : $RSCRIPT"

"$RSCRIPT" "$SCRIPT" --pairs "$PAIRS" --contig_ref_dir "$CREF" --species "$SPECIES" --mode "$MODE" --parts "$PARTS" \
  --output_dir "$OUT" > "$OUT/run.log" 2>&1
echo "finished: $(date)"; ls -la "$OUT"
