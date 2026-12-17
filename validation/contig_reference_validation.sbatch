#!/bin/bash
#SBATCH --job-name=contig_ref_valid
#SBATCH --array=1-40
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --qos=normal
#SBATCH --output=/mnt/projects_tn03/these_emilie/snakemake/slurm_launch/logs/contig_ref_valid_%A_%a.out
#SBATCH --error=/mnt/projects_tn03/these_emilie/snakemake/slurm_launch/logs/contig_ref_valid_%A_%a.err

# Validation of the rank reference (2026-12-15): exact p0 with ties, the rank thresholds
# expressed in bp, fixed thresholds in bp, and one permuted gene per couple.
# Nothing existing is touched: a NEW output folder; distance_contig_reference is only READ,
# and every shared column is recomputed and compared with it.
#   all_refseq/output/distance_contig_validation_20261215/{genome}/{genome}_ARG-CONTIG_validation.csv.gz
# Method and columns: scripts/contig_reference_validation_60k.R
#
#   sbatch contig_reference_validation.sbatch
#
# Same 40 tasks and the same couples as contig_reference_exact.sbatch; a little slower
# (~0.7 s per genome), so about 15 min per task. Rerunning only does the missing genomes.
#
# Settings (sbatch --export=ALL,VAR=... contig_reference_validation.sbatch):
#   PAIRS   couples to process [PAIRS_classified.csv.gz of both_single]
#   OUT     output folder      [distance_contig_validation_20261215]
#   CHECK   folder of contig_reference_exact_60k.R to compare against [distance_contig_reference]
#           (CHECK="" skips the comparison)
#   FORCE   1 = redo genomes already done [0]
#
# After the run:   grep -h FAILED $OUT/_status/*.tsv

set -euo pipefail

BASE=/mnt/projects_tn03/these_emilie
AR=$BASE/snakemake/all_refseq/output
SIF=$BASE/snakemake/r-24.04.sif
SCRIPT=$BASE/snakemake/scripts/contig_reference_validation_60k.R

FORCE=${FORCE:-0}
PAIRS=${PAIRS-$AR/blast_distance_analysis/raw_scg_all_chi2_median_single_substrate/both_single/PAIRS_classified.csv.gz}
OUT=${OUT:-$AR/distance_contig_validation_20261215}
CHECK=${CHECK-$AR/distance_contig_reference}
[[ "$OUT" == "$AR/distance_random_genes" || "$OUT" == "$AR/distance_contig_reference" || "$OUT" == "$AR/distance" ]] \
  && { echo "OUT must be a new folder, not an existing results folder" >&2; exit 1; }

export TMPDIR=$BASE/snakemake/tmp/contig_ref_valid_${SLURM_JOB_ID:-manual}_${SLURM_ARRAY_TASK_ID:-0}
export TMP=$TMPDIR TEMP=$TMPDIR
mkdir -p "$TMPDIR" "$OUT" "$BASE/snakemake/slurm_launch/logs"
trap 'rm -rf "$TMPDIR"' EXIT

echo "host    : $(hostname)"
echo "job     : ${SLURM_JOB_ID:-manual} task ${SLURM_ARRAY_TASK_ID:-1}/${SLURM_ARRAY_TASK_COUNT:-1}"
echo "output  : $OUT   check: ${CHECK:-<none>}   force: $FORCE"
echo "started : $(date)"

[[ -s "$SIF" ]] || { echo "MISSING OR EMPTY: $SIF" >&2; exit 1; }
[[ -s "$SCRIPT" ]] || { echo "MISSING: $SCRIPT (copy contig_reference_validation_60k.R there)" >&2; exit 1; }
[[ -d "$AR/distance" && -d "$AR/anvio" ]] || { echo "MISSING: $AR/distance or $AR/anvio" >&2; exit 1; }
[[ -s "$PAIRS" ]] || { echo "MISSING OR EMPTY: $PAIRS" >&2; exit 1; }

LIST=$TMPDIR/genomes.txt
zcat "$PAIRS" | tail -n +2 | cut -d, -f1 | sort -u > "$LIST"
echo "genomes : $(wc -l < "$LIST")"

ARGS=(--genomes "$LIST" --distance_dir "$AR/distance" --anvio_dir "$AR/anvio" --output_dir "$OUT" --pairs "$PAIRS")
[[ -n "$CHECK" ]] && ARGS+=(--check_dir "$CHECK")
[[ "$FORCE" == "1" ]] && ARGS+=(--overwrite)

singularity exec --no-home -B /mnt/projects_tn03 -B /mnt/commonDatasets "$SIF" \
  Rscript "$SCRIPT" "${ARGS[@]}"

echo "finished: $(date)"
