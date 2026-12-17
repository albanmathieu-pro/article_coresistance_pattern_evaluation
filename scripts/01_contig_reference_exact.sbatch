#!/bin/bash
#SBATCH --job-name=contig_ref_exact
#SBATCH --array=1-40
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --qos=normal
#SBATCH --output=/mnt/projects_tn03/these_emilie/snakemake/slurm_launch/logs/contig_ref_exact_%A_%a.out
#SBATCH --error=/mnt/projects_tn03/these_emilie/snakemake/slurm_launch/logs/contig_ref_exact_%A_%a.err

# EXACT reference for the ARG-MRG distances (2026-12-11): for each ARG-MRG couple, the distance from the ARG to
# EVERY gene of its contig (no random draw), summarised as the exact median and the rank of the MRG, with two
# references: all genes (minus the ARG and the MRG of the couple) and all genes minus every ARG and MRG of the
# genome (SCGs kept). One file per genome:
#   all_refseq/output/distance_contig_reference/{genome}/{genome}_ARG-CONTIG_reference.csv.gz
# Method and columns: scripts/contig_reference_exact_60k.R
#
#   sbatch contig_reference_exact.sbatch
#
# 40 tasks, stride slices of the genome list (~920 genomes each); measured ~0.5 s per genome, so ~10 min per
# task. Rerunning the same command only does the genomes that are missing; FORCE=1 redoes everything.
#
# Settings (sbatch --export=ALL,VAR=... contig_reference_exact.sbatch):
#   PAIRS   couples to process [PAIRS_classified.csv.gz of both_single]; PAIRS="" = every couple of every distance file
#   OUT     output folder      [distance_contig_reference]  (never the folder of the random draws)
#   FORCE   1 = redo genomes already done [0]
#
# After the run:   grep -h FAILED $OUT/_status/*.tsv

set -euo pipefail

BASE=/mnt/projects_tn03/these_emilie
AR=$BASE/snakemake/all_refseq/output
SIF=$BASE/snakemake/r-24.04.sif
SCRIPT=$BASE/snakemake/scripts/contig_reference_exact_60k.R

FORCE=${FORCE:-0}
PAIRS=${PAIRS-$AR/blast_distance_analysis/raw_scg_all_chi2_median_single_substrate/both_single/PAIRS_classified.csv.gz}
OUT=${OUT:-$AR/distance_contig_reference}
[[ "$OUT" == "$AR/distance_random_genes" ]] && { echo "OUT must not be the random-draw folder" >&2; exit 1; }

export TMPDIR=$BASE/snakemake/tmp/contig_ref_exact_${SLURM_JOB_ID:-manual}_${SLURM_ARRAY_TASK_ID:-0}
export TMP=$TMPDIR TEMP=$TMPDIR
mkdir -p "$TMPDIR" "$OUT" "$BASE/snakemake/slurm_launch/logs"
trap 'rm -rf "$TMPDIR"' EXIT

echo "host    : $(hostname)"
echo "job     : ${SLURM_JOB_ID:-manual} task ${SLURM_ARRAY_TASK_ID:-1}/${SLURM_ARRAY_TASK_COUNT:-1}"
echo "pairs   : ${PAIRS:-<every couple of the distance files>}"
echo "output  : $OUT   force: $FORCE"
echo "started : $(date)"

[[ -s "$SIF" ]] || { echo "MISSING OR EMPTY: $SIF" >&2; exit 1; }
[[ -s "$SCRIPT" ]] || { echo "MISSING: $SCRIPT (copy contig_reference_exact_60k.R there)" >&2; exit 1; }
[[ -d "$AR/distance" && -d "$AR/anvio" ]] || { echo "MISSING: $AR/distance or $AR/anvio" >&2; exit 1; }

LIST=$TMPDIR/genomes.txt
if [[ -n "$PAIRS" ]]; then
  [[ -s "$PAIRS" ]] || { echo "MISSING OR EMPTY: $PAIRS" >&2; exit 1; }
  zcat "$PAIRS" | tail -n +2 | cut -d, -f1 | sort -u > "$LIST"
else
  ls "$AR/distance" | grep '^GCF_' | sort > "$LIST"
fi
echo "genomes : $(wc -l < "$LIST")"

ARGS=(--genomes "$LIST" --distance_dir "$AR/distance" --anvio_dir "$AR/anvio" --output_dir "$OUT")
[[ -n "$PAIRS" ]] && ARGS+=(--pairs "$PAIRS")
[[ "$FORCE" == "1" ]] && ARGS+=(--overwrite)

singularity exec --no-home -B /mnt/projects_tn03 -B /mnt/commonDatasets "$SIF" \
  Rscript "$SCRIPT" "${ARGS[@]}"

echo "finished: $(date)"
