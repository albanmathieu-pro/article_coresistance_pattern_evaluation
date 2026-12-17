#!/bin/bash
#SBATCH --job-name=glmm_rank_paper
#SBATCH --output=/mnt/projects_tn03/these_emilie/snakemake/slurm_launch/logs/glmm_rank_paper_%j.out
#SBATCH --error=/mnt/projects_tn03/these_emilie/snakemake/slurm_launch/logs/glmm_rank_paper_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --qos=normal

# Rank-based GLMMs for the paper: global M1/M2/M3, per class, per gene pair (2026-12-14).
# Run AFTER contig_reference_exact.sbatch. Host Rscript (glmmTMB), as for the other GLMM scripts.
#   sbatch glmm_rank_paper.sbatch
# Settings (sbatch --export=ALL,VAR=...):  PARTS [1,2,3]   OUT [glmm_rank_paper_..._20261214]
set -euo pipefail
BASE=/mnt/projects_tn03/these_emilie
AR=$BASE/snakemake/all_refseq/output
ANA=$AR/blast_distance_analysis
PAIRS=$ANA/glmm_median_random_genes_couple_species_ncbi_gtdb_single_substrate_20261207/PAIRS_classified_random.csv.gz
CREF=$AR/distance_contig_reference
SPECIES=$ANA/species_ncbi_gtdb_20261207/GENOME_species_ncbi_gtdb.csv
SCRIPT=$BASE/snakemake/scripts/blast_glmm_rank_paper_60k.R
PARTS=${PARTS:-1,2,3}
OUT=${OUT:-$ANA/glmm_rank_paper_species_ncbi_gtdb_single_substrate_20261214}
export TMPDIR=$BASE/snakemake/tmp/glmm_rank_paper_${SLURM_JOB_ID:-manual}; export TMP=$TMPDIR TEMP=$TMPDIR
mkdir -p "$TMPDIR" "$BASE/snakemake/slurm_launch/logs"; trap 'rm -rf "$TMPDIR"' EXIT
echo "host: $(hostname)  job: ${SLURM_JOB_ID:-manual}  output: $OUT  started: $(date)"
for f in "$PAIRS" "$SPECIES" "$SCRIPT"; do [[ -s "$f" ]] || { echo "MISSING OR EMPTY: $f" >&2; exit 1; }; done
[[ -d "$CREF/_status" ]] || { echo "No contig reference yet: run contig_reference_exact.sbatch first." >&2; exit 1; }
if grep -qh FAILED "$CREF"/_status/*.tsv 2>/dev/null; then echo "Some genomes FAILED in $CREF/_status" >&2; exit 1; fi
[[ -e "$OUT" ]] && { echo "OUT exists: $OUT (choose another OUT; nothing deleted)" >&2; exit 1; }; mkdir -p "$OUT"
Rscript "$SCRIPT" --pairs "$PAIRS" --contig_ref_dir "$CREF" --species "$SPECIES" --parts "$PARTS" \
  --output_dir "$OUT" > "$OUT/run.log" 2>&1
echo "finished: $(date)"; ls -la "$OUT"
