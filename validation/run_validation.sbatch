#!/bin/bash
#SBATCH --job-name=validate_scripts
#SBATCH --output=/mnt/projects_tn03/these_emilie/snakemake/slurm_launch/logs/validate_scripts_%j.out
#SBATCH --error=/mnt/projects_tn03/these_emilie/snakemake/slurm_launch/logs/validate_scripts_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --qos=normal

# Validation of the scripts of the final report, on a synthetic set whose answers are known
# (2026-12-16). Nothing of the real analysis is read or written: the set is built from scratch in
# WORK and every output stays there.
#
#   sbatch run_validation.sbatch
#
# Settings (sbatch --export=ALL,VAR=...):
#   SCRIPTS  folder of make_test_data.py and the two checkers [the folder you submit from]
#   WORK     where the set and the outputs go [snakemake/tmp/validation_<job>]
#   PYTHON   a python3 with numpy, pandas and scipy [found automatically]
#   RSCRIPT  the Rscript that has glmmTMB, data.table and optparse [found automatically]
#
# Steps: build the set; run contig_reference_exact_60k.R on it and check the distances and the
# ranks; run blast_glmm_rank_paper_60k.R on it and check that each ARG class comes back with the
# odds ratio it was simulated with.
set -euo pipefail
BASE=/mnt/projects_tn03/these_emilie
# Slurm copies the batch script elsewhere before running it, so BASH_SOURCE is of no use here:
# the companion scripts are looked for in the directory the job was submitted from.
HERE=${SCRIPTS:-${SLURM_SUBMIT_DIR:-$PWD}}
WORK=${WORK:-$BASE/snakemake/tmp/validation_${SLURM_JOB_ID:-manual}}
SPECIES=$WORK/testset/species.csv
mkdir -p "$WORK" "$BASE/snakemake/slurm_launch/logs"
echo "host: $(hostname)  job: ${SLURM_JOB_ID:-manual}  work: $WORK  started: $(date)"

has_py() { "$1" -c 'import numpy, pandas, scipy' >/dev/null 2>&1; }
if [[ -n "${PYTHON:-}" ]]; then
  has_py "$PYTHON" || { echo "PYTHON=$PYTHON lacks numpy, pandas or scipy" >&2; exit 1; }
else
  for c in "$(command -v python3 || true)" /usr/local/bin/python3 "$HOME"/miniconda3/envs/*/bin/python3 "$HOME"/miniconda3/bin/python3; do
    [[ -x "$c" ]] || continue
    if has_py "$c"; then PYTHON=$c; break; fi
  done
fi
echo "python : ${PYTHON:-<none found>}"
[[ -n "${PYTHON:-}" ]] || { echo "No python3 with numpy, pandas and scipy was found; pass PYTHON=..." >&2; exit 1; }

has_r() { "$1" -e 'q(status = as.integer(!all(sapply(c("optparse", "data.table", "glmmTMB"), requireNamespace, quietly = TRUE))))' >/dev/null 2>&1; }
if [[ -n "${RSCRIPT:-}" ]]; then
  has_r "$RSCRIPT" || { echo "RSCRIPT=$RSCRIPT lacks optparse, data.table or glmmTMB" >&2; exit 1; }
else
  for c in "$(command -v Rscript || true)" /usr/local/bin/Rscript "$HOME"/miniconda3/envs/*/bin/Rscript "$HOME"/miniconda3/bin/Rscript /opt/R/*/bin/Rscript; do
    [[ -x "$c" ]] || continue
    if has_r "$c"; then RSCRIPT=$c; break; fi
  done
fi
echo "Rscript: ${RSCRIPT:-<none found>}"
[[ -n "${RSCRIPT:-}" ]] || { echo "No Rscript with glmmTMB was found; pass RSCRIPT=..." >&2; exit 1; }

REF_R=$BASE/snakemake/scripts/contig_reference_exact_60k.R
GLMM_R=$BASE/snakemake/scripts/blast_glmm_rank_paper_60k.R
for f in "$REF_R" "$GLMM_R"; do
  [[ -s "$f" ]] || { echo "MISSING: $f" >&2; exit 1; }
done
for f in make_test_data.py check_reference.py check_glmm.py; do
  [[ -s "$HERE/$f" ]] || { echo "MISSING: $HERE/$f — submit from the folder that holds the test scripts, or pass SCRIPTS=/path/to/validation_tests" >&2; exit 1; }
done
echo "scripts: $HERE"

echo; echo "=== 1. building the synthetic set"
"$PYTHON" "$HERE/make_test_data.py" --out "$WORK/testset"

echo; echo "=== 2. contig_reference_exact_60k.R on the synthetic set"
"$RSCRIPT" "$REF_R" --genomes "$WORK/testset/genomes.txt" \
  --distance_dir "$WORK/testset/distance" --anvio_dir "$WORK/testset/anvio" \
  --output_dir "$WORK/testset/contig_reference" --pairs "$WORK/testset/pairs.csv.gz" \
  --task_id 1 --n_tasks 1

echo; echo "=== 3. distances and ranks against the expected values"
"$PYTHON" "$HERE/check_reference.py" --set "$WORK/testset"

echo; echo "=== 4. blast_glmm_rank_paper_60k.R on the synthetic set"
mkdir -p "$WORK/glmm"
# the hand-built genome is left out here: its contigs are too short for a 2 % band to exist
"$RSCRIPT" "$GLMM_R" --pairs "$WORK/testset/pairs_rank.csv.gz" \
  --contig_ref_dir "$WORK/testset/contig_reference" --species "$SPECIES" \
  --parts 1,2 --min_species 2 --output_dir "$WORK/glmm" > "$WORK/glmm/run.log" 2>&1
tail -n 20 "$WORK/glmm/run.log"

echo; echo "=== 5. the models against the simulated odds ratios"
"$PYTHON" "$HERE/check_glmm.py" --set "$WORK/testset" --glmm "$WORK/glmm"

echo; echo "finished: $(date)"
