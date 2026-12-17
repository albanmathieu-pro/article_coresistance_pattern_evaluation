#!/usr/bin/env bash
# Re-export _functions_raw.txt from backup DBs using COG20 annotations.
# Runs up to N_JOBS genomes in parallel.

SIF=/mnt/projects_tn03/these_emilie/snakemake/anvio_8.1.sif
BACKUP_DIR=/mnt/projects_tn03/these_emilie/snakemake/output/anvio_backup
LOG=/mnt/projects_tn03/these_emilie/snakemake/logs/export_cog20_functions.log
N_JOBS=35

mkdir -p "$(dirname "$LOG")"
> "$LOG"

export_one() {
    local g="$1"
    local db="$BACKUP_DIR/${g}/Ref_${g}.db"
    local out="$BACKUP_DIR/${g}/${g}_functions_raw.txt"

    if [[ ! -f "$db" ]]; then
        echo "[SKIP] missing db: $g" >> "$LOG"
        return
    fi

    singularity exec \
        --no-home \
        --bind /mnt/projects_tn03:/mnt/projects_tn03 \
        "$SIF" \
        anvi-export-functions \
            -c "$db" \
            --annotation-sources COG20_FUNCTION,COG20_CATEGORY,COG20_PATHWAY \
            -o "$out" \
        >> "$LOG" 2>&1 \
    && echo "[DONE] $g" >> "$LOG" \
    || echo "[FAIL] $g" >> "$LOG"
}

export -f export_one
export SIF BACKUP_DIR LOG

mapfile -t GENOMES < <(ls "$BACKUP_DIR")

echo "Exporting COG20 functions for ${#GENOMES[@]} genomes (${N_JOBS} parallel jobs)..."
printf '%s\n' "${GENOMES[@]}" | xargs -P "$N_JOBS" -I{} bash -c 'export_one "$@"' _ {}

echo "Done. Check $LOG for details."
echo "Failed genomes:"
grep "^\[FAIL\]" "$LOG" || echo "  none"
