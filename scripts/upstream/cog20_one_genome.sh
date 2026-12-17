#!/bin/bash
# COG20 annotation for ONE genome -> all_refseq/output/gen_env/functions/{G}_functions_raw.txt
#
# Why this lives outside the main pipeline, and outside its container:
#
#   pipeline-denovo-alban-v0.0.10.sif  ships an old anvi'o: writes contigs-db v20,
#                                      only knows COG14 whatever --cog-version says.
#   snakemake/anvio_8.1.sif            anvi'o v8 "marie": contigs-db v21, COG20 default.
#
# So COG20 cannot be a rule in Snakefile_phase2 -- the databases would have to be
# migrated to v21, and every phase-1/phase-2 rule still reads them as v20. Migrating
# in place would break the pipeline underneath itself.
#
# The way out is the one already used to build output/anvio_backup/ for the 252-genome
# set (documented in alban_test.md): copy the db, migrate the copy, annotate the copy,
# export its functions table, delete the copy. Only the TSV survives, so the v20
# databases the pipeline depends on are never touched.
#
# Cost, from the 5028-genome benchmarks of the old run_cogs rule: ~166 s at 10 threads
# per genome, dominated by DIAMOND loading the 1.4 GB COG.dmnd rather than by the
# alignment itself. Run cog20_array.sbatch on a few hundred genomes and check the
# reports before committing the full ~2-3 days.
#
# Idempotent: a genome whose functions file already exists is skipped, so a killed
# array can simply be resubmitted. Outputs are written to a temp path and moved into
# place only on success, so a killed job never leaves a truncated TSV behind.

set -uo pipefail

G="$1"
THREADS="${2:-5}"

BASE=/mnt/projects_tn03/these_emilie/snakemake
cd "$BASE" || exit 1

SIF="$BASE/anvio_8.1.sif"

# A COPY of DBs/COGs_alban, which is the data dir that actually produced the existing
# COG20 annotations (April 2026, scripts/anvi-run-ncbi-cogs_TEST.sh) and whose DIAMOND
# index was built with diamond 2.1.8.162 -- the exact version inside anvio_8.1.sif.
# anvi'o is never shown the original: it only ever sees this copy.
#
# This path is a BASE directory holding a COG20/ subdirectory, and it MUST stay that
# way. Given a data root whose files sit at its own top level, anvi'o concludes it is
# the legacy 2014 layout and MOVES the whole tree into a new COG14/ subdirectory
# (cogs.py, COGsSetup). It did that to DBs/COGs/COG20 on 4 sept. With a COG20/
# subdirectory present that branch is unreachable, and the guard below refuses to start
# if it ever stopped being present -- which is exactly the state such a move produces.
COGDIR=/mnt/projects_tn03/these_emilie/DBs/COGs_60k

SRC_DB="all_refseq/output/anvio/$G/Ref_$G.db"
OUTDIR="all_refseq/output/gen_env/functions"
OUT="$OUTDIR/${G}_functions_raw.txt"
REPORT="all_refseq/output/gen_env/reports"
TMPROOT="$BASE/all_refseq/tmp/cog20"

mkdir -p "$OUTDIR" "$REPORT" "$REPORT/failures" "$TMPROOT"

# Already done: nothing to do.
[ -s "$OUT" ] && exit 0

# The COG data directory must be a BASE holding a COG20 subdirectory. Checked here, on
# every genome, because getting it wrong does not merely fail: anvi'o reads a data root
# without version subdirectories as the legacy 2014 layout and MOVES the whole thing
# into a new directory called COG14. It did that to DBs/COGs/COG20 on the first
# calibration run. Refusing to start is the only way that cannot happen again.
if [ ! -s "$COGDIR/COG20/COG.txt" ] || [ ! -s "$COGDIR/COG20/PID-TO-CID.cPickle" ]; then
    echo "$G bad_cog_data_dir:$COGDIR" >> "$REPORT/cog20_failed.txt"
    exit 1
fi

if [ ! -s "$SRC_DB" ]; then
    echo "$G missing:Ref_$G.db" >> "$REPORT/cog20_no_input.txt"
    exit 0
fi

# A fresh, uniquely named directory per attempt -- never a path derived from the genome
# name. A fixed path is reused by a retry, and on NFS the previous attempt leaves behind
# silent .nfsXXXX placeholders for files that were still open when it was removed. The
# directory then survives the cleanup ("Directory not empty"), and the next attempt on
# that genome starts inside someone else's leftovers. That cost 96 of 400 genomes on the
# first real calibration run.
WORK=$(mktemp -d "$TMPROOT/${G}.XXXXXXXX") || {
    echo "$G mktemp" >> "$REPORT/cog20_failed.txt"; exit 1; }

# HOME and the temporary directory are kept apart. anvi'o holds file handles open under
# both, and pointing them at one directory is what turned the cleanup into a race.
mkdir -p "$WORK/home" "$WORK/tmp"

# --home, not SINGULARITYENV_HOME: singularity refuses to override HOME through the
# environment ("Overriding HOME environment variable ... is not permitted") and falls
# back to the real NFS home, which is the last place dozens of concurrent anvi'o
# processes should be contending over ~/.anvio.
ANVI() {
    singularity exec \
        --home "$WORK/home" \
        -B /mnt/projects_tn03 \
        "$SIF" /opt/conda/envs/anvioenv/bin/"$@"
}

# NFS placeholders are released when the process that held them exits, so a second pass
# after a short pause clears what the first could not. Failing to clean up is never a
# reason to fail the genome: the output is already in place by then.
cleanup() {
    rm -rf "$WORK" 2>/dev/null || { sleep 2; rm -rf "$WORK" 2>/dev/null; }
    return 0
}
fail() { echo "$G $1" >> "$REPORT/cog20_failed.txt"; cleanup; exit 1; }

# Run one anvi'o step, keeping BOTH streams. anvi'o prints its ConfigError to stdout,
# not stderr: the first calibration run sent stdout to /dev/null and 400 genomes failed
# with nothing in the log but progress noise. Never discard stdout here.
#
# The capture is per genome, and is copied to reports/failures/{genome}.log only when
# the step fails. One shared append-mode log would interleave the output of every
# concurrent worker into something unreadable, which is what the first run produced.
run_step() {
    local name="$1"; shift
    if ! ANVI "$@" > "$WORK/step.log" 2>&1; then
        {
            echo "=== $G / $name / $(date -Is) ==="
            cat "$WORK/step.log" 2>/dev/null || echo "(no output captured)"
        } > "$REPORT/failures/${G}.log"
        fail "$name"
    fi
}

DB="$WORK/Ref_$G.db"
cp -f "$SRC_DB" "$DB" || fail copy

# 1. v20 -> v21. --migrate-quickly skips anvi'o's own backup: this is already a
#    throwaway copy, and the original is untouched on disk.
run_step migrate anvi-migrate "$DB" --migrate-quickly

# 2. COG20. --cog-data-dir is the base holding COG20/ (see the guard above); the
#    explicit --cog-version is belt and braces so a container default cannot silently
#    drop us back to COG14.
run_step run_cogs anvi-run-ncbi-cogs -c "$DB" \
    --cog-data-dir "$COGDIR" \
    --cog-version COG20 \
    --temporary-dir-path "$WORK/tmp" \
    -T "$THREADS"

# 3. Export. The v20 database carried no function source (the pipeline runs HMMs only,
#    and HMM hits are not functions), so this table is COG20_FUNCTION / COG20_CATEGORY
#    / COG20_PATHWAY only -- same shape as the 252-genome anvio_backup files.
run_step export anvi-export-functions -c "$DB" -o "$WORK/functions.tmp"

[ -s "$WORK/functions.tmp" ] || fail empty_export
mv -f "$WORK/functions.tmp" "$OUT" || fail move

cleanup
echo "$G" >> "$REPORT/cog20_done.txt"
