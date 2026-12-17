#!/usr/bin/env bash
# Build the eight data files of the study and send them to Nextcloud with rclone.
# For the authors: readers only need scripts/download_data.sh.
#
#   ./scripts/upload_nextcloud.sh                     # build and send every file
#   ./scripts/upload_nextcloud.sh genomes.txt distances.tar.gz   # only these
#
# Settings, by environment variable:
#   REMOTE  rclone destination   (default nextcloud:data_sharing/article_coresistance_pattern_evaluation)
#   AR      the pipeline output folder (default /mnt/projects_tn03/these_emilie/snakemake/all_refseq/output)
#   STAGE   local folder where each file is built before it is sent, ~2.3 GB at most
#           (default $TMPDIR/nextcloud_upload). A file already in STAGE is not rebuilt.
#   KEEP=1  keep the staged files after a successful send (default: delete each one once sent)
#
# Each file is sent with `rclone copyto`, which compares sizes and the Nextcloud checksum, so a
# rerun skips what is already on the share and resends what is incomplete. SHA256SUMS on the share
# is rebuilt at the end from the files there, for readers to check their downloads.
set -euo pipefail

REMOTE="${REMOTE:-nextcloud:data_sharing/article_coresistance_pattern_evaluation}"
AR="${AR:-/mnt/projects_tn03/these_emilie/snakemake/all_refseq/output}"
STAGE="${STAGE:-${TMPDIR:-/tmp}/nextcloud_upload}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BDA="$AR/blast_distance_analysis"
PAIRS_SRC="$BDA/glmm_median_random_genes_couple_species_ncbi_gtdb_single_substrate_20261207/PAIRS_classified_random.csv.gz"
SPECIES_SRC="$BDA/species_ncbi_gtdb_20261207/GENOME_species_ncbi_gtdb.csv"
FLANK_SRC="$AR/gen_env/flank100_single_substrate_20261214/FLANK100_single_substrate_COG20.tsv.gz"
ALL=(contig_reference.tar.gz PAIRS_classified_random.csv.gz GENOME_species_ncbi_gtdb.csv.gz
     genomes.txt gene_coords.tar.gz distances.tar.gz
     FLANK100_single_substrate_COG20.tsv.gz integron_tables.tar.gz)

command -v rclone >/dev/null || { echo "rclone not found" >&2; exit 1; }
rclone lsd "${REMOTE%%:*}:" >/dev/null || { echo "cannot reach remote ${REMOTE%%:*}: (rclone config?)" >&2; exit 1; }
mkdir -p "$STAGE"
rclone mkdir "$REMOTE"

# the study's genomes, from the couples (kept in STAGE, used to slim gene_coords and distances)
need_genomes() {
  [[ -s "$STAGE/genomes.list" ]] || zcat "$PAIRS_SRC" | tail -n +2 | cut -d, -f1 | sort -u > "$STAGE/genomes.list"
}

# build <name>: write $STAGE/<name> from the pipeline output (atomically, via .part)
build() {
  local name="$1" out="$STAGE/$1" tmp="$STAGE/$1.part"
  case "$name" in
    contig_reference.tar.gz)
      tar -czf "$tmp" -C "$AR" --transform 's,^distance_contig_reference,contig_reference,' \
          distance_contig_reference ;;
    PAIRS_classified_random.csv.gz)
      cp "$PAIRS_SRC" "$tmp" ;;
    GENOME_species_ncbi_gtdb.csv.gz)
      gzip -c "$SPECIES_SRC" > "$tmp" ;;
    genomes.txt)   # from the couples, so that it matches them exactly
      zcat "$PAIRS_SRC" | tail -n +2 | cut -d, -f1 | sort -u > "$tmp" ;;
    gene_coords.tar.gz)   # the four columns step 1 reads, same folder layout (see 00_prepare_gene_coords.sh)
      local slim="$STAGE/gene_coords"
      rm -rf "$slim"
      need_genomes
      "$HERE/scripts/00_prepare_gene_coords.sh" "$AR/anvio" "$slim" "$STAGE/genomes.list"
      tar -czf "$tmp" -C "$STAGE" gene_coords
      rm -rf "$slim" ;;
    distances.tar.gz)   # step 1 reads only {genome}/{genome}_ARG-MRG_distances.csv, study genomes only
      need_genomes
      sed 's,.*,distance/&/&_ARG-MRG_distances.csv,' "$STAGE/genomes.list" > "$STAGE/distances.list"
      tar -czf "$tmp" -C "$AR" -T "$STAGE/distances.list" ;;
    FLANK100_single_substrate_COG20.tsv.gz)
      cp "$FLANK_SRC" "$tmp" ;;
    integron_tables.tar.gz)
      tar -czf "$tmp" -C "$AR/integrons" single_substrate_arg_overlap_20261116 ;;
    *) echo "unknown file: $name" >&2; return 1 ;;
  esac
  mv -f "$tmp" "$out"
}

FILES=("$@"); [[ ${#FILES[@]} -gt 0 ]] || FILES=("${ALL[@]}")
for f in "${FILES[@]}"; do
  if [[ -s "$STAGE/$f" ]]; then echo "[have ] $f"; else echo "[build] $f"; build "$f"; fi
  ( cd "$STAGE" && sha256sum -- "$f" > "$f.sha256" )
  echo "[send ] $f ($(du -h "$STAGE/$f" | cut -f1)) -> $REMOTE/$f"
  rclone copyto --copy-links "$STAGE/$f" "$REMOTE/$f" --checksum --stats-one-line --stats 30s -v
  rclone copyto "$STAGE/$f.sha256" "$REMOTE/.sha256/$f.sha256"
  [[ "${KEEP:-0}" == 1 ]] || rm -f "$STAGE/$f"
done

# SHA256SUMS for readers, from every per-file checksum on the share
rclone cat "$REMOTE/.sha256" --include '*.sha256' | sort -k2 > "$STAGE/SHA256SUMS"
rclone copyto "$STAGE/SHA256SUMS" "$REMOTE/SHA256SUMS"
echo
echo "On the share now:"
rclone lsl "$REMOTE" --max-depth 1
echo
echo "Next: share the folder as a public read-only link in the Nextcloud web interface"
echo "(Share > Share link), and put that link in README.md as NEXTCLOUD_SHARE."
