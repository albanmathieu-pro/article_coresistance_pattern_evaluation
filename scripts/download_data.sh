#!/usr/bin/env bash
# Download the data files of the study from the Nextcloud share.
#
#   export NEXTCLOUD_SHARE=https://<server>/s/<token>
#   ./scripts/download_data.sh            # everything
#   ./scripts/download_data.sh models     # one tier
#
# Tiers:  figures   nothing to download, the tables are in figures_data/
#         models    the ranks and the couples, enough to refit every model  (~60 MB)
#         ranks     the gene coordinates and the distances, to recompute the ranks  (~1.7 GB)
#         cog       the COG neighbourhood table  (~560 MB)
#         integrons the integron tables  (~7 MB)
#         all       everything above  (~2.3 GB)
#
# rclone (https://rclone.org) is used when it is installed: it resumes, retries and checks sizes.
# Without it the script falls back to curl. Set USE_CURL=1 to force curl.
# If the share is password protected, set NEXTCLOUD_PASSWORD as well.
# Every file is then checked against SHA256SUMS from the share.
set -euo pipefail

TIER="${1:-all}"
: "${NEXTCLOUD_SHARE:?set NEXTCLOUD_SHARE to the share URL, for example https://nextcloud.example.org/s/abcd1234}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="$HERE/data"
mkdir -p "$DATA"

case "$TIER" in
  models)    FILES=(contig_reference.tar.gz PAIRS_classified_random.csv.gz GENOME_species_ncbi_gtdb.csv.gz) ;;
  ranks)     FILES=(gene_coords.tar.gz distances.tar.gz genomes.txt PAIRS_classified_random.csv.gz) ;;
  cog)       FILES=(FLANK100_single_substrate_COG20.tsv.gz) ;;
  integrons) FILES=(integron_tables.tar.gz) ;;
  all)       FILES=(contig_reference.tar.gz PAIRS_classified_random.csv.gz GENOME_species_ncbi_gtdb.csv.gz
                    genomes.txt gene_coords.tar.gz distances.tar.gz
                    FLANK100_single_substrate_COG20.tsv.gz integron_tables.tar.gz) ;;
  figures)   echo "Nothing to download: the figure tables are in figures_data/."; exit 0 ;;
  *) echo "unknown tier: $TIER (models | ranks | cog | integrons | figures | all)" >&2; exit 1 ;;
esac

SHARE="${NEXTCLOUD_SHARE%/}"
TOKEN="${SHARE##*/}"
HOST="${SHARE%/s/*}"
DAV="$HOST/public.php/webdav"      # Nextcloud's public-share WebDAV endpoint; the user is the token

if [[ -z "${USE_CURL:-}" ]] && command -v rclone >/dev/null; then
  RC=(rclone --config /dev/null --webdav-url "$DAV" --webdav-vendor nextcloud --webdav-user "$TOKEN"
      --retries 5 --low-level-retries 20)
  [[ -n "${NEXTCLOUD_PASSWORD:-}" ]] && RC+=(--webdav-pass "$(rclone obscure "$NEXTCLOUD_PASSWORD")")
  fetch() { echo "[get ] $1 (rclone)"; "${RC[@]}" copyto ":webdav:$1" "$DATA/$1" --progress; }
else
  fetch() {
    local name="$1" out="$DATA/$1"
    if [[ -s "$out" ]]; then echo "[have] $name"; return; fi
    echo "[get ] $name (curl)"
    if [[ -n "${NEXTCLOUD_PASSWORD:-}" ]]; then
      curl -fL --retry 5 --progress-bar -u "$TOKEN:$NEXTCLOUD_PASSWORD" "$DAV/$name" -o "$out.part"
    else
      curl -fL --retry 5 --progress-bar "$SHARE/download?path=%2F&files=$name" -o "$out.part"
    fi
    mv -f "$out.part" "$out"
  }
fi

rm -f "$DATA/SHA256SUMS"; fetch SHA256SUMS
for f in "${FILES[@]}"; do fetch "$f"; done

echo
echo "Checking the files against SHA256SUMS"
( cd "$DATA" && grep -F -f <(printf '  %s\n' "${FILES[@]}") SHA256SUMS | sha256sum -c - )

echo
echo "Unpacking the archives"
cd "$DATA"
for a in contig_reference.tar.gz gene_coords.tar.gz distances.tar.gz integron_tables.tar.gz; do
  [[ -s "$a" ]] && { echo "[tar ] $a"; tar -xzf "$a"; }
done
[[ -s GENOME_species_ncbi_gtdb.csv.gz ]] && gunzip -kf GENOME_species_ncbi_gtdb.csv.gz
echo "Done. Contents of data/:"
ls -1 "$DATA"
