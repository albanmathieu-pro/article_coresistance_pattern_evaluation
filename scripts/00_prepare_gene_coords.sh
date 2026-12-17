#!/usr/bin/env bash
# Build data/gene_coords/ from a full anvi'o export.
#
# Only four columns of each EVERYTHING-gene_calls.txt are ever read by step 1:
# gene_callers_id, contig, start, stop. The full export also carries the DNA and amino-acid
# sequences, which take it from ~45 kB to ~5.8 MB per genome: 214 GB over the whole set
# against 1.6 GB for the four columns. gene_coords.tar.gz on the share holds the slim form,
# in the same folder layout, so step 1 runs on it unchanged.
#
# Run this only if you start from a full anvi'o export of your own.
#
#   ./scripts/00_prepare_gene_coords.sh <anvio_dir> <out_dir>
set -euo pipefail
SRC="${1:?usage: $0 <anvio_dir> <out_dir>}"
OUT="${2:?usage: $0 <anvio_dir> <out_dir>}"

for d in "$SRC"/GC[FA]_*; do
  g="$(basename "$d")"
  in="$d/${g}_summary_AA/bin_by_bin/EVERYTHING/EVERYTHING-gene_calls.txt"
  [[ -s "$in" ]] || { echo "skip $g"; continue; }
  dst="$OUT/$g/${g}_summary_AA/bin_by_bin/EVERYTHING"
  mkdir -p "$dst"
  cut -f1-4 "$in" > "$dst/EVERYTHING-gene_calls.txt"
done
echo "done: $(ls "$OUT" | wc -l) genomes in $OUT"
