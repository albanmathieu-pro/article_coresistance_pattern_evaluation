#!/usr/bin/env bash
# =============================================================================
# IntegronFinder on the contigs of one genome that carry at least one ARG
# =============================================================================
# NEW script (2026-10-14). Plan: all_refseq/output/integrons/TODO_integrons.md.
# Reads only: fasta/contigs_<g>.fa, gen_env/flank100/<g>_flank100.tsv.gz,
# topology/<g>_contig_topology.tsv. Writes only under <out_root>/<g>/ and a
# temporary folder under snakemake/tmp (removed at the end).
#
# Usage: integron_one_genome.sh <genome> <out_root> <mode: default|localmax> [cpu]
#   run from snakemake/, with the conda env integron_finder active.
# =============================================================================
set -euo pipefail
g=$1; out_root=$2; mode=$3; cpu=${4:-1}
O=all_refseq/output
out="$out_root/$g"
[[ -s "$out/DONE" ]] && exit 0
mkdir -p "$out" tmp/integrons
work=$(mktemp -d "tmp/integrons/${g}.XXXXXX")
trap 'rm -rf "$work"' EXIT

# Contigs with >= 1 ARG gene call (is_ARG = TRUE, column 3; contig = column 8)
zcat "$O/gen_env/flank100/${g}_flank100.tsv.gz" | awk -F'\t' 'NR > 1 && $3 == "TRUE" {print $8}' | sort -u > "$work/contigs.txt"
n=$(wc -l < "$work/contigs.txt")
if [[ $n -eq 0 ]]; then echo -e "genome\tn_arg_contigs\tstatus\n$g\t0\tno ARG contig" > "$out/DONE"; exit 0; fi

awk 'NR == FNR {keep[$1] = 1; next} /^>/ {name = substr($1, 2); p = (name in keep)} p' \
  "$work/contigs.txt" "$O/fasta/contigs_${g}.fa" > "$work/${g}.fa"
# Topology per contig (closed = circular, otherwise linear)
awk -F'\t' 'NR == FNR {keep[$1] = 1; next} FNR > 1 && ($2 in keep) {print $2, ($4 == "TRUE" ? "circ" : "lin")}' \
  "$work/contigs.txt" "$O/topology/${g}_contig_topology.tsv" > "$work/topology.txt"

opts=(--cpu "$cpu" --topology-file "$work/topology.txt" --outdir "$work/res")
[[ "$mode" == "localmax" ]] && opts+=(--local-max)
start=$(date +%s)
integron_finder "${opts[@]}" "$work/${g}.fa" > "$work/log.txt" 2>&1
secs=$(( $(date +%s) - start ))

res=$(find "$work/res" -maxdepth 1 -type d -name "Results_Integron_Finder_*" | head -1)
cp "$res"/*.integrons "$res"/*.summary "$out/"
cp "$work/log.txt" "$out/integron_finder.log"
echo -e "genome\tn_arg_contigs\tseconds\tmode\n$g\t$n\t$secs\t$mode" > "$out/DONE"
