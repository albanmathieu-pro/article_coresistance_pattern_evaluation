# Genomic proximity of antibiotic-resistance and metal-resistance genes

Code and data for *<paper title>*, <authors>, <year>. <DOI or preprint link>

The study asks whether a metal- or biocide-resistance gene (MRG, BacMet) sits closer to an
antibiotic-resistance gene (ARG, CARD) than an ordinary gene of the same contig does. Each ARG–MRG
couple is scored by the **rank of the MRG among all genes of its contig**, which makes the null
hypothesis exact and free of any distance cut-off, and the ranks are then modelled with binomial
mixed models nested by species, genome and ARG copy.

The set is 819,477 couples, 76,427 ARG copies, 36,693 RefSeq genomes, 311 species.

## Contents

    scripts/        the analysis, in the order it runs
    scripts/upstream/   the annotation steps that produced the inputs (for reference)
    scripts/figures/    the figures and the report
    validation/     a synthetic test set with known answers, and its checks
    figures_data/   the result tables the figures are drawn from (6 MB, shipped here)
    data/           empty; filled by scripts/download_data.sh
    results/        empty; filled by the runs

## Requirements

R 4.3.1 with data.table 1.18, glmmTMB 1.1.14 (TMB 1.9.21, Matrix 1.6) and optparse 1.8.
Python 3.11 with pandas 3.1, NumPy 2.4, SciPy 1.17 and matplotlib 3.11.

    conda env create -f environment.yml && conda activate arg-mrg-proximity

The steps over 36,834 genomes were run as Slurm array jobs; the `.sbatch` files next to each script
are the ones we used. They carry our cluster's paths at the top and need editing. Every step also
runs as a plain command line, given below, and the per-genome steps take about 0.5 s per genome on
one core.

## Data

Nothing large lives in this repository. The tables are on a Nextcloud share,
<https://adcloud.compbio.ulaval.ca/s/PN38Bfc4qweNkad>, which the download script reads by default:

    ./scripts/download_data.sh models      # ~57 MB, enough to refit every model
    ./scripts/download_data.sh all         # ~2.3 GB, everything

The script needs [rclone](https://rclone.org/install/) (no configuration: it reads the public
link), and checks every file against `SHA256SUMS` from the share.

`data/MANIFEST.tsv` lists the files; `NEXTCLOUD_FILES.md` says what each one holds and how it was
built (`scripts/upload_nextcloud.sh`). There are four places to start, each cheaper than the one before it:

| start from | needs | you can redo |
|---|---|---|
| `figures_data/` | nothing | every figure and the report |
| the ranks | `models` tier, ~57 MB | every model, parts 1 to 3 |
| gene coordinates | `ranks` tier, ~1.7 GB | the ranks, then the models |
| raw genomes | not hosted, see below | the annotation itself |

## Running the analysis

**1. Rank of each MRG among the genes of its contig.** For every couple, the distance from the ARG
to every gene of the contig, summarised as the exact median and the rank of the MRG. One output file
per genome.

    Rscript scripts/01_contig_reference_exact.R \
      --genomes      data/genomes.txt \
      --distance_dir data/distance \
      --anvio_dir    data/gene_coords \
      --pairs        data/PAIRS_classified_random.csv.gz \
      --output_dir   results/contig_reference

About five hours on one core for the whole set, ten minutes as a 40-task array. Rerunning it only
does the genomes that are missing. Skip this step by downloading the `models` tier, which holds its
output.

**2. The models, parts 1 to 3.** Global models at the four thresholds, then by ARG class and MRG
compound, then by gene pair.

    Rscript scripts/02_glmm_rank.R \
      --pairs          data/PAIRS_classified_random.csv.gz \
      --contig_ref_dir data/contig_reference \
      --species        data/GENOME_species_ncbi_gtdb.csv \
      --parts          1,2,3 \
      --output_dir     results/glmm_rank

Twenty-five minutes to read the per-genome files, then about twenty minutes of fitting. Writes
`P1_global.csv`, `P2_ARG_class.csv`, `P2_MRG_compound.csv`, `P2_mercury_vs_other.csv`,
`P3_gene_pairs.csv` and a `run.log` that records every count the paper quotes.

**3. Integrons.** Distance from each ARG and each MRG to the nearest integron of the same contig.

    Rscript scripts/03_integron_overlap.R \
      --pairs        data/PAIRS_classified_random.csv.gz \
      --integron_dir data/integrons \
      --flank_dir    <per-genome flank folder> \
      --output_dir   results/integrons

**4. COG neighbourhood table.** Collects the ±100 genes around every ARG copy with their COG20
annotation. Its output is the 559 MB table on the share, so download that rather than rebuild it
unless you have the per-genome annotation folders.

    Rscript scripts/04_flank100_cog20.R \
      --pairs         data/PAIRS_classified_random.csv.gz \
      --genomes       data/genomes.txt \
      --flank_dir     <per-genome flank folder> \
      --functions_dir <per-genome COG20 functions folder> \
      --output_dir    results/flank100

**5. Functional enrichment.** `scripts/cog_cmh.py` holds the statistic: the Mantel–Haenszel common
odds ratio with a continuity-corrected CMH test, stratified by species, and Benjamini–Hochberg
within each threshold, window and level. `validation/test_cog_cmh.py` checks it on fifteen synthetic
tables. The driver that turns the neighbourhood table into `P5_COG_A_close_vs_other_copies.csv` and
`P5_COG_C_near_vs_far.csv` is **not yet in this repository**; those two tables are in
`figures_data/` so the figures can be redrawn without it.

`figures_data/TableS8_pairs_closer_2pct.csv` holds the 148 gene pairs the paper reports as
significantly closer at the 2 % threshold, as Table S8 of the report lists them.

**6. Tn21 markers.** Tests whether the mercury genes that lie close to an ARG sit on a Tn21-like
element. Fetches GenBank AF071413 from NCBI, keeps TnpA, TnpR, TnpM, IntI1 and Urf2, collects the
proteins encoded within 10 kb of every mercury gene, searches them with DIAMOND and compares the
close set (ARG at most 50 kb away) with the far set (more than 500 kb) by a Mantel-Haenszel odds
ratio stratified by species, with a Robins-Breslow-Greenland interval and the CMH test of
`scripts/cog_cmh.py`. Needs `diamond` on the PATH and one `<genome>.gene_calls.txt` per
genome, with an `aa_sequence` column: the full anvi'o export, whose sequences are not on the share.

    python scripts/05_tn21_markers.py \
      --pairs      data/PAIRS_classified_random.csv.gz \
      --gene-calls data/gene_calls \
      --out        results/tn21

About fifteen minutes, nearly all of it reading the per-genome gene calls. Writes `markers.faa`,
`hits.tsv` and `mer_markers.csv`, one row per mercury gene with the best identity for each marker,
and prints the test, with Benjamini-Hochberg over the five markers the paper reports. Our table is
`figures_data/tn21_mer_markers.csv`, so the test replays without the search, in a few seconds:

    python scripts/05_tn21_markers.py --table figures_data/tn21_mer_markers.csv --out results/tn21

`figures_data/tn21_markers_summary.csv` holds the marker shares the graphical abstract draws.

## Validating the implementation

The checks run on synthetic data whose answers are known before the code sees them: nine hand-built
distance configurations, 4,000 couples with ranks drawn at chosen positions, fifteen contingency
tables for the enrichment statistic, and the models' own stability rule.

    sbatch validation/run_validation.sbatch        # five steps, about four minutes

Each checker exits non-zero on the first failure. `validation/README.md` lists what every check
covers and what it caught.

The four control analyses of the paper — permutation, alternative reference, exact null probability
with ties, thresholds in base pairs — are `validation/contig_reference_validation_60k.R` and
`validation/blast_glmm_validation_60k.R`.

## Figures and report

    python scripts/figures/make_figures.py --glmm-dir figures_data --out results/figures
    python scripts/figures/make_figures.py --glmm-dir figures_data --out results/figures --plain --format pdf
    python scripts/figures/make_graphical_abstract.py --out results/figures

`--plain` drops the takeaway titles, which is what the journal wants; `--format pdf` writes vector
files. `update_report_figures.py` puts a freshly drawn set back into the HTML report.

## What is not here

The RefSeq assemblies, the anvi'o contigs databases, and the CARD, BacMet and COG20 databases. They
are public and their versions are in the methods: CARD 3.3.0, BacMet 2.0 experimentally confirmed
set, COG20 (NCBI, 2020 release), GTDB release 232. Gene calls come from anvi'o 8.1 and the COG
annotation from `anvi-run-ncbi-cogs` with DIAMOND 2.1.8.162; `scripts/upstream/` holds those steps as
they were run.

## Licence and citation

<licence>. If you use this code, please cite <paper>.
