# Files to put on the Nextcloud share

Eight files, about 2.3 GB in all. Put them at the **top level** of one shared folder: the download
script fetches them by name. Nothing here is a database that can be downloaded from its own source;
these are the intermediate tables of this study.

| file | size | what it holds | needed for |
|---|---|---|---|
| `contig_reference.tar.gz` | 30 MB | the rank of every MRG among the genes of its contig, one file per genome | step 2, models |
| `PAIRS_classified_random.csv.gz` | 26 MB | the 819,477 ARG–MRG couples with their classes and distance | every step |
| `GENOME_species_ncbi_gtdb.csv.gz` | 0.7 MB | species of each genome, NCBI name and GTDB rescue | step 2 |
| `genomes.txt` | 0.6 MB | the 36,693 genome ids, one per line | steps 1 and 4 |
| `gene_coords.tar.gz` | ~1.6 GB | gene id, contig, start, stop for every gene of every genome | step 1 |
| `distances.tar.gz` | 37 MB | the ARG–MRG distance file of each genome | step 1 |
| `FLANK100_single_substrate_COG20.tsv.gz` | 559 MB | the ±100 genes around each ARG copy with their COG20 annotation | step 5 |
| `integron_tables.tar.gz` | 1.4 MB | integrons found, and their overlap with the ARG gene calls | step 3 |

## How the share is built

`scripts/upload_nextcloud.sh` builds each file from the pipeline output and sends it with
[rclone](https://rclone.org) to a Nextcloud remote, then writes `SHA256SUMS` next to the files.
It needs an rclone remote of type `webdav`, vendor `nextcloud` (`rclone config`), and about
2.3 GB of local room for the file being built.

    export REMOTE=nextcloud:data_sharing/article_coresistance_pattern_evaluation   # the default
    export AR=/mnt/projects_tn03/these_emilie/snakemake/all_refseq/output          # the default
    export STAGE=/somewhere/with/room/nextcloud_upload
    ./scripts/upload_nextcloud.sh                          # all eight files
    ./scripts/upload_nextcloud.sh genomes.txt              # or some of them

`rclone copyto` compares size and checksum with what is already on the share, so a rerun only sends
what is missing or incomplete. `gene_coords.tar.gz` is the slow one: it reads the full anvi'o
export of the 36,693 genomes (about 175 GB) once; run it as a batch job if your login nodes limit long processes.

What each file is made of, as the script does it (`$AR` is the pipeline output folder):

| file | built by |
|---|---|
| `contig_reference.tar.gz` | `tar -czf … -C $AR --transform 's,^distance_contig_reference,contig_reference,' distance_contig_reference` |
| `PAIRS_classified_random.csv.gz` | copy of `$AR/blast_distance_analysis/glmm_median_random_genes_couple_species_ncbi_gtdb_single_substrate_20261207/PAIRS_classified_random.csv.gz` |
| `GENOME_species_ncbi_gtdb.csv.gz` | `gzip -c $AR/blast_distance_analysis/species_ncbi_gtdb_20261207/GENOME_species_ncbi_gtdb.csv` |
| `genomes.txt` | first column of the couples, unique: `zcat PAIRS… \| tail -n +2 \| cut -d, -f1 \| sort -u` |
| `gene_coords.tar.gz` | `scripts/00_prepare_gene_coords.sh $AR/anvio gene_coords genomes.txt` (the study's genomes only), then `tar -czf` of that folder. The full export is 5.8 MB a genome and more than 99 % of it is sequence; the four columns step 1 reads (gene id, contig, start, stop) come to 43 kB a genome, in the same folder layout, so step 1 runs on it unchanged |
| `distances.tar.gz` | `distance/<genome>/<genome>_ARG-MRG_distances.csv` for each genome of `genomes.txt`, the only file step 1 reads |
| `FLANK100_single_substrate_COG20.tsv.gz` | copy of `$AR/gen_env/flank100_single_substrate_20261214/FLANK100_single_substrate_COG20.tsv.gz` |
| `integron_tables.tar.gz` | `tar -czf … -C $AR/integrons single_substrate_arg_overlap_20261116` |

## After uploading

The folder is shared as a public, read-only link, https://adcloud.compbio.ulaval.ca/s/PN38Bfc4qweNkad,
which is the default in `download_data.sh`. Readers run:

    ./scripts/download_data.sh models     # reads https://adcloud.compbio.ulaval.ca/s/PN38Bfc4qweNkad

`download_data.sh` uses rclone on the share's public WebDAV endpoint, with no rclone configuration;
it reads `NEXTCLOUD_PASSWORD` if the link is password protected. It checks every
file against `SHA256SUMS` before unpacking.

## What stays off the share

The RefSeq assemblies, the anvi'o contigs databases (about 30 MB a genome), the per-genome flank
folders and the COG, CARD and BacMet databases. All of them are either public at their own source or
reproducible from the upstream scripts in `scripts/upstream/`, and their versions are in the methods.
