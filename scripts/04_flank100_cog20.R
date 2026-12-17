#!/usr/bin/env Rscript
# COG20 annotations of the 100 genes on each side of every ARG copy of the single-substrate ARG-MRG pairs
# (Emilie, 14 Dec 2026). Plan: all_refseq/output/gen_env/flank100_single_substrate_20261214/TODO_flank100_single_substrate.md
#
# Per genome of the slice:
#   1. ARG copies = distinct (Genome, ARG_gene_id) of PAIRS_classified.csv.gz (both_single; 76,676 copies)
#   2. their rows of the existing gen_env/flank100/<G>_flank100.tsv.gz (ARG + upstream/downstream 1..100,
#      same contig, as built by gen_env_one_genome.sh), kept exactly as they are
#   3. + COG20 category (and pathway) of each gene from gen_env/functions/<G>_functions_raw.txt
#   4. + MRG_of_this_ARG = names of the MRGs paired with THIS ARG copy when the gene is one of them
# No filter, no threshold, no random step. A copy missing from the flank file is reported, not dropped silently.
# Writes one chunk per task (no header); the final file = header + all chunks (see the sbatch).
suppressPackageStartupMessages({ library(data.table); library(optparse) })

opt <- parse_args(OptionParser(option_list = list(
  make_option("--pairs", type = "character"),
  make_option("--genomes", type = "character"),
  make_option("--flank_dir", type = "character"),
  make_option("--functions_dir", type = "character"),
  make_option("--output_dir", type = "character"),
  make_option("--task", type = "integer", default = 1L),
  make_option("--n_tasks", type = "integer", default = 1L))))
for (req in c("pairs", "genomes", "flank_dir", "functions_dir", "output_dir"))
  if (is.null(opt[[req]])) stop("--", req, " is required", call. = FALSE)

COLS <- c("Genome", "ARG_gene_id", "ARG_name", "contig", "gene_callers_id", "neighbor_label", "Position",
          "start", "stop", "is_ARG", "MRG_of_this_ARG",
          "COG20_function_accession", "COG20_function", "COG20_category_accession", "COG20_category",
          "COG20_pathway_accession", "COG20_pathway")

all_g <- readLines(opt$genomes)
mine <- all_g[seq_along(all_g) %% opt$n_tasks == (opt$task %% opt$n_tasks)]
cdir <- file.path(opt$output_dir, "chunks"); sdir <- file.path(opt$output_dir, "_status")
dir.create(cdir, recursive = TRUE, showWarnings = FALSE); dir.create(sdir, showWarnings = FALSE)
if (opt$task == 1L) writeLines(paste(COLS, collapse = "\t"), file.path(opt$output_dir, "HEADER.tsv"))
cat("genomes in this task:", length(mine), "\n")

pairs <- fread(cmd = paste("zcat", shQuote(opt$pairs)),
               select = c("Genome", "ARG_gene_id", "Target_Label", "Target_gene_id"), showProgress = FALSE)
pairs <- pairs[Genome %chin% mine]
setkey(pairs, Genome)

one_genome <- function(g) {
  p <- pairs[.(g), nomatch = 0L]
  if (nrow(p) == 0) stop("no pairs in PAIRS_classified")
  ff <- file.path(opt$flank_dir, paste0(g, "_flank100.tsv.gz"))
  fn_f <- file.path(opt$functions_dir, paste0(g, "_functions_raw.txt"))
  if (!file.exists(ff)) stop("missing flank file ", ff)
  if (!file.exists(fn_f)) stop("missing functions file ", fn_f)
  fl <- fread(cmd = paste("zcat", shQuote(ff)), sep = "\t", quote = "", colClasses = "character", showProgress = FALSE)
  fl[, `:=`(ARG_id = as.integer(ARG_id), gene_callers_id = as.integer(gene_callers_id))]
  copies <- unique(p$ARG_gene_id)
  miss <- setdiff(copies, fl$ARG_id)
  if (length(miss)) stop("ARG copies absent from the flank file: ", paste(miss, collapse = ","))
  fl <- fl[ARG_id %in% copies]
  setnames(fl, c("ARG_id", "ARG_name", "accession", "function"), c("ARG_gene_id", "ARG_name_row", "COG20_function_accession", "COG20_function"))
  # ARG name on every row of its copy (the flank file writes it on the ARG row only)
  fl[fl[is_ARG == "TRUE"], ARG_name := i.ARG_name_row, on = "ARG_gene_id"]
  fl[, Position := 0L]
  fl[is_ARG != "TRUE", Position := as.integer(sub("^(upstream|downstream)_", "", neighbor_label)) *
                                   fifelse(startsWith(neighbor_label, "upstream_"), -1L, 1L)]
  if (anyNA(fl$Position)) stop("unexpected neighbor_label")

  fn <- fread(fn_f, sep = "\t", quote = "", colClasses = "character", showProgress = FALSE)
  fn[, gene_callers_id := as.integer(gene_callers_id)]
  for (s in list(c("COG20_CATEGORY", "COG20_category_accession", "COG20_category"),
                 c("COG20_PATHWAY", "COG20_pathway_accession", "COG20_pathway"))) {
    x <- fn[source == s[1], .(gene_callers_id, accession, `function`)]
    if (anyDuplicated(x$gene_callers_id)) stop("duplicated ", s[1], " rows")
    setnames(x, c("accession", "function"), s[2:3])
    fl <- merge(fl, x, by = "gene_callers_id", all.x = TRUE, sort = FALSE)
  }
  mrg <- p[, .(MRG_of_this_ARG = paste(sort(unique(Target_Label)), collapse = ";")),
           by = .(ARG_gene_id, gene_callers_id = Target_gene_id)]
  fl <- merge(fl, mrg, by = c("ARG_gene_id", "gene_callers_id"), all.x = TRUE, sort = FALSE)
  n_mrg_missing <- nrow(mrg) - fl[!is.na(MRG_of_this_ARG), .N]   # MRG more than 100 genes away from its ARG
  fl[, Genome := g]
  setorder(fl, ARG_gene_id, Position)
  list(rows = fl[, ..COLS], copies = length(copies), n_rows = nrow(fl), mrg_beyond_100 = n_mrg_missing)
}

res <- list(); st <- list()
for (g in mine) {
  r <- tryCatch(one_genome(g), error = function(e) conditionMessage(e))
  if (is.character(r)) { st[[g]] <- data.table(Genome = g, status = paste("FAILED:", r)); next }
  res[[g]] <- r$rows
  st[[g]] <- data.table(Genome = g, status = "OK", copies = r$copies, rows = r$n_rows, MRG_genes_beyond_100 = r$mrg_beyond_100)
}
out <- file.path(cdir, sprintf("chunk_%03d.tsv.gz", opt$task))
fwrite(rbindlist(res), paste0(out, ".part"), sep = "\t", na = "", col.names = FALSE, compress = "gzip")
file.rename(paste0(out, ".part"), out)
st <- rbindlist(st, fill = TRUE)
fwrite(st, file.path(sdir, sprintf("task_%03d.tsv", opt$task)), sep = "\t", na = "")
print(st[, .N, by = .(status = sub(":.*", "", status))])
if (any(startsWith(st$status, "FAILED"))) quit(status = 1)
