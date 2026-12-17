#!/usr/bin/env Rscript
# =============================================================================
# ARG - RANDOM GENE DISTANCES (null model for the ARG-MRG distances)
# =============================================================================
# NEW script (2026-12-07). Nothing existing is modified.
#
# QUESTION (Emilie, 2026-12-07)
#   Are MRGs closer to an ARG than an ordinary gene of the same contig? For each
#   ARG-MRG couple, N genes (default 50) are drawn at random on the contig of the
#   couple and their distance to the ARG is measured exactly as the ARG-MRG
#   distance is. The comparison with the ARG-MRG distance is done by
#   blast_glmm_median_species_random_genes_single_substrate_60k.R.
#
# WHAT IT DOES, GENOME BY GENOME
#   1. Couples = rows of {distance_dir}/{genome}/{genome}_ARG-MRG_distances.csv,
#      or only the couples of --pairs (PAIRS_classified.csv.gz) when it is given.
#   2. Candidate genes = every gene call of the contig (gene_calls.txt of anvi'o),
#      minus the ARG and the MRG of the couple (and, with --exclude_hits, minus every
#      ARG, MRG and SCG found on the genome).
#   3. Draw N candidates without replacement, independently for each couple (a contig
#      with fewer than N candidates gives all of them; n_random says how many).
#   4. Distance ARG -> random gene and random gene -> ARG: the formulas of
#      TEST_distance_calculator.R (end of gene 1 to start of gene 2, wrap past the
#      origin, 0 if the genes overlap).
#   5. Collapse of the two directions: the rule of blast_analysis_debunk_60k.R,
#      i.e. the one that gave Raw_Distance of INPUT_distances_all.csv.
#        closed replicon : shorter of the two arcs
#        linear contig   : the direct gap (the direction that does not wrap)
#      Column Distance is that value; it is the one to compare with the ARG-MRG distance.
#
# SELF-CHECKS (a genome that fails is reported and skipped; the job exits 1 at the end)
#   - the ARG -> MRG distance recomputed from the gene calls is identical to the one in
#     the ARG-MRG distance file (coordinates, contig length and formula all agree);
#   - with --pairs, the collapsed ARG-MRG distance is identical to ARG_MRG_distance of
#     PAIRS_classified.csv.gz, and every couple of --pairs is found in the distance file.
#
# OUTPUT  {output_dir}/{genome}/{genome}_ARG-RANDOM_distances.csv.gz   one row per ARG x couple x random gene
#   ARG_gene_id, ARG, ARG_start, ARG_stop        the ARG
#   MRG_gene_id, MRG                             the MRG of the couple (identifies the couple, not a distance partner)
#   RANDOM_gene_id, RANDOM_start, RANDOM_stop    the random gene
#   contig, contig_length, is_closed
#   ARG_MRG_distance                             collapsed distance of the couple itself
#   Distance                                     collapsed ARG - random gene distance
#   Distance_ARG_RANDOM, Distance_RANDOM_ARG     the two directions before the collapse
#   wrapped, overlapping                         of the direction kept in Distance
#   n_random                                     random genes drawn for this couple
#   {output_dir}/_status/status_task_{k}.tsv     one line per genome (status, couples, rows, min n_random)
#
# REPRODUCIBLE: the seed of a genome is --seed + a number derived from its id, so a genome gives
# the same genes whatever the task, the chunking or the order. Genomes already done are skipped
# (--overwrite to redo them).
#
# Usage (one array task = one slice of the genome list; see slurm_launch/random_gene_distances.sbatch):
#   Rscript random_gene_distances_60k.R \
#     --genomes genomes.txt --distance_dir .../all_refseq/output/distance \
#     --anvio_dir .../all_refseq/output/anvio --output_dir .../all_refseq/output/distance_random \
#     --pairs .../both_single/PAIRS_classified.csv.gz --task_id 1 --n_tasks 40
# =============================================================================

suppressPackageStartupMessages({ library(optparse); library(data.table) })

opt <- parse_args(OptionParser(option_list = list(
  make_option("--genomes", type = "character", help = "Text file, one genome id (GCF_...) per line"),
  make_option("--distance_dir", type = "character", help = "Folder of {genome}/{genome}_ARG-MRG_distances.csv"),
  make_option("--anvio_dir", type = "character", help = "Folder of {genome}/{genome}_summary_AA/bin_by_bin/EVERYTHING/EVERYTHING-gene_calls.txt"),
  make_option("--output_dir", type = "character", help = "Output folder"),
  make_option("--pairs", type = "character", default = NULL,
              help = "PAIRS_classified.csv.gz: only its couples are processed [default: every couple of the distance files]"),
  make_option("--n_random", type = "integer", default = 50L, help = "Random genes per couple [default %default]"),
  make_option("--seed", type = "integer", default = 20261207L, help = "Base seed [default %default]"),
  make_option("--exclude_hits", action = "store_true", default = FALSE,
              help = "Also leave out every ARG, MRG and SCG of the genome from the candidate genes (default: only the ARG and the MRG of the couple)"),
  make_option("--task_id", type = "integer", default = NA_integer_, help = "Slice of the genome list [default SLURM_ARRAY_TASK_ID, else 1]"),
  make_option("--n_tasks", type = "integer", default = NA_integer_, help = "Number of slices [default SLURM_ARRAY_TASK_COUNT, else 1]"),
  make_option("--overwrite", action = "store_true", default = FALSE, help = "Redo genomes whose output already exists")
)))
for (req in c("genomes", "distance_dir", "anvio_dir", "output_dir")) {
  if (is.null(opt[[req]])) stop("--", req, " is required", call. = FALSE)
}
env_int <- function(v) suppressWarnings(as.integer(Sys.getenv(v)))
task_id <- if (!is.na(opt$task_id)) opt$task_id else if (!is.na(env_int("SLURM_ARRAY_TASK_ID"))) env_int("SLURM_ARRAY_TASK_ID") else 1L
n_tasks <- if (!is.na(opt$n_tasks)) opt$n_tasks else if (!is.na(env_int("SLURM_ARRAY_TASK_COUNT"))) env_int("SLURM_ARRAY_TASK_COUNT") else 1L
if (n_tasks < 1L || task_id < 1L || task_id > n_tasks) stop("task_id must be in 1..n_tasks", call. = FALSE)
if (opt$n_random < 1L) stop("--n_random must be >= 1", call. = FALSE)
setDTthreads(1L)

say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

genomes <- unique(trimws(readLines(opt$genomes, warn = FALSE)))
genomes <- genomes[genomes != ""]
# Stride through the list (not contiguous blocks) so a slow region is spread over all tasks.
mine <- genomes[(seq_along(genomes) - 1L) %% n_tasks == task_id - 1L]
say("Task ", task_id, "/", n_tasks, ": ", length(mine), " genomes of ", length(genomes))

pairs <- NULL
if (!is.null(opt$pairs)) {
  say("Reading couples from ", opt$pairs)
  pairs <- fread(cmd = paste("zcat", shQuote(opt$pairs)),
                 select = c("Genome", "ARG_gene_id", "Target_gene_id", "ARG_MRG_distance"), showProgress = FALSE)
  pairs <- pairs[Genome %in% mine]
  setnames(pairs, c("Target_gene_id", "ARG_MRG_distance"), c("MRG_gene_id", "Distance_pairs"))
  say("  couples in this slice: ", format(nrow(pairs), big.mark = ","))
}

# Directional distance from the end of gene 1 to the start of gene 2, going forward and wrapping past the
# origin when gene 2 lies upstream; 0 for overlapping genes (TEST_distance_calculator.R).
dir_dist <- function(s1, e1, s2, e2, len) {
  ov <- s1 <= e2 & s2 <= e1
  wr <- !ov & e1 >= s2
  list(d = as.numeric(fifelse(ov, 0, fifelse(wr, len - e1 + s2, s2 - e1))), wrapped = wr, overlapping = ov)
}

# Both directions and the collapse of blast_analysis_debunk_60k.R: order by (wrapped on a linear contig, distance),
# keep the first. Closed contig -> shorter arc; linear contig -> the direct gap.
pair_distances <- function(s1, e1, s2, e2, len, closed) {
  f <- dir_dist(s1, e1, s2, e2, len)
  r <- dir_dist(s2, e2, s1, e1, len)
  fic_f <- f$wrapped & !closed
  fic_r <- r$wrapped & !closed
  use_f <- fic_f < fic_r | (fic_f == fic_r & f$d <= r$d)
  list(Distance = fifelse(use_f, f$d, r$d), Distance_fwd = f$d, Distance_rev = r$d,
       wrapped = fifelse(use_f, f$wrapped, r$wrapped), overlapping = f$overlapping)
}

one_genome <- function(g) {
  set.seed((opt$seed + sum(as.integer(charToRaw(g)) * seq_along(charToRaw(g)))) %% .Machine$integer.max)

  fa <- file.path(opt$distance_dir, g, paste0(g, "_ARG-MRG_distances.csv"))
  gc_f <- file.path(opt$anvio_dir, g, paste0(g, "_summary_AA"), "bin_by_bin", "EVERYTHING", "EVERYTHING-gene_calls.txt")
  for (f in c(fa, gc_f)) if (!file.exists(f) || file.size(f) == 0) stop("missing or empty: ", f)

  cp <- fread(fa, select = c("ARG_gene_id", "ARG", "ARG_start", "ARG_stop", "MRG_gene_id", "MRG", "MRG_start", "MRG_stop",
                             "contig", "contig_length", "is_closed", "Distance"), showProgress = FALSE)
  if (nrow(cp) == 0) stop("no ARG-MRG couple in ", fa)
  if (anyDuplicated(cp, by = c("ARG_gene_id", "MRG_gene_id"))) stop("repeated ARG / MRG gene pair in ", fa)
  if (!is.null(pairs)) {
    pg <- pairs[Genome == g]
    cp <- merge(cp, pg[, .(ARG_gene_id, MRG_gene_id, Distance_pairs)], by = c("ARG_gene_id", "MRG_gene_id"))
    if (nrow(cp) != nrow(pg)) stop(nrow(pg) - nrow(cp), " couple(s) of --pairs not found in ", fa)
  }

  genes <- fread(gc_f, select = c("gene_callers_id", "contig", "start", "stop"), showProgress = FALSE)
  setnames(genes, "gene_callers_id", "gene_id")
  if (anyDuplicated(genes$gene_id)) stop("repeated gene_callers_id in ", gc_f)

  # Coordinates of the couple come from the gene calls; the distance file must agree with them.
  cp <- merge(cp, genes[, .(gene_id, a_start = start, a_stop = stop, a_contig = contig)],
              by.x = "ARG_gene_id", by.y = "gene_id", sort = FALSE)
  cp <- merge(cp, genes[, .(gene_id, m_start = start, m_stop = stop, m_contig = contig)],
              by.x = "MRG_gene_id", by.y = "gene_id", sort = FALSE)
  if (cp[a_contig != contig | m_contig != contig, .N] > 0) stop("gene calls and distance file disagree on the contig of a gene")
  pd <- pair_distances(cp$a_start, cp$a_stop, cp$m_start, cp$m_stop, cp$contig_length, cp$is_closed)
  chk <- dir_dist(cp$a_start, cp$a_stop, cp$m_start, cp$m_stop, cp$contig_length)$d
  if (any(chk != cp$Distance)) stop("ARG -> MRG distance recomputed from the gene calls differs from the distance file (", sum(chk != cp$Distance), " couples)")
  if (!is.null(pairs) && any(pd$Distance != cp$Distance_pairs)) {
    stop("collapsed ARG-MRG distance differs from ARG_MRG_distance of --pairs (", sum(pd$Distance != cp$Distance_pairs), " couples)")
  }
  cp[, ARG_MRG_distance := pd$Distance]
  setorder(cp, contig, ARG_gene_id, MRG_gene_id)

  hit_ids <- integer(0)
  if (opt$exclude_hits) {
    fs <- file.path(opt$distance_dir, g, paste0(g, "_ARG-SCG_distances.csv"))
    scg_ids <- if (file.exists(fs) && file.size(fs) > 0) fread(fs, select = "SCG_gene_id", showProgress = FALSE)$SCG_gene_id else integer(0)
    # every ARG and MRG of the genome, not only those of the couples of this run
    all_cp <- fread(fa, select = c("ARG_gene_id", "MRG_gene_id"), showProgress = FALSE)
    hit_ids <- unique(c(all_cp$ARG_gene_id, all_cp$MRG_gene_id, scg_ids))
  }

  out <- vector("list", uniqueN(cp$contig))
  k <- opt$n_random
  oi <- 0L
  for (cc in unique(cp$contig)) {
    cps <- cp[contig == cc]
    gs <- genes[contig == cc]
    cand <- if (length(hit_ids)) which(!gs$gene_id %in% hit_ids) else seq_len(nrow(gs))
    a_ix <- match(cps$ARG_gene_id, gs$gene_id)
    m_ix <- match(cps$MRG_gene_id, gs$gene_id)
    sel <- vector("list", nrow(cps))
    for (i in seq_len(nrow(cps))) {
      if (length(cand) >= k + 2L) {
        # k + 2 draws, then the ARG and the MRG removed: the first k left are a uniform k-subset of cand minus {ARG, MRG}
        s <- cand[sample.int(length(cand), k + 2L)]
        sel[[i]] <- head(s[s != a_ix[i] & s != m_ix[i]], k)
      } else {
        s <- cand[cand != a_ix[i] & cand != m_ix[i]]
        sel[[i]] <- if (length(s) > k) s[sample.int(length(s), k)] else s
      }
    }
    n_r <- lengths(sel)
    row_i <- rep(seq_len(nrow(cps)), n_r)
    r_ix <- unlist(sel, use.names = FALSE)
    d <- cps[row_i]
    d[, `:=`(RANDOM_gene_id = gs$gene_id[r_ix], RANDOM_start = gs$start[r_ix], RANDOM_stop = gs$stop[r_ix],
             n_random = n_r[row_i])]
    rd <- pair_distances(d$ARG_start, d$ARG_stop, d$RANDOM_start, d$RANDOM_stop, d$contig_length, d$is_closed)
    d[, `:=`(Distance = rd$Distance, Distance_ARG_RANDOM = rd$Distance_fwd, Distance_RANDOM_ARG = rd$Distance_rev,
             wrapped = rd$wrapped, overlapping = rd$overlapping)]
    oi <- oi + 1L
    out[[oi]] <- d[, .(ARG_gene_id, ARG, ARG_start, ARG_stop, MRG_gene_id, MRG, RANDOM_gene_id, RANDOM_start, RANDOM_stop,
                       contig, contig_length, is_closed, ARG_MRG_distance, Distance, Distance_ARG_RANDOM,
                       Distance_RANDOM_ARG, wrapped, overlapping, n_random)]
  }
  res <- rbindlist(out[seq_len(oi)])
  if (res[ARG_gene_id == RANDOM_gene_id | MRG_gene_id == RANDOM_gene_id, .N] > 0) stop("the ARG or the MRG of a couple was drawn as a random gene")
  if (anyDuplicated(res, by = c("ARG_gene_id", "MRG_gene_id", "RANDOM_gene_id"))) stop("a random gene was drawn twice for the same couple")

  od <- file.path(opt$output_dir, g)
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
  fo <- file.path(od, paste0(g, "_ARG-RANDOM_distances.csv.gz"))
  tmp <- paste0(fo, ".part")
  fwrite(res, tmp, compress = "gzip", showProgress = FALSE)
  if (!file.rename(tmp, fo)) stop("could not rename ", tmp)
  list(couples = nrow(cp), rows = nrow(res), min_n_random = min(res$n_random))
}

status_dir <- file.path(opt$output_dir, "_status")
dir.create(status_dir, recursive = TRUE, showWarnings = FALSE)
status <- vector("list", length(mine))
t0 <- Sys.time()
for (j in seq_along(mine)) {
  g <- mine[j]
  fo <- file.path(opt$output_dir, g, paste0(g, "_ARG-RANDOM_distances.csv.gz"))
  if (!opt$overwrite && file.exists(fo) && file.size(fo) > 0) {
    status[[j]] <- data.table(genome = g, status = "skipped_exists", couples = NA_integer_, rows = NA_integer_, min_n_random = NA_integer_, message = "")
  } else {
    r <- tryCatch(one_genome(g), error = function(e) conditionMessage(e))
    status[[j]] <- if (is.list(r)) data.table(genome = g, status = "ok", couples = r$couples, rows = r$rows, min_n_random = r$min_n_random, message = "")
                   else data.table(genome = g, status = "FAILED", couples = NA_integer_, rows = NA_integer_, min_n_random = NA_integer_, message = r)
    if (!is.list(r)) say("FAILED ", g, ": ", r)
  }
  if (j %% 200L == 0L || j == length(mine)) {
    say(j, "/", length(mine), " genomes, ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  }
}
status <- rbindlist(status)
fwrite(status, file.path(status_dir, paste0("status_task_", task_id, ".tsv")), sep = "\t")
say("ok: ", status[status == "ok", .N], "; skipped (exists): ", status[status == "skipped_exists", .N],
    "; FAILED: ", status[status == "FAILED", .N])
if (status[status == "FAILED", .N] > 0) quit(save = "no", status = 1L)
