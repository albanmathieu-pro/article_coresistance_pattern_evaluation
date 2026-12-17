#!/usr/bin/env Rscript
# =============================================================================
# ARG - ALL GENES OF THE CONTIG: EXACT REFERENCE FOR THE ARG-MRG DISTANCES
# =============================================================================
# NEW script (2026-12-11). Nothing existing is modified. Companion of random_gene_distances_60k.R:
# same couples, same distance formulas, same collapse of the two directions, same self-checks;
# but instead of drawing 50 genes, EVERY gene of the contig is used. No random draw, no seed, no k.
#
# QUESTION
#   Is the MRG closer to the ARG than an ordinary gene of the same contig? For each couple:
#     - Ref_median : exact median of the distances ARG -> every reference gene of the contig;
#     - n_closer / n_tie / n_ref : how many reference genes are strictly closer to the ARG than the
#       MRG / at the same distance / in the reference. This is the rank of the MRG among the genes
#       of its contig: it allows the median test AND short-range tests (MRG among the closest 2, 5,
#       10 % of the genes of the contig).
#
# TWO REFERENCES, computed in the same pass (columns *_all and *_noARGMRG)
#   all       : every gene of the contig except the ARG and the MRG of the couple
#               (= the population the 50 genes of random_gene_distances_60k.R are drawn from).
#   noARGMRG  : same, minus every ARG and every MRG of the genome (all couples of the ARG-MRG
#               distance file, not only those of --pairs). SCGs are KEPT (ordinary genes).
#
# UNDER H0 (the MRG sits like any reference gene, i.e. is exchangeable with them)
#   n_closer is uniform on 0..n_ref when there are no ties, so:
#     Rank_mid = (n_closer + 0.5 * n_tie + 0.5) / (n_ref + 1)   has mean 0.5 and is ~ uniform on (0, 1)
#     P(Below_median = 1) = floor(n_ref / 2) / (n_ref + 1) without ties (0.5 - 1/(2(n_ref+1)) for
#       even n_ref): within 0.1 point of 50 % from n_ref = 500 on. Below_median = ARG_MRG_distance <
#       Ref_median (strict: a tie counts "above", as in the GLMM of the random genes).
#     P(Rank_mid <= q) ~ q, for a short-range test at q = 0.02, 0.05, 0.10 ...
#
# DISTANCES (copied from random_gene_distances_60k.R, i.e. TEST_distance_calculator.R and the collapse
# of blast_analysis_debunk_60k.R): end of gene 1 to start of gene 2, wrap past the origin, 0 if the genes
# overlap; closed replicon -> shorter of the two arcs; linear contig -> the direct gap.
#
# SELF-CHECKS (a genome that fails is reported with its reason; the task exits 1 at the end)
#   - ARG -> MRG distance recomputed from the gene calls = the one of the ARG-MRG distance file;
#   - with --pairs, collapsed ARG-MRG distance = ARG_MRG_distance of PAIRS_classified.csv.gz, and every
#     couple of --pairs is found in the distance file;
#   - the MRG is found among the genes of the contig, n_ref_all = genes of the contig - 2.
#
# OUTPUT  {output_dir}/{genome}/{genome}_ARG-CONTIG_reference.csv.gz   one row per couple:
#   Genome, ARG_gene_id, MRG_gene_id, contig, contig_length, is_closed, n_genes_contig, ARG_MRG_distance,
#   n_ref_all, Ref_median_all, n_closer_all, n_tie_all, Rank_mid_all, Below_median_all,
#   n_ref_noARGMRG, Ref_median_noARGMRG, n_closer_noARGMRG, n_tie_noARGMRG, Rank_mid_noARGMRG, Below_median_noARGMRG
#   {output_dir}/_status/status_task_{k}.tsv   one line per genome
#
# Usage (one array task = one stride slice of the genome list; see contig_reference_exact.sbatch):
#   Rscript contig_reference_exact_60k.R --genomes genomes.txt \
#     --distance_dir .../all_refseq/output/distance --anvio_dir .../all_refseq/output/anvio \
#     --output_dir .../all_refseq/output/distance_contig_reference \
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
setDTthreads(1L)

say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

genomes <- unique(trimws(readLines(opt$genomes, warn = FALSE)))
genomes <- genomes[genomes != ""]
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

# ---- distance formulas: identical to random_gene_distances_60k.R ------------------------------
dir_dist <- function(s1, e1, s2, e2, len) {
  ov <- s1 <= e2 & s2 <= e1
  wr <- !ov & e1 >= s2
  list(d = as.numeric(fifelse(ov, 0, fifelse(wr, len - e1 + s2, s2 - e1))), wrapped = wr, overlapping = ov)
}
pair_distances <- function(s1, e1, s2, e2, len, closed) {
  f <- dir_dist(s1, e1, s2, e2, len)
  r <- dir_dist(s2, e2, s1, e1, len)
  fic_f <- f$wrapped & !closed
  fic_r <- r$wrapped & !closed
  use_f <- fic_f < fic_r | (fic_f == fic_r & f$d <= r$d)
  list(Distance = fifelse(use_f, f$d, r$d), Distance_fwd = f$d, Distance_rev = r$d,
       wrapped = fifelse(use_f, f$wrapped, r$wrapped), overlapping = f$overlapping)
}

# Median of a sorted vector s (length L) from which ONE element of value v (present in s) is removed.
# Same value as median(s[-match(v, s)]): R's median (mean of the two middle values when even).
median_minus_one <- function(s, v) {
  L <- length(s); n <- L - 1L
  if (n < 1L) return(NA_real_)
  p <- findInterval(v, s, left.open = TRUE) + 1L          # first position of v in s
  get <- function(i) if (i < p) s[i] else s[i + 1L]
  (get((n + 1L) %/% 2L) + get(n %/% 2L + 1L)) / 2
}
# Rank summaries of distance D against a sorted reference s (D not part of s).
rank_vs <- function(s, D) {
  n <- length(s)
  if (n == 0L) return(list(n = 0L, closer = NA_integer_, tie = NA_integer_))
  lt <- findInterval(D, s, left.open = TRUE)                # count s < D
  le <- findInterval(D, s)                                  # count s <= D
  list(n = n, closer = lt, tie = le - lt)
}

one_genome <- function(g) {
  fa <- file.path(opt$distance_dir, g, paste0(g, "_ARG-MRG_distances.csv"))
  gc_f <- file.path(opt$anvio_dir, g, paste0(g, "_summary_AA"), "bin_by_bin", "EVERYTHING", "EVERYTHING-gene_calls.txt")
  for (f in c(fa, gc_f)) if (!file.exists(f) || file.size(f) == 0) stop("missing or empty: ", f)

  cp_all <- fread(fa, select = c("ARG_gene_id", "MRG_gene_id", "MRG_start", "MRG_stop", "ARG_start", "ARG_stop",
                                 "contig", "contig_length", "is_closed", "Distance"), showProgress = FALSE)
  if (nrow(cp_all) == 0) stop("no ARG-MRG couple in ", fa)
  if (anyDuplicated(cp_all, by = c("ARG_gene_id", "MRG_gene_id"))) stop("repeated ARG / MRG gene pair in ", fa)
  hit_ids <- unique(c(cp_all$ARG_gene_id, cp_all$MRG_gene_id))   # every ARG and MRG of the genome
  cp <- cp_all
  if (!is.null(pairs)) {
    pg <- pairs[Genome == g]
    cp <- merge(cp, pg[, .(ARG_gene_id, MRG_gene_id, Distance_pairs)], by = c("ARG_gene_id", "MRG_gene_id"))
    if (nrow(cp) != nrow(pg)) stop(nrow(pg) - nrow(cp), " couple(s) of --pairs not found in ", fa)
  }

  genes <- fread(gc_f, select = c("gene_callers_id", "contig", "start", "stop"), showProgress = FALSE)
  setnames(genes, "gene_callers_id", "gene_id")
  if (anyDuplicated(genes$gene_id)) stop("repeated gene_callers_id in ", gc_f)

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

  res <- vector("list", uniqueN(cp[, .(contig, ARG_gene_id)])); oi <- 0L
  for (cc in unique(cp$contig)) {
    gs <- genes[contig == cc]
    cps <- cp[contig == cc]
    len <- cps$contig_length[1]; closed <- cps$is_closed[1]
    is_hit <- gs$gene_id %in% hit_ids
    for (a in unique(cps$ARG_gene_id)) {
      ca <- cps[ARG_gene_id == a]
      ai <- match(a, gs$gene_id)
      others <- seq_len(nrow(gs))[-ai]
      d <- pair_distances(gs$start[ai], gs$stop[ai], gs$start[others], gs$stop[others], len, closed)$Distance
      # MRG distances from the full vector must equal the couple distances (same formula, same genes)
      mi <- match(ca$MRG_gene_id, gs$gene_id[others])
      if (anyNA(mi)) stop("an MRG of contig ", cc, " is missing from its gene calls")
      if (any(d[mi] != ca$ARG_MRG_distance)) stop("ARG -> MRG distance from the all-genes vector differs (contig ", cc, ")")
      s_all <- sort(d)                                        # contig minus the ARG (the MRG is removed per couple)
      s_ex  <- sort(d[!is_hit[others]])                       # contig minus every ARG and MRG of the genome
      D <- ca$ARG_MRG_distance
      med_all <- vapply(D, function(v) median_minus_one(s_all, v), numeric(1))
      lt_all <- findInterval(D, s_all, left.open = TRUE); le_all <- findInterval(D, s_all)
      n_all <- length(s_all) - 1L
      tie_all <- le_all - lt_all - 1L                         # the MRG itself is one of the ties
      med_ex <- if (length(s_ex)) median(s_ex) else NA_real_
      rk <- rank_vs(s_ex, D)
      oi <- oi + 1L
      res[[oi]] <- data.table(Genome = g, ARG_gene_id = a, MRG_gene_id = ca$MRG_gene_id, contig = cc,
        contig_length = len, is_closed = closed, n_genes_contig = nrow(gs), ARG_MRG_distance = D,
        n_ref_all = n_all, Ref_median_all = med_all, n_closer_all = lt_all, n_tie_all = tie_all,
        n_ref_noARGMRG = rk$n, Ref_median_noARGMRG = med_ex, n_closer_noARGMRG = rk$closer, n_tie_noARGMRG = rk$tie)
    }
  }
  res <- rbindlist(res[seq_len(oi)])
  res[, `:=`(Rank_mid_all = (n_closer_all + 0.5 * n_tie_all + 0.5) / (n_ref_all + 1),
             Below_median_all = as.integer(ARG_MRG_distance < Ref_median_all),
             Rank_mid_noARGMRG = (n_closer_noARGMRG + 0.5 * n_tie_noARGMRG + 0.5) / (n_ref_noARGMRG + 1),
             Below_median_noARGMRG = as.integer(ARG_MRG_distance < Ref_median_noARGMRG))]
  if (res[n_ref_all != n_genes_contig - 2L, .N] > 0) stop("n_ref_all differs from genes of the contig - 2")
  if (res[n_tie_all < 0L, .N] > 0) stop("negative tie count")
  setcolorder(res, c("Genome", "ARG_gene_id", "MRG_gene_id", "contig", "contig_length", "is_closed", "n_genes_contig",
    "ARG_MRG_distance", "n_ref_all", "Ref_median_all", "n_closer_all", "n_tie_all", "Rank_mid_all", "Below_median_all",
    "n_ref_noARGMRG", "Ref_median_noARGMRG", "n_closer_noARGMRG", "n_tie_noARGMRG", "Rank_mid_noARGMRG", "Below_median_noARGMRG"))

  od <- file.path(opt$output_dir, g)
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
  fo <- file.path(od, paste0(g, "_ARG-CONTIG_reference.csv.gz"))
  tmp <- paste0(fo, ".part")
  fwrite(res, tmp, compress = "gzip", showProgress = FALSE)
  if (!file.rename(tmp, fo)) stop("could not rename ", tmp)
  list(couples = nrow(res), min_n_ref = min(res$n_ref_all))
}

status_dir <- file.path(opt$output_dir, "_status")
dir.create(status_dir, recursive = TRUE, showWarnings = FALSE)
status <- vector("list", length(mine))
t0 <- Sys.time()
for (j in seq_along(mine)) {
  g <- mine[j]
  fo <- file.path(opt$output_dir, g, paste0(g, "_ARG-CONTIG_reference.csv.gz"))
  if (!opt$overwrite && file.exists(fo) && file.size(fo) > 0) {
    status[[j]] <- data.table(genome = g, status = "skipped_exists", couples = NA_integer_, min_n_ref = NA_integer_, message = "")
  } else {
    r <- tryCatch(one_genome(g), error = function(e) conditionMessage(e))
    status[[j]] <- if (is.list(r)) data.table(genome = g, status = "ok", couples = r$couples, min_n_ref = r$min_n_ref, message = "")
                   else data.table(genome = g, status = "FAILED", couples = NA_integer_, min_n_ref = NA_integer_, message = r)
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
