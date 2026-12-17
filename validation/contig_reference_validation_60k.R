#!/usr/bin/env Rscript
# =============================================================================
# VALIDATION OF THE RANK REFERENCE: exact p0 with ties, fixed thresholds in bp,
# bp value of the rank thresholds, and a permutation draw
# =============================================================================
# NEW script (2026-12-15). Nothing existing is modified: it writes to a NEW output folder
# and only READS the folder of contig_reference_exact_60k.R.
#
# It recomputes every column of contig_reference_exact_60k.R with the same formulas and
# checks them against that script's output (--check_dir), then adds, for each couple:
#
#   S = the genes of the contig except the ARG. Under H0 the MRG is exchangeable with the
#   members of S, and |S| = n_ref_all + 1. For x in S,
#       Rank_mid(x) = (lt(x) + 0.5 eq(x)) / |S|
#   with lt = genes of S strictly closer to the ARG than x and eq = genes of S at the same
#   distance as x (x included). For x = MRG this is the Rank_mid of the earlier script.
#
#   p0_exact_02/05/10  exact H0 probability P(Rank_mid <= q), ties included
#                      = (number of x in S with Rank_mid(x) <= q) / |S|
#   p0_form_02/05/10   the no-tie formula used so far: (floor(q(n+1) - 0.5) + 1)/(n+1)
#   p0_med_exact       exact H0 probability of Below_median, = floor(n_ref/2)/(n_ref+1)
#                      without ties (the GLMMs so far use 0.5)
#   d_q02/05/10        the rank threshold expressed in bp on THIS contig: the largest
#                      distance among the genes of S with Rank_mid <= q
#   N_S, n_le_*        |S| and the genes of S within 5, 10, 50, 100 kb of the ARG;
#                      n_le / N_S is the exact H0 probability of the fixed-bp response
#   y_le_*             the MRG is within that distance of the ARG
#   ties_in_S          genes of S sharing their distance with another gene of S
#   perm_*             ONE gene drawn uniformly from S per couple (seeded), with the same
#                      statistics as the MRG: the null data set for an end-to-end
#                      calibration of the whole pipeline.
#
# OUTPUT  {output_dir}/{genome}/{genome}_ARG-CONTIG_validation.csv.gz
#         {output_dir}/_status/status_task_{k}.tsv
#
# Usage (see contig_reference_validation.sbatch):
#   Rscript contig_reference_validation_60k.R --genomes genomes.txt \
#     --distance_dir .../output/distance --anvio_dir .../output/anvio \
#     --output_dir .../output/distance_contig_validation_20261215 \
#     --check_dir .../output/distance_contig_reference \
#     --pairs .../both_single/PAIRS_classified.csv.gz --task_id 1 --n_tasks 40
# =============================================================================

suppressPackageStartupMessages({ library(optparse); library(data.table) })

opt <- parse_args(OptionParser(option_list = list(
  make_option("--genomes", type = "character"),
  make_option("--distance_dir", type = "character"),
  make_option("--anvio_dir", type = "character"),
  make_option("--output_dir", type = "character"),
  make_option("--check_dir", type = "character", default = NULL,
              help = "Folder of contig_reference_exact_60k.R: its columns are recomputed and compared"),
  make_option("--pairs", type = "character", default = NULL),
  make_option("--seed", type = "integer", default = 20261215L),
  make_option("--task_id", type = "integer", default = NA_integer_),
  make_option("--n_tasks", type = "integer", default = NA_integer_),
  make_option("--overwrite", action = "store_true", default = FALSE)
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

QS <- c(0.02, 0.05, 0.10); QN <- c("02", "05", "10")
KB <- c(5e3, 1e4, 5e4, 1e5); KN <- c("5kb", "10kb", "50kb", "100kb")
EPS <- 1e-9

genomes <- unique(trimws(readLines(opt$genomes, warn = FALSE)))
genomes <- genomes[genomes != ""]
mine <- genomes[(seq_along(genomes) - 1L) %% n_tasks == task_id - 1L]
say("Task ", task_id, "/", n_tasks, ": ", length(mine), " genomes of ", length(genomes))

pairs <- NULL
if (!is.null(opt$pairs)) {
  pairs <- fread(cmd = paste("zcat", shQuote(opt$pairs)),
                 select = c("Genome", "ARG_gene_id", "Target_gene_id", "ARG_MRG_distance"), showProgress = FALSE)
  pairs <- pairs[Genome %in% mine]
  setnames(pairs, c("Target_gene_id", "ARG_MRG_distance"), c("MRG_gene_id", "Distance_pairs"))
  say("  couples in this slice: ", format(nrow(pairs), big.mark = ","))
}

# ---- distance formulas: identical to contig_reference_exact_60k.R -----------------------------
dir_dist <- function(s1, e1, s2, e2, len) {
  ov <- s1 <= e2 & s2 <= e1
  wr <- !ov & e1 >= s2
  list(d = as.numeric(fifelse(ov, 0, fifelse(wr, len - e1 + s2, s2 - e1))), wrapped = wr, overlapping = ov)
}
pair_distances <- function(s1, e1, s2, e2, len, closed) {
  f <- dir_dist(s1, e1, s2, e2, len); r <- dir_dist(s2, e2, s1, e1, len)
  fic_f <- f$wrapped & !closed; fic_r <- r$wrapped & !closed
  use_f <- fic_f < fic_r | (fic_f == fic_r & f$d <= r$d)
  list(Distance = fifelse(use_f, f$d, r$d))
}
median_minus_one <- function(s, v) {
  L <- length(s); n <- L - 1L
  if (n < 1L) return(NA_real_)
  p <- findInterval(v, s, left.open = TRUE) + 1L
  get <- function(i) if (i < p) s[i] else s[i + 1L]
  (get((n + 1L) %/% 2L) + get(n %/% 2L + 1L)) / 2
}
rank_vs <- function(s, D) {
  n <- length(s)
  if (n == 0L) return(list(n = 0L, closer = NA_integer_, tie = NA_integer_))
  lt <- findInterval(D, s, left.open = TRUE); le <- findInterval(D, s)
  list(n = n, closer = lt, tie = le - lt)
}
seed_of <- function(g) {
  x <- utf8ToInt(g)
  as.integer((sum(as.numeric(x) * seq_along(x)) + opt$seed) %% 2147483647)
}

one_genome <- function(g) {
  set.seed(seed_of(g))
  fa <- file.path(opt$distance_dir, g, paste0(g, "_ARG-MRG_distances.csv"))
  gc_f <- file.path(opt$anvio_dir, g, paste0(g, "_summary_AA"), "bin_by_bin", "EVERYTHING", "EVERYTHING-gene_calls.txt")
  for (f in c(fa, gc_f)) if (!file.exists(f) || file.size(f) == 0) stop("missing or empty: ", f)

  cp_all <- fread(fa, select = c("ARG_gene_id", "MRG_gene_id", "MRG_start", "MRG_stop", "ARG_start", "ARG_stop",
                                 "contig", "contig_length", "is_closed", "Distance"), showProgress = FALSE)
  if (nrow(cp_all) == 0) stop("no ARG-MRG couple in ", fa)
  hit_ids <- unique(c(cp_all$ARG_gene_id, cp_all$MRG_gene_id))
  cp <- cp_all
  if (!is.null(pairs)) {
    pg <- pairs[Genome == g]
    cp <- merge(cp, pg[, .(ARG_gene_id, MRG_gene_id, Distance_pairs)], by = c("ARG_gene_id", "MRG_gene_id"))
    if (nrow(cp) != nrow(pg)) stop(nrow(pg) - nrow(cp), " couple(s) of --pairs not found in ", fa)
  }
  genes <- fread(gc_f, select = c("gene_callers_id", "contig", "start", "stop"), showProgress = FALSE)
  setnames(genes, "gene_callers_id", "gene_id")
  cp <- merge(cp, genes[, .(gene_id, a_start = start, a_stop = stop)], by.x = "ARG_gene_id", by.y = "gene_id", sort = FALSE)
  cp <- merge(cp, genes[, .(gene_id, m_start = start, m_stop = stop)], by.x = "MRG_gene_id", by.y = "gene_id", sort = FALSE)
  pd <- pair_distances(cp$a_start, cp$a_stop, cp$m_start, cp$m_stop, cp$contig_length, cp$is_closed)
  if (!is.null(pairs) && any(pd$Distance != cp$Distance_pairs)) stop("collapsed distance differs from --pairs")
  cp[, ARG_MRG_distance := pd$Distance]
  setorder(cp, contig, ARG_gene_id, MRG_gene_id)

  res <- vector("list", uniqueN(cp[, .(contig, ARG_gene_id)])); oi <- 0L
  for (cc in unique(cp$contig)) {
    gs <- genes[contig == cc]; cps <- cp[contig == cc]
    len <- cps$contig_length[1]; closed <- cps$is_closed[1]
    is_hit <- gs$gene_id %in% hit_ids
    for (a in unique(cps$ARG_gene_id)) {
      ca <- cps[ARG_gene_id == a]
      ai <- match(a, gs$gene_id)
      others <- seq_len(nrow(gs))[-ai]
      d <- pair_distances(gs$start[ai], gs$stop[ai], gs$start[others], gs$stop[others], len, closed)$Distance
      N <- length(d)                                   # |S| = n_genes - 1 = n_ref_all + 1
      ord <- order(d); s <- d[ord]
      rl <- rle(s); Lb <- rl$lengths; bs <- cumsum(c(0L, Lb[-length(Lb)])) + 1L
      rank_blk <- (bs - 1L + 0.5 * Lb) / N             # Rank_mid of every gene of S, by tie block
      lt_s <- rep(bs - 1L, Lb); eq_s <- rep(Lb, Lb)
      p0e <- vapply(QS, function(q) sum(Lb[rank_blk <= q + EPS]) / N, 0)
      dqv <- vapply(QS, function(q) { k <- sum(rank_blk <= q + EPS); if (k == 0L) NA_real_ else rl$values[k] }, 0)
      nle <- vapply(KB, function(t) sum(s <= t), 0L)
      ties_S <- sum(Lb[Lb > 1L])
      n_ref <- N - 1L
      p0f <- (floor(QS * (n_ref + 1) - 0.5 + EPS) + 1) / (n_ref + 1)

      D <- ca$ARG_MRG_distance
      lt_all <- findInterval(D, s, left.open = TRUE); le_all <- findInterval(D, s)
      tie_all <- le_all - lt_all - 1L
      med_all <- vapply(D, function(v) median_minus_one(s, v), numeric(1))
      s_ex <- sort(d[!is_hit[others]])
      med_ex <- if (length(s_ex)) median(s_ex) else NA_real_
      rk <- rank_vs(s_ex, D)
      # ---- permutation: one gene of S per couple, uniformly
      js <- sample.int(N, nrow(ca), replace = TRUE)
      Dp <- s[js]; ltp <- lt_s[js]; tiep <- eq_s[js] - 1L
      medp <- vapply(Dp, function(v) median_minus_one(s, v), numeric(1))

      oi <- oi + 1L
      r1 <- data.table(Genome = g, ARG_gene_id = a, MRG_gene_id = ca$MRG_gene_id, contig = cc,
        contig_length = len, is_closed = closed, n_genes_contig = nrow(gs), ARG_MRG_distance = D,
        N_S = N, ties_in_S = ties_S,
        n_ref_all = n_ref, Ref_median_all = med_all, n_closer_all = lt_all, n_tie_all = tie_all,
        Below_median_all = as.integer(D < med_all),
        n_ref_noARGMRG = rk$n, Ref_median_noARGMRG = med_ex, n_closer_noARGMRG = rk$closer,
        n_tie_noARGMRG = rk$tie, Below_median_noARGMRG = as.integer(D < med_ex),
        p0_med_exact = floor(n_ref / 2) / (n_ref + 1),
        perm_distance = Dp, perm_n_closer = ltp, perm_n_tie = tiep,
        perm_Below_median = as.integer(Dp < medp))
      for (k in seq_along(QS)) {
        set(r1, j = paste0("p0_exact_", QN[k]), value = p0e[k])
        set(r1, j = paste0("p0_form_", QN[k]), value = p0f[k])
        set(r1, j = paste0("d_q", QN[k]), value = dqv[k])
      }
      for (k in seq_along(KB)) {
        set(r1, j = paste0("n_le_", KN[k]), value = nle[k])
        set(r1, j = paste0("y_le_", KN[k]), value = as.integer(D <= KB[k]))
        set(r1, j = paste0("perm_le_", KN[k]), value = as.integer(Dp <= KB[k]))
      }
      res[[oi]] <- r1
    }
  }
  res <- rbindlist(res[seq_len(oi)])
  res[, Rank_mid_all := (n_closer_all + 0.5 * n_tie_all + 0.5) / (n_ref_all + 1)]
  res[, perm_Rank_mid := (perm_n_closer + 0.5 * perm_n_tie + 0.5) / (n_ref_all + 1)]
  if (res[n_ref_all != n_genes_contig - 2L, .N] > 0) stop("n_ref_all differs from genes of the contig - 2")
  if (res[n_tie_all < 0L | perm_n_tie < 0L, .N] > 0) stop("negative tie count")
  if (res[N_S != n_ref_all + 1L, .N] > 0) stop("N_S differs from n_ref_all + 1")

  # ---- self-check against contig_reference_exact_60k.R
  if (!is.null(opt$check_dir)) {
    fo <- file.path(opt$check_dir, g, paste0(g, "_ARG-CONTIG_reference.csv.gz"))
    if (file.exists(fo) && file.size(fo) > 0) {
      old <- as.data.table(read.csv(fo, comment.char = "", stringsAsFactors = FALSE))
      m <- merge(res, old, by = c("Genome", "ARG_gene_id", "MRG_gene_id"), suffixes = c("", ".old"))
      if (nrow(m) != nrow(res) || nrow(m) != nrow(old)) stop("couples differ from ", fo)
      for (cn in c("ARG_MRG_distance", "n_ref_all", "n_closer_all", "n_tie_all", "Below_median_all",
                   "n_ref_noARGMRG", "n_closer_noARGMRG", "n_tie_noARGMRG", "Below_median_noARGMRG")) {
        if (any(m[[cn]] != m[[paste0(cn, ".old")]])) stop("column ", cn, " differs from ", fo)
      }
      for (cn in c("Ref_median_all", "Ref_median_noARGMRG")) {
        v1 <- m[[cn]]; v2 <- m[[paste0(cn, ".old")]]
        if (any(is.na(v1) != is.na(v2)) || any(abs(v1 - v2) > 1e-6, na.rm = TRUE)) stop("column ", cn, " differs from ", fo)
      }
    }
  }
  od <- file.path(opt$output_dir, g)
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
  fo2 <- file.path(od, paste0(g, "_ARG-CONTIG_validation.csv.gz"))
  tmp <- paste0(fo2, ".part")
  fwrite(res, tmp, compress = "gzip", showProgress = FALSE)
  if (!file.rename(tmp, fo2)) stop("could not rename ", tmp)
  list(couples = nrow(res), max_p0_gap = max(abs(res$p0_exact_02 - res$p0_form_02)), ties = max(res$ties_in_S))
}

status_dir <- file.path(opt$output_dir, "_status")
dir.create(status_dir, recursive = TRUE, showWarnings = FALSE)
status <- vector("list", length(mine)); t0 <- Sys.time()
for (j in seq_along(mine)) {
  g <- mine[j]
  fo <- file.path(opt$output_dir, g, paste0(g, "_ARG-CONTIG_validation.csv.gz"))
  if (!opt$overwrite && file.exists(fo) && file.size(fo) > 0) {
    status[[j]] <- data.table(genome = g, status = "skipped_exists", couples = NA_integer_, max_p0_gap = NA_real_, ties = NA_integer_, message = "")
  } else {
    r <- tryCatch(one_genome(g), error = function(e) conditionMessage(e))
    status[[j]] <- if (is.list(r)) data.table(genome = g, status = "ok", couples = r$couples, max_p0_gap = r$max_p0_gap, ties = r$ties, message = "")
                   else data.table(genome = g, status = "FAILED", couples = NA_integer_, max_p0_gap = NA_real_, ties = NA_integer_, message = r)
    if (!is.list(r)) say("FAILED ", g, ": ", r)
  }
  if (j %% 200L == 0L || j == length(mine)) say(j, "/", length(mine), " genomes, ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
}
status <- rbindlist(status)
fwrite(status, file.path(status_dir, paste0("status_task_", task_id, ".tsv")), sep = "\t")
say("ok: ", status[status == "ok", .N], "; skipped: ", status[status == "skipped_exists", .N], "; FAILED: ", status[status == "FAILED", .N])
if (status[status == "ok", .N] > 0) say("largest |p0_exact - p0_formula| at 2 %: ", signif(max(status$max_p0_gap, na.rm = TRUE), 3))
if (status[status == "FAILED", .N] > 0) quit(save = "no", status = 1L)
