#!/usr/bin/env Rscript
# =============================================================================
# BINOMIAL GLMM -- ARG-MRG DISTANCES vs THE MEDIAN OF RANDOM GENES OF THE SAME CONTIG
# (species as a random effect, single-substrate set)
# =============================================================================
# NEW script (2026-12-07), adapted from blast_glmm_median_species_single_substrate_60k.R,
# which is left untouched together with its outputs.
#
# WHAT CHANGES COMPARED WITH THE ARG-SCG VERSION
#   The reference of each ARG-MRG distance is no longer the median of the ARG-SCG distances of its
#   ARG copy, but the median of the distances between the ARG and N genes (50) drawn at random on the
#   contig of the couple (random_gene_distances_60k.R, run by slurm_launch/random_gene_distances.sbatch).
#   Same set of ARG-MRG couples (PAIRS_classified.csv.gz of the single-substrate "both_single" run),
#   same distance definition (collapsed Raw_Distance), same models, same levels.
#
# QUESTION
#   Is an MRG closer to an ARG than a random gene of the same contig is? Under H0 (the MRG sits like any
#   other gene) the distance of the couple is exchangeable with the distances of the random genes, so
#   50 % of the couples fall below the median of their random genes.
#
# DATA (no filter here, as in the ARG-SCG version)
#   Couples = rows of PAIRS_classified.csv.gz (Genome, ARG gene, MRG gene, ARG_MRG_distance). The random
#   distances of each couple come from {random_dir}/{genome}/{genome}_ARG-RANDOM_distances.csv.gz.
#   Reference median (--median_by):
#     couple   (default) median of the N random distances drawn for THIS couple. Under H0 the share
#              below is 50 % (the couple distance and the N random ones are exchangeable; with an even N
#              the median is the mean of the two middle values, so the expected share is 50 % to within about 1 point).
#     arg_copy median of the random distances pooled over all the couples of the ARG copy (Genome + ARG
#              gene): one reference per ARG copy, as the ARG-SCG median was.
#   Class_random = below (distance < median) / above (distance > median); equal counts as above (as in
#   the chi-square), the number of ties is reported. Couples with fewer than --min_random random genes
#   (small contigs) are left out and listed in RANDOM_excluded_couples.csv (default 1: only couples
#   with no random gene at all). Species of a genome = NCBI species, table of genome_species_ncbi_taxonomy_60k.R.
#
# SELF-CHECKS (the script stops otherwise)
#   - the couples of PAIRS_classified.csv.gz give, on their ARG-SCG classification (Class_test), exactly the
#     counts of CHI2_MEDIAN_A / B / C of the chi-square run (global, per ARG class, per MRG compound);
#   - every genome has its random-distance file, and ARG_MRG_distance of that file is identical to the
#     distance of PAIRS_classified.csv.gz for every couple.
#
# MODELS (response: 1 = distance below the median of the random genes, 0 = above; logit link)
#   M1  below ~ 1 + (1 | Species)
#   M2  below ~ 1 + (1 | Species) + (1 | Genome)
#   M3  below ~ 1 + (1 | Species) + (1 | Genome) + (1 | ARG_copy)
#   H0: intercept = 0 (50 % below). Wald and likelihood-ratio tests; Prob_typical = plogis(intercept),
#   Prob_marginal = average over the random effects. Levels: A global; B per ARG class; C per MRG compound
#   (one model per group, >= --min_species species). BH within each level and model.
#   The GLMM needs glmmTMB: run it with the host Rscript (the r-24.04.sif container does not have it).
#
# Usage:
#   Rscript /mnt/projects_tn03/these_emilie/snakemake/scripts/blast_glmm_median_species_random_genes_single_substrate_60k.R \
#     --median_dir /mnt/projects_tn03/these_emilie/snakemake/all_refseq/output/blast_distance_analysis/raw_scg_all_chi2_median_single_substrate/both_single \
#     --random_dir /mnt/projects_tn03/these_emilie/snakemake/all_refseq/output/distance_random_genes \
#     --species    /mnt/projects_tn03/these_emilie/snakemake/all_refseq/output/blast_distance_analysis/species_ncbi_20261207/GENOME_species_ncbi.csv \
#     --placeholders drop \
#     --output_dir /mnt/projects_tn03/these_emilie/snakemake/all_refseq/output/blast_distance_analysis/glmm_median_random_genes_species_ncbi_named_single_substrate_20261207
# =============================================================================

suppressPackageStartupMessages({
  library(optparse); library(data.table); library(ggplot2); library(ggrepel)
  library(glmmTMB); library(parallel)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--median_dir", type = "character", help = "both_single folder of blast_chi2_median_single_substrate_60k.R"),
  make_option("--random_dir", type = "character", help = "Output folder of random_gene_distances_60k.R"),
  make_option("--species", type = "character", help = "GENOME_species_ncbi.csv (Genome, Species, optional Is_sp_unclassified)"),
  make_option("--output_dir", type = "character", help = "Output directory"),
  make_option("--median_by", type = "character", default = "couple",
              help = "couple: median of the random genes drawn for each ARG-MRG couple; arg_copy: median pooled over the couples of the ARG copy [default %default]"),
  make_option("--min_random", type = "integer", default = 1L,
              help = "Couples with fewer random genes are left out (listed in RANDOM_excluded_couples.csv) [default %default]"),
  make_option("--min_species", type = "integer", default = 5L,
              help = "Species needed in a group (ARG class, MRG compound) to fit its models [default %default]"),
  make_option("--placeholders", type = "character", default = "keep",
              help = "keep: genomes of placeholder taxa (Is_sp_unclassified: 'Xxx sp. ...', 'uncultured ...') stay, each taxon being its own unit; drop: they are left out of every model [default %default]"),
  make_option("--alpha", type = "double", default = 0.01, help = "BH threshold [default %default]"),
  make_option("--cores", type = "integer", default = 0L, help = "Parallel workers; 0 = SLURM cpus or 8 [default %default]"),
  make_option("--gene_pairs_only", action = "store_true", default = FALSE,
              help = "Rank ARG gene x MRG gene by M1 using PAIRS_classified_random.csv.gz already in --output_dir"),
  make_option("--skip_bernoulli_check", action = "store_true", default = FALSE,
              help = "Skip the check of M1 on one row per distance")
)))
required <- if (opt$gene_pairs_only) "output_dir" else c("median_dir", "random_dir", "species", "output_dir")
for (req in required) {
  if (is.null(opt[[req]])) stop("--", req, " is required", call. = FALSE)
}
if (!opt$placeholders %in% c("keep", "drop")) stop("--placeholders must be keep or drop", call. = FALSE)
if (!opt$median_by %in% c("couple", "arg_copy")) stop("--median_by must be couple or arg_copy", call. = FALSE)
if (opt$min_random < 1L) stop("--min_random must be >= 1 (a couple without any random gene has no reference)", call. = FALSE)
.slurm <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
n_cores <- if (opt$cores > 0) opt$cores else if (!is.na(.slurm) && .slurm >= 1) .slurm else 8L
setDTthreads(n_cores)

say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
out <- function(f) file.path(opt$output_dir, f)
big <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
chk <- function(a, b, what) if (!isTRUE(all.equal(as.numeric(a), as.numeric(b)))) stop("Self-check failed: ", what, call. = FALSE)

# ---------------------------------------------------------------------------
# Model fitting shared by the main analysis and the gene-pair postprocessing.
# ---------------------------------------------------------------------------
LEVELS <- list(
  M1_species = list(keys = "Species", re = "(1 | Species)", label = "Species"),
  M2_species_genome = list(keys = c("Species", "Genome"), re = "(1 | Species) + (1 | Genome)",
                           label = "Species + Genome"),
  M3_species_genome_copy = list(keys = c("Species", "Genome", "ARG_copy"),
                                re = "(1 | Species) + (1 | Genome) + (1 | ARG_copy)",
                                label = "Species + Genome + ARG copy"))
CTL <- glmmTMBControl(optCtrl = list(iter.max = 2000, eval.max = 2000))

# d: one row per distance (Species, Genome, ARG_copy, below). Returns one row of results.
fit_glmm <- function(d, model, lrt = TRUE) {
  L <- LEVELS[[model]]
  keys <- L$keys
  a <- d[, .(below = sum(below), above = sum(1L - below)), by = keys]
  res <- data.table(Model = model, Random_effects = L$label,
                    Pairs = nrow(d), ARG_copies = uniqueN(d$ARG_copy), Genomes = uniqueN(d$Genome),
                    Species = uniqueN(d$Species))
  res[, Percent_below_observed := 100 * sum(d$below) / nrow(d)]
  warns <- character()
  fit <- function(rhs) withCallingHandlers(
    tryCatch(glmmTMB(as.formula(paste("cbind(below, above) ~", rhs)), family = binomial, data = a, control = CTL),
             error = function(e) e),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  m <- fit(paste("1 +", L$re))
  if (inherits(m, "error")) { res[, Note := paste("fit failed:", conditionMessage(m))]; return(res) }
  cf <- summary(m)$coefficients$cond["(Intercept)", ]
  vc <- VarCorr(m)$cond
  sds <- vapply(vc, function(x) sqrt(x[1, 1]), 0)
  tot_sd <- sqrt(sum(sds^2))
  marg <- function(b) tryCatch(integrate(function(z) plogis(b + tot_sd * z) * dnorm(z), -Inf, Inf)$value,
                               error = function(e) NA_real_)   # very large sigma (degenerate fit): integral not computable
  b <- unname(cf["Estimate"]); se <- unname(cf["Std. Error"])
  res[, `:=`(Logit_intercept = b, SE = se, z = unname(cf["z value"]), p_Wald = unname(cf["Pr(>|z|)"]),
             Odds_ratio = exp(b),
             Prob_typical = plogis(b), Prob_typical_CI95_low = plogis(b - 1.96 * se),
             Prob_typical_CI95_high = plogis(b + 1.96 * se),
             Prob_marginal = marg(b), Prob_marginal_CI95_low = marg(b - 1.96 * se),
             Prob_marginal_CI95_high = marg(b + 1.96 * se),
             SD_species = unname(sds["Species"]), SD_genome = unname(sds["Genome"]),
             SD_ARG_copy = unname(sds["ARG_copy"]),
             logLik = as.numeric(logLik(m)), AIC = AIC(m),
             Hessian_PD = isTRUE(m$sdr$pdHess),
             Boundary_SD = any(sds < 1e-4))]
  # latent-scale shares of the variance (logistic residual variance = pi^2 / 3)
  den <- sum(sds^2) + pi^2 / 3
  res[, `:=`(ICC_species = unname(sds["Species"])^2 / den,
             ICC_genome = unname(sds["Genome"])^2 / den,
             ICC_ARG_copy = unname(sds["ARG_copy"])^2 / den,
             Share_logistic_residual = (pi^2 / 3) / den)]
  if (lrt) {
    m0 <- fit(paste("0 +", L$re))
    if (!inherits(m0, "error"))
      res[, p_LRT := pchisq(2 * (as.numeric(logLik(m)) - as.numeric(logLik(m0))), 1, lower.tail = FALSE)]
  }
  res[, Note := if (length(warns)) paste(unique(warns), collapse = " | ") else NA_character_]
  attr(res, "model") <- m
  res
}

if (opt$gene_pairs_only) {
  f <- out("PAIRS_classified_random.csv.gz")
  if (!file.exists(f)) stop("Missing classified pairs: ", f, call. = FALSE)
  if (is.na(opt$min_species) || opt$min_species < 2L)
    stop("--min_species must be at least 2 for the species random effect", call. = FALSE)
  if (!isTRUE(opt$alpha > 0 && opt$alpha < 1))
    stop("--alpha must be between 0 and 1", call. = FALSE)
  cols <- c("Genome", "Species", "ARG_gene_id", "Target_gene_id", "ARG", "MRG", "Class_random")
  d <- fread(f, select = cols)
  if (!all(cols %in% names(d)) || nrow(d) == 0L || anyNA(d))
    stop("Missing columns, rows or values in ", f, call. = FALSE)
  if (!all(d$Class_random %in% c("below", "above", "equal")) ||
      anyDuplicated(d, by = c("Genome", "ARG_gene_id", "Target_gene_id")))
    stop("Unexpected Class_random values or duplicate physical pairs in ", f, call. = FALSE)
  if (!all(grepl("\\|ARO:[0-9]+\\|[^|]+$", d$ARG)) ||
      !all(grepl("^BAC[0-9]+\\|[^|]+\\|", d$MRG)))
    stop("Unexpected CARD or BacMet annotation format in ", f, call. = FALSE)
  d[, `:=`(ARG_Name = sub(".*\\|", "", ARG),
           MRG_Name = sub("^[^|]+\\|([^|]+)\\|.*$", "\\1", MRG),
           ARG_copy = paste(Genome, ARG_gene_id, sep = "|"),
           below = as.integer(Class_random == "below"))]
  keys <- c("ARG_Name", "MRG_Name")
  setkeyv(d, keys)
  tally <- d[, .(Pairs = .N, ARG_copies = uniqueN(ARG_copy), Genomes = uniqueN(Genome),
                 Species = uniqueN(Species), Below = sum(below), Equal = sum(Class_random == "equal"),
                 Largest_species_percent = 100 * max(tabulate(match(Species, unique(Species)))) / .N),
             by = keys]
  tally[, `:=`(Model = "M1_species", Percent_below_observed = 100 * Below / Pairs,
               Status = fifelse(Species < opt$min_species, "fewer than minimum species",
                        fifelse(Below == 0L | Below == Pairs, "no response variation", "eligible")))]
  eligible <- which(tally$Status == "eligible")
  say("D. Gene pairs: ", big(nrow(tally)), " combinations / ", big(nrow(d)), " distances; fitting ", big(length(eligible)))
  metrics <- c("Prob_typical", "Prob_typical_CI95_low", "Prob_typical_CI95_high", "p_Wald", "SD_species",
               "Hessian_PD", "Boundary_SD", "Note")
  tally[, (metrics) := .(NA_real_, NA_real_, NA_real_, NA_real_, NA_real_, NA, NA, NA_character_)]
  if (length(eligible)) {
    fits <- mclapply(eligible, function(i) {
      x <- d[tally[i, ..keys]]
      r <- tryCatch(fit_glmm(x, "M1_species", lrt = FALSE),
                    error = function(e) data.table(Note = paste("fit failed:", conditionMessage(e))))
      attr(r, "model") <- NULL
      r[, intersect(metrics, names(r)), with = FALSE]
    }, mc.cores = n_cores)
    if (!all(vapply(fits, is.data.table, logical(1))))
      stop("A gene-pair fitting worker failed", call. = FALSE)
    result <- rbindlist(fits, fill = TRUE)
    fit_cols <- intersect(metrics, names(result))
    set(tally, i = eligible, j = fit_cols, value = as.list(result[, fit_cols, with = FALSE]))
    tally[Status == "eligible", Status := fcase(
      grepl("^fit failed:", Note), "fit failed",
      !is.finite(p_Wald) | !is.finite(Prob_typical_CI95_low) | !is.finite(Prob_typical_CI95_high) |
        !Hessian_PD | Boundary_SD | !is.na(Note) | Prob_typical <= 0.01 | Prob_typical >= 0.99, "fit flagged",
      default = "fitted")]
  }
  # Retain all taxonomically eligible pairs in the testing family, even when no reliable p-value is available.
  tally[, p_Wald_BH := NA_real_]
  tally[Status == "fitted", p_Wald_BH := p.adjust(p_Wald, method = "BH", n = sum(tally$Species >= opt$min_species))]
  tally[, Direction := fcase(Status != "fitted", "not ranked", is.na(p_Wald_BH) | p_Wald_BH > opt$alpha, "not significant",
                              Prob_typical > 0.5, "MRG closer", default = "MRG farther")]
  tally[, Rank_closer := NA_integer_]
  setorder(tally, -Prob_typical_CI95_low, p_Wald_BH, -Species, ARG_Name, MRG_Name, na.last = TRUE)
  tally[Direction == "MRG closer", Rank_closer := seq_len(.N)]
  setorder(tally, Rank_closer, na.last = TRUE)
  setcolorder(tally, c("Rank_closer", "ARG_Name", "MRG_Name", "Direction", "Status"))
  fwrite(tally, out("GLMM_D_by_Gene_Pair.csv"))
  print(tally[, .N, by = .(Status, Direction)])
  say("Wrote ", out("GLMM_D_by_Gene_Pair.csv"))
  quit(save = "no")
}

dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)

# Share below the median with exact binomial CI, chi-square goodness of fit (1 df) and BH, as in the chi-square run.
chi_tab <- function(d, by) {
  agg <- d[, .(Pairs_tested = .N, Number_of_ARG_copies = uniqueN(ARG_copy), Number_of_genomes = uniqueN(Genome),
               Below_observed = sum(below)), by = by]
  agg[, Above_observed := Pairs_tested - Below_observed]
  agg[, Percent_below := 100 * Below_observed / Pairs_tested]
  agg[, Percent_below_CI95_low := fifelse(Below_observed == 0, 0, 100 * qbeta(0.025, Below_observed, Pairs_tested - Below_observed + 1))]
  agg[, Percent_below_CI95_high := fifelse(Below_observed == Pairs_tested, 100, 100 * qbeta(0.975, Below_observed + 1, Pairs_tested - Below_observed))]
  agg[, p_chi2 := pchisq((Below_observed - Pairs_tested / 2)^2 / (Pairs_tested / 2) * 2, 1, lower.tail = FALSE)]
  agg[, p_chi2_BH := p.adjust(p_chi2, method = "BH")]
  agg[, Direction := fifelse(Below_observed > Above_observed, "MRG closer",
                     fifelse(Below_observed < Above_observed, "MRG farther", "no difference"))]
  agg
}

# ---------------------------------------------------------------------------
# 1. Couples, random-gene medians, classes, species
# ---------------------------------------------------------------------------
say("Reading pairs")
pairs <- fread(cmd = paste("zcat", shQuote(file.path(opt$median_dir, "PAIRS_classified.csv.gz"))),
               select = c("Genome", "ARG_gene_id", "Target_gene_id", "ARG_MRG_distance", "Class_test"))
if (!all(pairs$Class_test %in% c("below", "above")))
  stop("Class_test has values other than below / above (ties excluded?): decide how to handle them first", call. = FALSE)
if (anyDuplicated(pairs, by = c("Genome", "ARG_gene_id", "Target_gene_id")))
  stop("Repeated Genome + ARG gene + MRG gene in PAIRS_classified.csv.gz", call. = FALSE)
pairs[, below_scg := as.integer(Class_test == "below")][, Class_test := NULL]
n0 <- nrow(pairs)

# One row per couple (and the pooled median of its ARG copy) from each genome's random-distance file.
say("Reading the random-gene distances of ", big(uniqueN(pairs$Genome)), " genomes from ", opt$random_dir)
by_genome <- split(pairs[, .(ARG_gene_id, MRG_gene_id = Target_gene_id)], pairs$Genome)
# Columns of the files of random_gene_distances_60k.R; only the six used here are read ("NULL" skips a column)
RANDOM_CC <- setNames(rep("NULL", 19), c("ARG_gene_id", "ARG", "ARG_start", "ARG_stop", "MRG_gene_id", "MRG", "RANDOM_gene_id",
  "RANDOM_start", "RANDOM_stop", "contig", "contig_length", "is_closed", "ARG_MRG_distance", "Distance",
  "Distance_ARG_RANDOM", "Distance_RANDOM_ARG", "wrapped", "overlapping", "n_random"))
RANDOM_CC[c("ARG_gene_id", "ARG", "MRG_gene_id", "MRG", "ARG_MRG_distance", "Distance")] <-
  c("integer", "character", "integer", "character", "numeric", "numeric")
read_random <- function(g) {
  f <- file.path(opt$random_dir, g, paste0(g, "_ARG-RANDOM_distances.csv.gz"))
  if (!file.exists(f) || file.size(f) == 0) return(NULL)
  # read.csv on the gz file, not fread(cmd = zcat): fread writes a temp file, and temp files live on the slow shared disk here
  d <- as.data.table(read.csv(f, colClasses = RANDOM_CC, comment.char = "", stringsAsFactors = FALSE))
  if (ncol(d) != 6L) stop("unexpected columns in ", f)
  d <- d[by_genome[[g]], on = c("ARG_gene_id", "MRG_gene_id"), nomatch = NULL]
  if (nrow(d) == 0) return(data.table(Genome = character(0)))
  cpl <- d[, .(ARG = ARG[1], MRG = MRG[1], ARG_MRG_distance_file = ARG_MRG_distance[1], n_random_couple = .N,
               Random_median_couple = median(Distance)), by = .(ARG_gene_id, MRG_gene_id)]
  arg <- d[, .(n_random_arg_copy = .N, Random_median_arg_copy = median(Distance)), by = ARG_gene_id]
  cbind(Genome = g, merge(cpl, arg, by = "ARG_gene_id"))
}
# Reading 36,000 small files is bound by the disk latency, not by the CPU: more workers than cores
io_cores <- max(n_cores, 16L)
setDTthreads(1L)
res <- list()
blocks <- split(names(by_genome), ceiling(seq_along(by_genome) / 4000))
for (b in blocks) {
  res <- c(res, mclapply(b, read_random, mc.cores = io_cores))
  say("  ", big(length(res)), " / ", big(length(by_genome)), " genomes")
}
setDTthreads(n_cores)
if (any(vapply(res, inherits, NA, "try-error"))) stop("A worker failed while reading the random-distance files: ", as.character(res[[which(vapply(res, inherits, NA, "try-error"))[1]]]), call. = FALSE)
no_file <- names(by_genome)[vapply(res, is.null, NA)]
if (length(no_file) > 0)
  stop(length(no_file), " genomes have no random-distance file in ", opt$random_dir, " (first: ",
       paste(head(no_file, 3), collapse = ", "), "). Run random_gene_distances.sbatch to the end first.", call. = FALSE)
med <- rbindlist(res, fill = TRUE); rm(res); invisible(gc())
say("Random-gene medians for ", big(nrow(med)), " couples")

pairs <- merge(pairs, med, by.x = c("Genome", "ARG_gene_id", "Target_gene_id"),
               by.y = c("Genome", "ARG_gene_id", "MRG_gene_id"), all.x = TRUE)
rm(med)
if (nrow(pairs) != n0) stop("Row count changed during the join", call. = FALSE)
d_bad <- pairs[!is.na(ARG_MRG_distance_file) & ARG_MRG_distance != ARG_MRG_distance_file, .N]
if (d_bad > 0)
  stop(d_bad, " couples have a distance in PAIRS_classified.csv.gz different from the random-distance files: they were built from different distances", call. = FALSE)

# Names -> ARG class / MRG compound
arg_tab <- fread(file.path(opt$median_dir, "TABLE_ARG_substrate.csv"), select = c("ARG", "Drug_class"))
mrg_tab <- fread(file.path(opt$median_dir, "TABLE_MRG_substrate.csv"), select = c("Target", "Compound_single"))
no_names <- pairs[is.na(ARG), .N]   # couples absent from their genome's file: no random gene could be drawn
pairs <- merge(pairs, arg_tab, by = "ARG", all.x = TRUE)
pairs <- merge(pairs, mrg_tab, by.x = "MRG", by.y = "Target", all.x = TRUE)
setnames(pairs, c("Drug_class", "Compound_single"), c("ARG_Class", "MRG_Class"))
if (nrow(pairs) != n0) stop("Row count changed when joining the ARG / MRG class tables", call. = FALSE)
if (pairs[!is.na(ARG) & (is.na(ARG_Class) | is.na(MRG_Class)), .N] > 0)
  stop("Pairs without ARG class or MRG compound: both are single in this set, so this should not happen", call. = FALSE)

pairs[, ARG_copy := paste(Genome, ARG_gene_id, sep = "|")]
pairs[, `:=`(n_random = if (opt$median_by == "couple") n_random_couple else n_random_arg_copy,
             Random_median = if (opt$median_by == "couple") Random_median_couple else Random_median_arg_copy)]
pairs[is.na(n_random), n_random := 0L]

# Self-check on the full set, before anything is left out: the ARG-SCG classification of these couples
# must reproduce the chi-square tables of the 19 Oct run.
chi_A <- fread(file.path(opt$median_dir, "CHI2_MEDIAN_A_Global_test.csv"))
chi_B <- fread(file.path(opt$median_dir, "CHI2_MEDIAN_B_by_ARG_Class.csv"))
chi_C <- fread(file.path(opt$median_dir, "CHI2_MEDIAN_C_by_MRG_Class.csv"))
chk(c(nrow(pairs), sum(pairs$below_scg)), c(chi_A$Pairs_tested, chi_A$Below_observed), "global pairs / below vs CHI2_MEDIAN_A")
if (no_names == 0L) {
  for (lv in list(list(chi_B, "ARG_Class", "B"), list(chi_C, "MRG_Class", "C"))) {
    mine <- pairs[, .(n = .N, b = sum(below_scg)), by = c(Group = lv[[2]])][order(Group)]
    ref <- lv[[1]][, .(Group = get(lv[[2]]), n = Pairs_tested, b = Below_observed)][order(Group)]
    chk(c(nrow(mine), mine$n, mine$b), c(nrow(ref), ref$n, ref$b), paste("pairs / below per group vs CHI2_MEDIAN", lv[[3]]))
  }
  say("Self-check passed: global, ARG class and MRG compound counts of the couples identical to the chi-square tables")
} else {
  say("WARNING: ", no_names, " couples have no random gene: ARG class / MRG compound self-check skipped")
}

# Couples left out: no random gene, or fewer than --min_random
excl <- pairs[n_random < opt$min_random, .(Genome, ARG_gene_id, Target_gene_id, ARG_MRG_distance, n_random)]
fwrite(excl, out("RANDOM_excluded_couples.csv"))
n_excl <- nrow(excl)
n_before_excl <- nrow(pairs)
pairs <- pairs[n_random >= opt$min_random]
say("Couples left out (fewer than ", opt$min_random, " random genes): ", big(n_excl), " of ", big(n_before_excl))
if (nrow(pairs) == 0) stop("No couple left", call. = FALSE)

pairs[, below := as.integer(ARG_MRG_distance < Random_median)]   # equal counts as above
n_ties <- pairs[ARG_MRG_distance == Random_median, .N]
pairs[, Class_random := fifelse(ARG_MRG_distance < Random_median, "below", fifelse(ARG_MRG_distance > Random_median, "above", "equal"))]

sp_cols <- intersect(c("Genome", "Species", "Is_sp_unclassified"), names(fread(opt$species, nrows = 0)))
if (!all(c("Genome", "Species") %in% sp_cols)) stop("--species needs the columns Genome and Species", call. = FALSE)
sp <- fread(opt$species, select = sp_cols)
if (!"Is_sp_unclassified" %in% names(sp)) sp[, Is_sp_unclassified := FALSE]
n1 <- nrow(pairs)
pairs <- merge(pairs, sp, by = "Genome", all.x = TRUE)
if (pairs[is.na(Species), .N] > 0) stop(pairs[is.na(Species), uniqueN(Genome)], " genomes have no species", call. = FALSE)
if (nrow(pairs) != n1) stop("Row count changed during the joins", call. = FALSE)

# Placeholder taxa: left out here, after the checks above (which need the full set).
left_out <- NULL
if (opt$placeholders == "drop") {
  left_out <- list(species = pairs[Is_sp_unclassified == TRUE, uniqueN(Species)], genomes = pairs[Is_sp_unclassified == TRUE, uniqueN(Genome)],
                   pairs = pairs[Is_sp_unclassified == TRUE, .N], species_total = uniqueN(pairs$Species),
                   genomes_total = uniqueN(pairs$Genome), pairs_total = nrow(pairs))
  pairs <- pairs[Is_sp_unclassified == FALSE]
  say("Placeholder taxa left out: ", left_out$species, " taxa, ", left_out$genomes, " genomes, ", big(left_out$pairs), " distances. Kept: ",
      big(nrow(pairs)), " distances, ", big(uniqueN(pairs$Genome)), " genomes, ", big(uniqueN(pairs$Species)), " species")
}

# Classified couples and the contrast with the ARG-SCG reference, on the couples actually modelled
fwrite(pairs[, .(Genome, Species, ARG_gene_id, Target_gene_id, ARG, MRG, ARG_Class, MRG_Class, ARG_MRG_distance,
                 n_random, Random_median, Ratio_to_median = fifelse(Random_median > 0, ARG_MRG_distance / Random_median, NA_real_),
                 Class_random, Class_scg = fifelse(below_scg == 1L, "below", "above"))],
       out("PAIRS_classified_random.csv.gz"))
conc <- pairs[, .N, by = .(Class_scg = fifelse(below_scg == 1L, "below", "above"), Class_random = fifelse(below == 1L, "below", "above"))]
setorder(conc, Class_scg, Class_random)
fwrite(conc, out("COMPARISON_scg_vs_random_classes.csv"))
pct_scg <- 100 * mean(pairs$below_scg); pct_rnd <- 100 * mean(pairs$below)
say("Share below the median: ARG-SCG reference ", round(pct_scg, 2), " %; random genes ", round(pct_rnd, 2), " %; ties with the random median: ", n_ties)

n_rand_max <- max(pairs$n_random_couple)   # random genes drawn per couple (all of them unless the contig is small)
pairs <- pairs[, .(Species, Genome, ARG_copy, ARG_Class, MRG_Class, below, below_scg, Unresolved = Is_sp_unclassified)]
say("Pairs: ", big(nrow(pairs)), "; ARG copies: ", big(uniqueN(pairs$ARG_copy)),
    "; genomes: ", big(uniqueN(pairs$Genome)), "; species: ", big(uniqueN(pairs$Species)),
    "; below: ", big(sum(pairs$below)))

# Chi-square (no random effect) on the same couples, for the comparison columns
chi_A <- chi_tab(pairs, character(0)); chi_B <- chi_tab(pairs, "ARG_Class"); chi_C <- chi_tab(pairs, "MRG_Class")

# ---------------------------------------------------------------------------
# 3. A. Global
# ---------------------------------------------------------------------------
say("A. Global: three models")
fits_A <- lapply(names(LEVELS), function(mn) { say("  ", mn); fit_glmm(pairs, mn, lrt = TRUE) })
names(fits_A) <- names(LEVELS)
glob <- rbindlist(fits_A, fill = TRUE)
chi_row <- chi_A[, .(Model = "Chi2 (no random effect)", Random_effects = "none",
                     Pairs = Pairs_tested, ARG_copies = Number_of_ARG_copies, Genomes = Number_of_genomes,
                     Species = uniqueN(pairs$Species), Percent_below_observed = Percent_below,
                     z = NA_real_, p_chi2 = p_chi2,
                     Prob_typical = Percent_below / 100,
                     Prob_typical_CI95_low = Percent_below_CI95_low / 100,
                     Prob_typical_CI95_high = Percent_below_CI95_high / 100)]
glob <- rbind(chi_row, glob, fill = TRUE)
fwrite(glob, out("GLMM_A_Global.csv"))
print(glob[, .(Model, Percent_below_observed, Logit_intercept, SE, p_chi2, p_Wald, p_LRT, Prob_typical,
               Prob_marginal, SD_species, SD_genome, SD_ARG_copy, Hessian_PD)])

# Species random effects of M1 (conditional modes) next to the observed share per species
m1 <- attr(fits_A$M1_species, "model")
re1 <- as.data.table(as.data.frame(ranef(m1)))[, .(Species = as.character(grp), RE_logit = condval, RE_SD = condsd)]
spc <- pairs[, .(Genomes = uniqueN(Genome), Pairs = .N, Below = sum(below)), by = Species]
spc[, Percent_below_observed := 100 * Below / Pairs]
spc <- merge(spc, re1, by = "Species")
b1 <- fits_A$M1_species$Logit_intercept
spc[, Prob_species_predicted := plogis(b1 + RE_logit)]
setorder(spc, -Pairs)
fwrite(spc, out("GLMM_species_random_effects_M1.csv"))

if (!opt$skip_bernoulli_check) {
  say("Check: M1 on one Bernoulli row per distance")
  mb <- glmmTMB(below ~ 1 + (1 | Species), family = binomial, data = pairs, control = CTL)
  d_b <- abs(fixef(mb)$cond[["(Intercept)"]] - b1)
  say("  intercept Bernoulli vs aggregated: difference ", format(d_b, digits = 3))
  if (d_b > 1e-3) stop("Aggregated and Bernoulli fits disagree", call. = FALSE)
  rm(mb); invisible(gc())
}

# Same global M1 with the ARG-SCG reference (below_scg) on the SAME couples: the contrast of the two nulls
say("Reference: M1 with the ARG-SCG median on the same couples")
ref_scg <- {
  p2 <- copy(pairs)[, below := below_scg]
  r <- fit_glmm(p2, "M1_species", lrt = FALSE); attr(r, "model") <- NULL
  cbind(Reference = "ARG-SCG median (same couples)", r)
}
ref_rnd <- cbind(Reference = paste0("Random genes median (", opt$median_by, ")"),
                 { r <- copy(glob[Model == "M1_species"]); r })
fwrite(rbind(ref_scg, ref_rnd, fill = TRUE), out("GLMM_A_M1_scg_vs_random_reference.csv"))

# ---------------------------------------------------------------------------
# 3b. Species with few genomes: how many species / genomes / distances would a
#     minimum number of genomes per species remove? Nothing is removed in the
#     models above; M1 is refitted on the species that would be kept.
# ---------------------------------------------------------------------------
say("3b. Species with few genomes")
sp_g <- pairs[, .(Genomes = uniqueN(Genome), Pairs = .N), by = Species]
sp_g[, Bin := cut(Genomes, c(0, 1, 2, 4, 9, 49, Inf), labels = c("1", "2", "3-4", "5-9", "10-49", ">=50"))]
sp_bins <- sp_g[, .(N_species = .N, N_genomes = sum(Genomes), N_pairs = sum(Pairs)), by = Bin][order(Bin)]
setnames(sp_bins, "Bin", "Genomes_per_species")
fwrite(sp_bins, out("GLMM_species_by_genome_count.csv"))

n_genomes_all <- uniqueN(pairs$Genome)
few <- rbindlist(lapply(c(1L, 2L, 3L, 5L, 10L), function(k) {
  keep <- sp_g[Genomes >= k, Species]
  d <- pairs[Species %in% keep]
  r <- fit_glmm(d, "M1_species", lrt = FALSE)
  data.table(Min_genomes_per_species = k,
             Species_removed = nrow(sp_g) - length(keep), Species_kept = length(keep),
             Genomes_removed = n_genomes_all - uniqueN(d$Genome), Genomes_kept = uniqueN(d$Genome),
             Pairs_removed = nrow(pairs) - nrow(d), Pairs_kept = nrow(d),
             r[, .(Percent_below_observed, Logit_intercept, Prob_typical, Prob_typical_CI95_low,
                   Prob_typical_CI95_high, Prob_marginal, p_Wald, SD_species)])
}))
few[, Pct_genomes_removed := 100 * Genomes_removed / n_genomes_all]
few[, Pct_pairs_removed := 100 * Pairs_removed / nrow(pairs)]
fwrite(few, out("GLMM_species_few_genomes.csv"))
if (abs(few[Min_genomes_per_species == 1L, Logit_intercept] - b1) > 1e-6)
  stop("M1 refitted on all species differs from M1 of section 3", call. = FALSE)
print(few[, .(Min_genomes_per_species, Species_removed, Genomes_removed, Pct_genomes_removed,
              Pairs_removed, Percent_below_observed, Prob_typical, p_Wald)])

# ---------------------------------------------------------------------------
# 3c. Sensitivity: named species only (only with --placeholders keep)
# ---------------------------------------------------------------------------
sens <- NULL
if (opt$placeholders == "keep" && any(pairs$Unresolved)) {
  say("3c. Sensitivity: named species only")
  dn <- pairs[Unresolved == FALSE]
  sens <- rbindlist(lapply(names(LEVELS), function(mn) { say("  ", mn); r <- fit_glmm(dn, mn, lrt = TRUE); attr(r, "model") <- NULL; r }), fill = TRUE)
  sens[, `:=`(Placeholder_species_left_out = uniqueN(pairs$Species) - uniqueN(dn$Species),
              Genomes_left_out = uniqueN(pairs$Genome) - uniqueN(dn$Genome),
              Pairs_left_out = nrow(pairs) - nrow(dn))]
  fwrite(sens, out("GLMM_A_Global_named_species_only.csv"))
  print(sens[, .(Model, Species, Genomes, Pairs, Percent_below_observed, Logit_intercept, p_Wald, Prob_typical, SD_species)])
}

# ---------------------------------------------------------------------------
# 4. B / C. One model per ARG class / MRG compound
# ---------------------------------------------------------------------------
fit_groups <- function(by, label) {
  say(label, ": ", uniqueN(pairs[[by]]), " groups")
  grp <- sort(unique(pairs[[by]]))
  one <- function(g) {
    d <- pairs[get(by) == g]
    rows <- lapply(names(LEVELS), function(mn) {
      if (uniqueN(d$Species) < opt$min_species) {
        return(data.table(Model = mn, Random_effects = LEVELS[[mn]]$label, Pairs = nrow(d),
                          ARG_copies = uniqueN(d$ARG_copy), Genomes = uniqueN(d$Genome),
                          Species = uniqueN(d$Species), Percent_below_observed = 100 * mean(d$below),
                          Note = paste("not fitted: fewer than", opt$min_species, "species")))
      }
      # an error outside the optimiser must not take the whole group (nor the job) down: it is kept in Note
      r <- tryCatch({ r <- fit_glmm(d, mn, lrt = FALSE); attr(r, "model") <- NULL; r },
        error = function(e) {
          say("  fit error in group '", g, "', ", mn, ": ", conditionMessage(e))
          data.table(Model = mn, Random_effects = LEVELS[[mn]]$label, Pairs = nrow(d),
                     ARG_copies = uniqueN(d$ARG_copy), Genomes = uniqueN(d$Genome),
                     Species = uniqueN(d$Species), Percent_below_observed = 100 * mean(d$below),
                     Note = paste("fit failed:", conditionMessage(e)))
        })
      r
    })
    cbind(Group = g, rbindlist(rows, fill = TRUE))
  }
  r <- rbindlist(mclapply(grp, one, mc.cores = n_cores), fill = TRUE)
  r[, p_Wald_BH := p.adjust(p_Wald, method = "BH"), by = Model]
  r[, Direction := fifelse(is.na(p_Wald_BH) | p_Wald_BH > opt$alpha, "not significant",
                   fifelse(Logit_intercept > 0, "MRG closer", "MRG farther"))]
  r[is.na(p_Wald), Direction := "not fitted"]
  r
}
join_chi <- function(r, chi, col) {
  ch <- chi[, .(Group = get(col), Chi2_Percent_below = Percent_below,
                Chi2_CI95_low = Percent_below_CI95_low, Chi2_CI95_high = Percent_below_CI95_high,
                Chi2_p_BH = p_chi2_BH, Chi2_Direction = Direction)]
  merge(r, ch, by = "Group", all.x = TRUE, sort = FALSE)
}
B <- join_chi(fit_groups("ARG_Class", "B. Per ARG class"), chi_B, "ARG_Class")
C <- join_chi(fit_groups("MRG_Class", "C. Per MRG compound"), chi_C, "MRG_Class")
setorder(B, Model, -Percent_below_observed); setorder(C, Model, -Percent_below_observed)
setnames(B, "Group", "ARG_Class"); setnames(C, "Group", "MRG_Class")
fwrite(B, out("GLMM_B_by_ARG_Class.csv"))
fwrite(C, out("GLMM_C_by_MRG_Class.csv"))
for (x in list(list(B, "ARG class"), list(C, "MRG compound"))) {
  say(x[[2]], ": significant (BH <= ", opt$alpha, ") per model")
  print(dcast(x[[1]][, .N, by = .(Model, Direction)], Model ~ Direction, value.var = "N", fill = 0L))
}

# Groups not fitted (fewer than --min_species species): what is left out of levels B / C
lvl <- list(list("ARG class", "ARG_Class", B), list("MRG compound", "MRG_Class", C))
nf <- rbindlist(lapply(lvl, function(x) {
  x[[3]][Model == "M1_species" & grepl("^not fitted", Note),
         .(Level = x[[1]], Group = get(x[[2]]), Species, Genomes, Pairs)]
}))
setorder(nf, Level, -Pairs)
fwrite(nf, out("GLMM_groups_not_fitted.csv"))
nf_sum <- rbindlist(lapply(lvl, function(x) {
  g <- x[[3]][Model == "M1_species" & grepl("^not fitted", Note), get(x[[2]])]
  bad <- pairs[get(x[[2]]) %in% g]; good <- pairs[!get(x[[2]]) %in% g]
  data.table(Level = x[[1]], Groups_total = x[[3]][Model == "M1_species", .N], Groups_not_fitted = length(g),
             Pairs_not_fitted = nrow(bad), Genomes_in_those_groups = uniqueN(bad$Genome),
             Genomes_left_out_of_the_level = length(setdiff(unique(bad$Genome), unique(good$Genome))))
}))
nf_sum[, Pct_pairs_not_fitted := 100 * Pairs_not_fitted / nrow(pairs)]
fwrite(nf_sum, out("GLMM_groups_not_fitted_summary.csv"))
print(nf_sum)

# ---------------------------------------------------------------------------
# 5. Plots
# ---------------------------------------------------------------------------
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"; GRID <- "#e1e0d9"; SURFACE <- "#fcfcfb"
COL <- c("Chi2 (no random effect)" = MUTED, "M1_species" = "#2a78d6",
         "M2_species_genome" = "#1f9d8a", "M3_species_genome_copy" = "#eb6834")
LAB <- c("Chi2 (no random effect)" = "Chi-square (no random effect)", "M1_species" = "M1: species",
         "M2_species_genome" = "M2: species + genome", "M3_species_genome_copy" = "M3: species + genome + ARG copy")
theme_viz <- function() {
  theme_minimal(base_size = 11) +
    theme(plot.background = element_rect(fill = SURFACE, colour = NA),
          panel.background = element_rect(fill = SURFACE, colour = NA),
          panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
          panel.grid.minor = element_blank(),
          axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
          plot.title = element_text(colour = INK, face = "bold"),
          plot.subtitle = element_text(colour = INK2),
          plot.caption = element_text(colour = INK2, hjust = 0, size = 9.5, lineheight = 1.1),
          plot.title.position = "plot", plot.caption.position = "plot",
          legend.position = "bottom")
}
fill_model <- scale_colour_manual(values = COL, labels = LAB, name = NULL)
ref_lab <- if (opt$median_by == "couple") paste0("median of ", n_rand_max, " random genes of the couple's contig") else "median of the random genes of the ARG copy"

# A. global forest: typical-species probability
ga <- copy(glob)
ga[, Model := factor(Model, levels = rev(names(COL)))]
pA <- ggplot(ga, aes(Prob_typical * 100, Model, colour = Model)) +
  geom_vline(xintercept = 50, linetype = "dotted", colour = INK2) +
  geom_errorbar(aes(xmin = Prob_typical_CI95_low * 100, xmax = Prob_typical_CI95_high * 100), orientation = "y", width = 0.2, linewidth = 0.6) +
  geom_point(size = 3) +
  scale_y_discrete(labels = LAB) + fill_model + guides(colour = "none") +
  labs(x = "% of ARG-MRG distances below the median distance to random genes (95% CI)", y = NULL,
       title = "Global: share of ARG-MRG distances below the random-gene median",
       subtitle = paste0("GLMM: typical species (random effect = 0); chi-square: pooled share of the ", big(nrow(pairs)), " distances"),
       caption = paste0("Reference: ", ref_lab, ". Dotted line: 50% (MRGs placed like random genes).\nGLMM Wald test of intercept = 0: M1 p = ",
                        format(signif(glob[Model == "M1_species", p_Wald], 2), scientific = TRUE),
                        "; M3 p = ", format(signif(glob[Model == "M3_species_genome_copy", p_Wald], 2), scientific = TRUE), ".")) +
  theme_viz()
ggsave(out("PLOT_GLMM_A_Global.png"), pA, width = 9, height = 4, dpi = 200)

# B / C. per group: observed pooled share (chi-square) next to the GLMM typical-species estimate
forest <- function(dt, col, title, file, h) {
  d <- merge(dt[, .(Group = get(col), Model, lo = Prob_typical_CI95_low, hi = Prob_typical_CI95_high, Prob_typical)],
             unique(dt[, .(Group = get(col), Chi2_Percent_below, Chi2_CI95_low, Chi2_CI95_high)]), by = "Group")
  chi <- unique(d[, .(Group, Prob_typical = Chi2_Percent_below / 100, lo = Chi2_CI95_low / 100,
                      hi = Chi2_CI95_high / 100)])[, Model := "Chi2 (no random effect)"]
  d <- rbind(chi, d[, .(Group, Model, Prob_typical, lo, hi)])
  d <- d[!is.na(Prob_typical)]
  ord <- chi[order(Prob_typical), Group]
  d[, Group := factor(Group, levels = ord)]
  d[, Model := factor(Model, levels = names(COL))]
  p <- ggplot(d, aes(Prob_typical * 100, Group, colour = Model)) +
    geom_vline(xintercept = 50, linetype = "dotted", colour = INK2) +
    geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), orientation = "y", width = 0, linewidth = 0.5,
                  position = position_dodge(width = 0.7)) +
    geom_point(size = 1.8, position = position_dodge(width = 0.7)) +
    fill_model +
    labs(x = "% of distances below the random-gene median (95% CI)", y = NULL, title = title,
         subtitle = "One model per group; GLMM point = typical species. Groups ordered by the chi-square share",
         caption = paste0("Groups with fewer than ", opt$min_species, " species are not fitted (chi-square only). Dotted line: 50%.")) +
    theme_viz()
  ggsave(out(file), p, width = 10, height = h, dpi = 200)
}
forest(B, "ARG_Class", "Per ARG class", "PLOT_GLMM_B_ARG_Class.png", 7)
forest(C, "MRG_Class", "Per MRG compound", "PLOT_GLMM_C_MRG_Class.png", 10)

# D. species random effects of M1
sd1 <- fits_A$M1_species$SD_species
lab_sp <- spc[order(-Pairs)][1:6, Species]
spc[, lo := plogis(b1 + RE_logit - 1.96 * RE_SD)]; spc[, hi := plogis(b1 + RE_logit + 1.96 * RE_SD)]
spc[, Species_f := factor(Species, levels = spc[order(Prob_species_predicted), Species])]
pD <- ggplot(spc, aes(Species_f, Prob_species_predicted * 100)) +
  geom_hline(yintercept = 50, linetype = "dotted", colour = INK2) +
  geom_hline(yintercept = plogis(b1) * 100, colour = "#2a78d6", linewidth = 0.5) +
  geom_linerange(aes(ymin = lo * 100, ymax = hi * 100), colour = MUTED, linewidth = 0.25, alpha = 0.6) +
  geom_point(aes(size = Pairs), colour = "#2a78d6", alpha = 0.7) +
  geom_text_repel(data = spc[Species %in% lab_sp], aes(label = Species), colour = INK, size = 3,
                  min.segment.length = 0, nudge_y = 8, max.overlaps = Inf) +
  scale_size_area(max_size = 5, labels = big, name = "ARG-MRG distances") +
  labs(x = paste0("Species (", nrow(spc), "), ordered by predicted share"),
       y = "Predicted % below the random-gene median (M1)", title = "Species differ in how close MRGs sit to ARGs",
       subtitle = paste0("M1 random intercepts: SD = ", signif(sd1, 3), " on the logit scale; line = typical species; bars: 95% interval"),
       caption = "Labelled: the six species with the most distances. Dotted line: 50%.") +
  theme_viz() + theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank(), legend.position = "right")
ggsave(out("PLOT_GLMM_D_species_random_effects.png"), pD, width = 10, height = 5, dpi = 200)

# ---------------------------------------------------------------------------
# 6. README
# ---------------------------------------------------------------------------
fr <- function(x, d = 2) if (is.na(x)) "-" else sub(".", ",", formatC(x, format = "f", digits = d), fixed = TRUE)
pc <- function(x, d = 1) if (is.na(x)) "-" else paste0(fr(100 * x, d), " %")
nb <- function(x) format(x, big.mark = " ", scientific = FALSE, trim = TRUE)
wr <- function(..., indent = 0, exdent = 0) strwrap(paste0(...), width = 104, indent = indent, exdent = exdent)
SUP <- c("⁰", "¹", "²", "³", "⁴", "⁵", "⁶", "⁷", "⁸", "⁹")
pf <- function(p) {
  if (is.na(p)) return("-")
  if (p <= 0) return("< 10⁻³⁰⁰")
  e <- floor(log10(p))
  s <- vapply(strsplit(as.character(abs(e)), "")[[1]], function(ch) SUP[as.integer(ch) + 1L], "")
  paste0(fr(p / 10^e, 1), "·10", if (e < 0) "⁻" else "", paste(s, collapse = ""))
}
M <- names(LEVELS)
G <- function(m, col) glob[Model == m][[col]]
top_sp <- spc[which.max(Pairs)]
dir_txt <- function(tb, m) {
  d <- tb[Model == m, Direction]
  sprintf("%d plus proches, %d plus loin, %d non significatifs, %d non ajustés",
          sum(d == "MRG closer"), sum(d == "MRG farther"), sum(d == "not significant"), sum(d == "not fitted"))
}
sc <- ref_scg
med_txt <- if (opt$median_by == "couple") {
  paste0("la médiane des distances ARG – gènes tirés au hasard POUR CE COUPLE (", n_rand_max, " gènes par couple ; sous H0 la part sous la médiane vaut 50 %, à environ 1 point près)")
} else {
  "la médiane des distances ARG – gènes tirés au hasard poolées sur tous les couples de la copie d'ARG (une référence par copie d'ARG)"
}

writeLines(c(
  "GLMM BINOMIAL SUR LA MÉDIANE DES GÈNES AU HASARD, ESPÈCE EN EFFET ALÉATOIRE (jeu single-substrate)",
  "=================================================================================================",
  paste0("Généré le ", format(Sys.Date()), " par :"),
  "  /mnt/projects_tn03/these_emilie/snakemake/scripts/blast_glmm_median_species_random_genes_single_substrate_60k.R",
  "",
  "Commande utilisée pour ce dossier :",
  "  Rscript /mnt/projects_tn03/these_emilie/snakemake/scripts/blast_glmm_median_species_random_genes_single_substrate_60k.R \\",
  paste0("    --median_dir ", normalizePath(opt$median_dir), " \\"),
  paste0("    --random_dir ", normalizePath(opt$random_dir), " \\"),
  paste0("    --species    ", normalizePath(opt$species), " \\"),
  paste0("    --median_by  ", opt$median_by, " --min_random ", opt$min_random, " \\"),
  paste0("    --placeholders ", opt$placeholders, " \\"),
  paste0("    --output_dir ", normalizePath(opt$output_dir)),
  "",
  "",
  "1. QUESTION ET DONNÉES",
  "----------------------",
  "Question : une distance ARG–MRG est-elle plus courte que celle d'un gène quelconque du même contig ?",
  "Même démarche que le GLMM sur la médiane ARG–SCG (dossier glmm_median_species_ncbi_named_single_substrate_20261207,",
  "dont README_GLMM.txt explique M1 / M2 / M3, Prob_typical / Prob_marginal et l'ICC) ; seule la RÉFÉRENCE change :",
  "",
  wr("  Référence = ", med_txt, "."),
  "",
  wr("Tirage (random_gene_distances_60k.R) : pour chaque couple ARG–MRG, ", n_rand_max, " gènes du contig du couple, sans remise,",
     " hors l'ARG et le MRG du couple. Distance ARG–gène calculée comme la distance ARG–MRG (fin du gène 1 au début du gène 2,",
     " enroulement à l'origine, 0 si chevauchement ; arc le plus court sur un réplicon fermé, écart direct sur un contig linéaire)."),
  "Réponse : 1 = distance ARG–MRG sous la médiane de la référence ; 0 = au-dessus ; égalité comptée « au-dessus ».",
  "",
  paste0("  ", nb(uniqueN(pairs$Species)), " espèces ; ", nb(uniqueN(pairs$Genome)), " génomes ; ",
         nb(uniqueN(pairs$ARG_copy)), " copies d'ARG ; ", nb(nrow(pairs)), " distances ARG–MRG"),
  wr("  Couples écartés faute de gènes au hasard (moins de ", opt$min_random, " gène(s), RANDOM_excluded_couples.csv) : ",
     nb(n_excl), " sur ", nb(n_before_excl), " ; égalités avec la médiane (comptées « au-dessus ») : ", nb(n_ties), "."),
  "Aucun filtre dans ce script : les mêmes couples que le GLMM ARG–SCG (PAIRS_classified.csv.gz, single-substrate « both_single »).",
  "Vérifié avant tout retrait : sur ces couples, la classification ARG–SCG redonne exactement les effectifs",
  "CHI2_MEDIAN_A / B / C (le script s'arrête sinon), et la distance de chaque couple est identique dans les fichiers",
  "de distances au hasard.",
  if (opt$placeholders == "drop") wr("Comme dans le GLMM ARG–SCG, les génomes de taxons provisoires NCBI (« Xxx sp. ... », « uncultured ... ») sont exclus",
     " de tous les modèles (--placeholders drop) : ", nb(left_out$genomes), " génomes sur ", nb(left_out$genomes_total),
     " et ", nb(left_out$pairs), " distances sur ", nb(left_out$pairs_total), ". Les colonnes Chi2_* et la ligne khi2 sont recalculées",
     " sur le jeu restant."),
  "",
  "",
  "2. CE QUI CHANGE PAR RAPPORT À LA RÉFÉRENCE ARG–SCG (COMPARISON_scg_vs_random_classes.csv, GLMM_A_M1_scg_vs_random_reference.csv)",
  "---------------------------------------------------------------------------------------------------------------------------",
  paste0("Sur les mêmes ", nb(nrow(pairs)), " couples : ", pc(pct_scg / 100), " des distances ARG–MRG sont sous la médiane ARG–SCG de leur copie,"),
  paste0("et ", pc(pct_rnd / 100), " sous la médiane des gènes au hasard."),
  "",
  "  Référence                    M1 : b0 (logit)    p Wald     Espèce typique (IC95)",
  sprintf("  %-27s  %14s  %9s     %s", "ARG–SCG (mêmes couples)", fr(sc$Logit_intercept, 3), pf(sc$p_Wald),
          paste0(pc(sc$Prob_typical), " (", fr(100 * sc$Prob_typical_CI95_low), "–", fr(100 * sc$Prob_typical_CI95_high), ")")),
  sprintf("  %-27s  %14s  %9s     %s", paste0("Gènes au hasard (", opt$median_by, ")"), fr(G("M1_species", "Logit_intercept"), 3),
          pf(G("M1_species", "p_Wald")),
          paste0(pc(G("M1_species", "Prob_typical")), " (", fr(100 * G("M1_species", "Prob_typical_CI95_low")), "–",
                 fr(100 * G("M1_species", "Prob_typical_CI95_high")), ")")),
  "",
  wr("Les SCG sont des gènes conservés, répartis de façon particulière sur le chromosome (souvent près de l'origine, gènes",
     " ribosomiques) ; les gènes tirés au hasard représentent le fond du contig. Si les deux références donnent la même",
     " conclusion, la proximité ARG–MRG ne dépend pas de ce choix de fond."),
  "",
  "",
  "3. RÉSULTATS GLOBAUX (GLMM_A_Global.csv)",
  "----------------------------------------",
  paste0("Khi2 sans effet aléatoire : ", pc(G("Chi2 (no random effect)", "Prob_typical")), " sous la médiane (IC95 ",
         fr(100 * G("Chi2 (no random effect)", "Prob_typical_CI95_low")), "–",
         fr(100 * G("Chi2 (no random effect)", "Prob_typical_CI95_high")), " %)."),
  "",
  "  Modèle   b0 (logit)     SE   odds ratio   p Wald / p LRT",
  vapply(M, function(m) paste0("  ", substr(m, 1, 2), "      ", sprintf("%9s  %7s  %9s", fr(G(m, "Logit_intercept"), 3),
         fr(G(m, "SE"), 3), fr(G(m, "Odds_ratio"), 2)), "     ", pf(G(m, "p_Wald")), " / ", pf(G(m, "p_LRT"))), ""),
  "",
  "  Modèle   Espèce typique (IC95)             Moyenne sur les espèces (IC95)",
  vapply(M, function(m) paste0("  ", substr(m, 1, 2), "      ",
         sprintf("%-37s", paste0(pc(G(m, "Prob_typical")), " (", fr(100 * G(m, "Prob_typical_CI95_low")), "–",
                                 fr(100 * G(m, "Prob_typical_CI95_high")), ")")),
         pc(G(m, "Prob_marginal")), " (", fr(100 * G(m, "Prob_marginal_CI95_low")), "–",
         fr(100 * G(m, "Prob_marginal_CI95_high")), ")"), ""),
  "",
  "H0 : b0 = 0, soit 50 % sous la médiane pour l'espèce typique. b0 > 0 : MRG plus près de l'ARG qu'un gène au hasard du contig.",
  paste0("Espèce la plus représentée : ", top_sp$Species, " (", pc(top_sp$Pairs / nrow(pairs), 0), " des distances, ",
         pc(top_sp$Percent_below_observed / 100), " sous la médiane). ", spc[Percent_below_observed > 50, .N], " espèces sur ", nrow(spc),
         " ont plus de 50 % de distances sous la médiane."),
  "",
  "Classes d'ARG et composés de MRG (GLMM_B_by_ARG_Class.csv, GLMM_C_by_MRG_Class.csv), BH au sein de chaque modèle :",
  vapply(M, function(m) paste0("  ", substr(m, 1, 2), "  ARG : ", dir_txt(B, m), "   |   MRG : ", dir_txt(C, m)), ""),
  "",
  "ICC (part de variance latente attribuée à chaque niveau) :",
  paste0("  M1 : espèce ", pc(G("M1_species", "ICC_species"), 0), " ; M3 : espèce ", pc(G("M3_species_genome_copy", "ICC_species"), 0),
         ", génome ", pc(G("M3_species_genome_copy", "ICC_genome"), 0), ", copie d'ARG ", pc(G("M3_species_genome_copy", "ICC_ARG_copy"), 0),
         " (sigma_espèce M1 = ", fr(G("M1_species", "SD_species")), ")."),
  "",
  "",
  "4. ESPÈCES AVEC PEU DE GÉNOMES (GLMM_species_by_genome_count.csv, GLMM_species_few_genomes.csv)",
  "----------------------------------------------------------------------------------------------",
  "Aucun retrait dans les résultats principaux ; ce que retirerait un minimum de génomes par espèce :",
  "    k  Espèces retirées  Génomes retirés (%)   Distances retirées (%)   M1 : espèce typique   p Wald",
  vapply(seq_len(nrow(few)), function(i) paste0(
    sprintf("  %3s  %7s / %-5s  %9s (%5s)   %12s (%5s)   ", few$Min_genomes_per_species[i],
            nb(few$Species_removed[i]), nb(nrow(sp_g)), nb(few$Genomes_removed[i]),
            paste0(fr(few$Pct_genomes_removed[i]), "%"), nb(few$Pairs_removed[i]), paste0(fr(few$Pct_pairs_removed[i]), "%")),
    sprintf("%-19s", pc(few$Prob_typical[i])), "   ", pf(few$p_Wald[i])), ""),
  "  (k = 1 : aucun retrait, c'est M1 de la section 3.)",
  "",
  "",
  if (!is.null(sens)) c(
    "5. TAXONS PROVISOIRES : SENSIBILITÉ (GLMM_A_Global_named_species_only.csv)",
    "-------------------------------------------------------------------------",
    wr("Analyse principale : les taxons provisoires (« sp. », « uncultured ») restent des unités séparées. Refait sans eux (",
       nb(sens$Placeholder_species_left_out[1]), " taxons, ", nb(sens$Genomes_left_out[1]), " génomes, ",
       nb(sens$Pairs_left_out[1]), " distances) :"),
    "",
    "  Modèle   Espèces  Génomes  Distances   b0 (logit)       p (Wald)   Espèce typique (IC95)    sigma_esp.",
    vapply(seq_len(nrow(sens)), function(i) sprintf("  %-7s %8s %8s %10s   %9s   %9s   %-22s %9s", substr(sens$Model[i], 1, 2),
           nb(sens$Species[i]), nb(sens$Genomes[i]), nb(sens$Pairs[i]), fr(sens$Logit_intercept[i], 3), pf(sens$p_Wald[i]),
           paste0(pc(sens$Prob_typical[i]), " (", fr(100 * sens$Prob_typical_CI95_low[i]), "–", fr(100 * sens$Prob_typical_CI95_high[i]), ")"),
           fr(sens$SD_species[i])), ""),
    "", ""),
  "GROUPES NON AJUSTÉS (classes d'ARG / composés de MRG ; GLMM_groups_not_fitted*.csv)",
  "-----------------------------------------------------------------------------------",
  wr("Un groupe n'est ajusté que s'il compte au moins ", opt$min_species, " espèces (--min_species) ; sinon il n'a que la ligne du khi2."),
  vapply(seq_len(nrow(nf_sum)), function(i) paste(wr("  ", nf_sum$Level[i], " : ", nf_sum$Groups_not_fitted[i], " groupe(s) sur ",
         nf_sum$Groups_total[i], " non ajusté(s) ; ", nb(nf_sum$Pairs_not_fitted[i]), " distances (",
         fr(nf_sum$Pct_pairs_not_fitted[i]), " %) ; ", nb(nf_sum$Genomes_in_those_groups[i]), " génomes concernés dont ",
         nb(nf_sum$Genomes_left_out_of_the_level[i]), " absents de tous les groupes ajustés de ce niveau.",
         indent = 2, exdent = 4), collapse = "\n"), ""),
  "",
  "",
  "LIMITES",
  "-------",
  "  - Quelques dizaines de gènes tirés au hasard donnent une médiane bruitée : la classification d'un couple dépend un peu du tirage",
  "    (graine fixée par génome, résultat reproductible). Ce bruit est symétrique et ne biaise pas H0 en mode « couple » ;",
  "    --median_by arg_copy donne une référence plus stable (plus de gènes par copie d'ARG) mais la même référence",
  "    à tous les couples d'une copie.",
  "  - Le gène tiré peut être lui-même un ARG, un MRG ou un SCG : le fond est « un gène quelconque du contig » (le tirage",
  "    peut exclure tous les ARG, MRG et SCG avec --exclude_hits de random_gene_distances_60k.R).",
  "  - Un contig de moins de 52 gènes donne moins de 50 gènes au hasard (colonne n_random de PAIRS_classified_random.csv.gz).",
  "  - Les limites du GLMM ARG–SCG s'appliquent (effets aléatoires normaux, taxonomie NCBI, Boundary_SD, lignes agrégées",
  "    avant l'ajustement, vérifié pour M1 ; --skip_bernoulli_check pour l'omettre).",
  "",
  "",
  "FICHIERS ET COLONNES",
  "--------------------",
  "PAIRS_classified_random.csv.gz         chaque distance ARG–MRG : n_random, Random_median, Ratio_to_median, Class_random, Class_scg",
  "RANDOM_excluded_couples.csv            couples écartés (moins de --min_random gènes au hasard)",
  "COMPARISON_scg_vs_random_classes.csv  tableau croisé classe ARG–SCG × classe gènes au hasard",
  "GLMM_A_M1_scg_vs_random_reference.csv M1 avec la référence ARG–SCG et avec la référence gènes au hasard, mêmes couples",
  "GLMM_A_Global.csv                     ligne khi2 + M1, M2, M3",
  if (!is.null(sens)) "GLMM_A_Global_named_species_only.csv   M1, M2, M3 sans les taxons provisoires",
  "GLMM_B_by_ARG_Class.csv / GLMM_C_by_MRG_Class.csv   un modèle par classe d'ARG / composé de MRG, colonnes du khi2 jointes (Chi2_*)",
  "GLMM_species_random_effects_M1.csv    effet aléatoire de chaque espèce (M1) et % observé",
  "GLMM_species_by_genome_count.csv, GLMM_species_few_genomes.csv, GLMM_groups_not_fitted*.csv",
  "PLOT_GLMM_A_Global.png, PLOT_GLMM_B_ARG_Class.png, PLOT_GLMM_C_MRG_Class.png, PLOT_GLMM_D_species_random_effects.png",
  "run.log                               journal de l'exécution",
  "",
  "Colonnes : Logit_intercept = b0 ; Odds_ratio = exp(b0) ; Prob_typical / Prob_marginal (+ _CI95_low / _high) ;",
  "SD_species / SD_genome / SD_ARG_copy = sigma ; ICC_* = part de variance latente ; p_Wald, p_LRT ;",
  "p_Wald_BH et Direction (« MRG closer » / « MRG farther » / « not significant » / « not fitted ») ;",
  "Hessian_PD = convergence correcte ; Boundary_SD = écart-type ~ 0 ; Note = avertissements du modèle."
), out("README_GLMM_random_genes.txt"), useBytes = TRUE)
say("Done: ", opt$output_dir)
