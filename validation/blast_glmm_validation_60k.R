#!/usr/bin/env Rscript
# =============================================================================
# VALIDATION GLMMs: alternative reference, fixed thresholds in bp, exact p0, permutation null
# =============================================================================
# NEW script (2026-12-15). Nothing existing is modified: new output folder.
# Same couples, species, genus, offsets, models and glmmTMB settings as
# blast_glmm_rank_paper_60k.R; only the response and its H0 probability change.
#
# --mode noargmrg   reference = genes of the contig minus EVERY ARG and MRG of the genome
#                   (SCGs kept), the *_noARGMRG columns of contig_reference_exact_60k.R.
#                   Responses: median_noARGMRG, rank10/05/02_noARGMRG. Answers "the
#                   alternative reference is only reported at the median".
#                   --contig_ref_dir = distance_contig_reference
#
# --mode kb         responses at FIXED distances: the MRG within 5, 10, 50 or 100 kb of the
#                   ARG; offset = log odds of n_le_XXkb / N_S, the exact share of the genes
#                   of the contig within that distance. No uniform-density assumption.
#                   --contig_ref_dir = distance_contig_validation_*
#
# --mode exact      the rank responses of the paper with the EXACT p0 (ties included) instead
#                   of the no-tie formula, and the median with its exact p0 instead of 0.5.
#
# --mode perm       the same four rank responses and the kb responses computed on a gene drawn
#                   uniformly from the genes of the contig in place of the MRG: an end-to-end
#                   calibration of the pipeline. Every odds ratio should be 1.
#
# PART 1  global M1 (1|Species), M2 + (1|Genome), M3 + (1|ARG_copy), and mercury vs other MRGs
#         (M3 with a species random slope for mercury).
# PART 2  per ARG class and per MRG compound, copy level (one observation per ARG copy and
#         group, p0_any = 1 - prod(1 - p0_i)), model M1, as in part 2 of the paper script.
#
# A couple whose contig lies entirely inside a fixed window has p0 = 1 and is dropped: see make_resp.
#
# OUTPUT (--output_dir): V1_global_<mode>.csv, V1_mercury_vs_other_<mode>.csv,
#   V0_pooled_<mode>.csv, V2_ARG_class_<mode>.csv, V2_MRG_compound_<mode>.csv,
#   README_validation_<mode>.txt
# =============================================================================
suppressPackageStartupMessages({ library(optparse); library(data.table); library(parallel) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--pairs", type = "character"), make_option("--contig_ref_dir", type = "character"),
  make_option("--species", type = "character"), make_option("--output_dir", type = "character"),
  make_option("--mode", type = "character", default = "noargmrg"),
  make_option("--min_species", type = "integer", default = 5L), make_option("--alpha", type = "double", default = 0.01),
  make_option("--parts", type = "character", default = "1,2"),
  make_option("--cores", type = "integer", default = 0L),
  make_option("--dry_run", action = "store_true", default = FALSE))))
for (req in c("pairs", "contig_ref_dir", "species", "output_dir")) if (is.null(opt[[req]])) stop("--", req, " is required", call. = FALSE)
MODE <- opt$mode
if (!MODE %in% c("noargmrg", "kb", "exact", "perm")) stop("--mode must be noargmrg, kb, exact or perm", call. = FALSE)
.slurm <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
n_cores <- if (opt$cores > 0) opt$cores else if (!is.na(.slurm) && .slurm >= 1) .slurm else 8L
setDTthreads(n_cores)
parts <- as.integer(strsplit(opt$parts, ",")[[1]])
if (!opt$dry_run) suppressPackageStartupMessages(library(glmmTMB))
dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
out <- function(f) file.path(opt$output_dir, f)
big <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
EPS <- 1e-9; HG <- "Mercury (Hg)"

OLD <- MODE == "noargmrg"
SUF <- if (OLD) "_ARG-CONTIG_reference.csv.gz" else "_ARG-CONTIG_validation.csv.gz"
COLS <- if (OLD) {
  c("Genome", "ARG_gene_id", "MRG_gene_id", "ARG_MRG_distance",
    "n_ref_noARGMRG", "n_closer_noARGMRG", "n_tie_noARGMRG", "Below_median_noARGMRG")
} else { c("Genome", "ARG_gene_id", "MRG_gene_id", "ARG_MRG_distance", "N_S", "ties_in_S",
               "n_ref_all", "n_closer_all", "n_tie_all", "Below_median_all", "p0_med_exact",
               "p0_exact_02", "p0_exact_05", "p0_exact_10", "p0_form_02", "p0_form_05", "p0_form_10",
               "d_q02", "d_q05", "d_q10",
               "n_le_5kb", "n_le_10kb", "n_le_50kb", "n_le_100kb",
               "y_le_5kb", "y_le_10kb", "y_le_50kb", "y_le_100kb",
               "perm_distance", "perm_n_closer", "perm_n_tie", "perm_Below_median",
               "perm_le_5kb", "perm_le_10kb", "perm_le_50kb", "perm_le_100kb") }

say("Mode: ", MODE, " | reading couples: ", opt$pairs)
pairs <- fread(cmd = paste("zcat", shQuote(opt$pairs)),
               select = c("Genome", "Species", "ARG_gene_id", "Target_gene_id", "ARG", "MRG", "ARG_MRG_distance", "ARG_Class", "MRG_Class"))
setnames(pairs, "Target_gene_id", "MRG_gene_id")
read_one <- function(g) {
  f <- file.path(opt$contig_ref_dir, g, paste0(g, SUF))
  if (!file.exists(f)) stop("missing ", f)
  x <- as.data.table(read.csv(f, comment.char = "", stringsAsFactors = FALSE))
  miss <- setdiff(COLS, names(x)); if (length(miss)) stop("missing columns in ", f, ": ", paste(miss, collapse = ", "))
  x[, ..COLS]
}
gl <- unique(pairs$Genome)
say("Reading ", big(length(gl)), " genomes from ", opt$contig_ref_dir)
ref <- mclapply(gl, function(g) tryCatch(read_one(g), error = function(e) conditionMessage(e)), mc.cores = max(n_cores, 16L))
bad <- which(!vapply(ref, is.data.frame, TRUE))
if (length(bad)) stop(length(bad), " genome file(s) could not be read, e.g. ", gl[bad[1]], ": ", ref[[bad[1]]], call. = FALSE)
ref <- rbindlist(ref); setnames(ref, "ARG_MRG_distance", "dist_ref")
d <- merge(pairs, ref, by = c("Genome", "ARG_gene_id", "MRG_gene_id"), all.x = TRUE)
if (d[is.na(dist_ref), .N] > 0) stop(d[is.na(dist_ref), .N], " couple(s) not found in the contig reference", call. = FALSE)
if (d[dist_ref != ARG_MRG_distance, .N] > 0) stop("ARG-MRG distance differs between --pairs and the contig reference", call. = FALSE)
sp <- fread(opt$species, select = c("Genome", "Genus"))
d <- merge(d, sp, by = "Genome", all.x = TRUE)
d[is.na(Genus) | Genus == "", Genus := sub(" .*", "", Species)]
gm <- d[, .N, by = .(Species, Genus)][order(Species, -N)][, .SD[1], by = Species][, .(Species, Genus_sp = Genus)]
d <- merge(d, gm, by = "Species"); d[, Genus := Genus_sp][, Genus_sp := NULL]
d[, `:=`(ARG_copy = paste(Genome, ARG_gene_id, sep = ":"), Hg = as.integer(MRG_Class == HG))]
say("Couples: ", big(nrow(d)), ", ARG copies: ", big(uniqueN(d$ARG_copy)), ", species: ", uniqueN(d$Species))

# ------------------------------------------------------------------ responses
QS <- c(rank10 = 0.10, rank05 = 0.05, rank02 = 0.02)
RESP <- switch(MODE,
  noargmrg = c("median_noARGMRG", "rank10_noARGMRG", "rank05_noARGMRG", "rank02_noARGMRG"),
  exact    = c("median_exact", "rank10_exact", "rank05_exact", "rank02_exact"),
  kb       = c("le_5kb", "le_10kb", "le_50kb", "le_100kb"),
  perm     = c("perm_median", "perm_rank10", "perm_rank05", "perm_rank02", "perm_le_5kb", "perm_le_10kb", "perm_le_50kb"))
yp0 <- function(dd, nm) {
  if (MODE == "noargmrg") {
    n <- dd$n_ref_noARGMRG
    if (nm == "median_noARGMRG") return(list(y = dd$Below_median_noARGMRG, p0 = rep(0.5, nrow(dd))))
    q <- QS[[sub("_noARGMRG", "", nm)]]
    return(list(y = as.integer(dd$n_closer_noARGMRG + 0.5 * dd$n_tie_noARGMRG + 0.5 <= q * (n + 1) + EPS),
                p0 = (floor(q * (n + 1) - 0.5 + EPS) + 1) / (n + 1)))
  }
  if (MODE == "exact") {
    n <- dd$n_ref_all
    if (nm == "median_exact") return(list(y = dd$Below_median_all, p0 = dd$p0_med_exact))
    k <- sub("_exact", "", nm); q <- QS[[k]]; tag <- sub("rank", "", k)
    return(list(y = as.integer(dd$n_closer_all + 0.5 * dd$n_tie_all + 0.5 <= q * (n + 1) + EPS),
                p0 = dd[[paste0("p0_exact_", tag)]]))
  }
  if (MODE == "kb") {
    t <- sub("le_", "", nm)
    return(list(y = dd[[paste0("y_le_", t)]], p0 = dd[[paste0("n_le_", t)]] / dd$N_S))
  }
  n <- dd$n_ref_all
  if (nm == "perm_median") return(list(y = dd$perm_Below_median, p0 = dd$p0_med_exact))
  if (startsWith(nm, "perm_rank")) {
    k <- sub("perm_", "", nm); q <- QS[[k]]; tag <- sub("rank", "", k)
    return(list(y = as.integer(dd$perm_n_closer + 0.5 * dd$perm_n_tie + 0.5 <= q * (n + 1) + EPS),
                p0 = dd[[paste0("p0_exact_", tag)]]))
  }
  t <- sub("perm_le_", "", nm)
  list(y = dd[[paste0("perm_le_", t)]], p0 = dd[[paste0("n_le_", t)]] / dd$N_S)
}
make_resp <- function(dd, nm) {
  z <- yp0(dd, nm)
  # A couple whose whole contig lies inside the window has p0 = 1: "the MRG is within X kb" is then
  # true of every gene of that contig, so the couple carries no information and its offset would be
  # infinite. Such couples are dropped (none exist for the rank responses). Aggregating them to the
  # ARG copy gave 1 - prod(1 - p0) = 1 exactly, which is what made glmmTMB stop with
  # "negative log-likelihood is NaN at starting parameter values".
  keep <- z$p0 < 1 - 1e-9
  if (any(!keep)) say("  ", nm, ": ", sum(!keep), " couple(s) dropped, the whole contig is inside the window (p0 = 1)")
  p0 <- pmin(pmax(z$p0[keep], 1e-12), 1 - 1e-12)
  data.table(Species = dd$Species[keep], Genus = dd$Genus[keep], Genome = dd$Genome[keep],
             ARG_copy = dd$ARG_copy[keep], Hg = dd$Hg[keep], y = z$y[keep], p0 = p0)
}
copy_level <- function(r) r[, .(y = as.integer(any(y == 1L)), p0 = 1 - prod(1 - p0), m = .N), by = .(Species, Genus, Genome, ARG_copy)]

P0 <- rbindlist(lapply(RESP, function(nm) { r <- make_resp(d, nm)
  data.table(Response = nm, Couples = nrow(r), Observed = mean(r$y), Expected = mean(r$p0), OE = mean(r$y) / mean(r$p0)) }))
fwrite(P0, out(paste0("V0_pooled_", MODE, ".csv"))); print(P0)
if (!OLD) {
  gap <- rbindlist(lapply(c("02", "05", "10"), function(k) data.table(q = k,
    max_abs_gap = max(abs(d[[paste0("p0_exact_", k)]] - d[[paste0("p0_form_", k)]])),
    mean_exact = mean(d[[paste0("p0_exact_", k)]]), mean_formula = mean(d[[paste0("p0_form_", k)]]))))
  fwrite(gap, out("V0_p0_exact_vs_formula.csv")); print(gap)
  say("Couples with a tie in S: ", big(d[ties_in_S > 0, .N]), " of ", big(nrow(d)),
      "; median bp value of the 2 % threshold: ", round(median(d$d_q02) / 1e3, 1), " kb (IQR ",
      round(quantile(d$d_q02, 0.25) / 1e3, 1), "-", round(quantile(d$d_q02, 0.75) / 1e3, 1), ")")
  kbq <- d[, .(Couples = .N, median_d_q02_kb = median(d_q02) / 1e3, median_d_q05_kb = median(d_q05) / 1e3,
               median_d_q10_kb = median(d_q10) / 1e3, p0_5kb = mean(n_le_5kb / N_S), p0_10kb = mean(n_le_10kb / N_S),
               p0_50kb = mean(n_le_50kb / N_S), p0_100kb = mean(n_le_100kb / N_S))]
  fwrite(kbq, out("V0_rank_in_bp.csv")); print(kbq)
}
if (opt$dry_run) { say("Dry run: stop before fitting"); quit(save = "no", status = 0L) }

# ------------------------------------------------------------------ fitting (as in blast_glmm_rank_paper_60k.R)
CTL <- glmmTMBControl(optCtrl = list(iter.max = 3000, eval.max = 3000))
RE <- list(M1 = list(keys = "Species", re = "(1 | Species)"),
           M2 = list(keys = c("Species", "Genome"), re = "(1 | Species) + (1 | Genome)"),
           M3 = list(keys = c("Species", "Genome", "ARG_copy"), re = "(1 | Species) + (1 | Genome) + (1 | ARG_copy)"),
           M3_slope = list(keys = c("Species", "Genome", "ARG_copy"), re = "(1 + Hg | Species) + (1 | Genome) + (1 | ARG_copy)"))
fit_glmm <- function(r, model, p_nominal, hg = FALSE, lrt = FALSE) {
  L <- RE[[model]]; keys <- unique(c(L$keys, if (hg) "Hg"))
  a <- r[, .(y = sum(y), n = .N), by = c(keys, "p0")]; a[, off := qlogis(p0)]
  res <- data.table(Units = nrow(r), Species_n = uniqueN(r$Species), Genomes = uniqueN(r$Genome),
                    Observed_pooled = mean(r$y), Expected_pooled = mean(r$p0), OE_pooled = mean(r$y) / mean(r$p0), P_nominal = p_nominal)
  if (sum(a$y) == 0) return(res[, Note := "no unit within the threshold"])
  if (sum(a$y) == sum(a$n)) return(res[, Note := "every unit within the threshold"])
  warns <- character(); t0 <- Sys.time()
  fit <- function(f) withCallingHandlers(tryCatch(glmmTMB(as.formula(f), family = binomial, data = a, control = CTL), error = function(e) e),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  m <- fit(paste("cbind(y, n - y) ~", if (hg) "1 + Hg" else "1", "+ offset(off) +", L$re))
  if (inherits(m, "error")) return(res[, Note := paste("fit failed:", conditionMessage(m))])
  cf <- summary(m)$coefficients$cond; V <- vcov(m)$cond; vc <- VarCorr(m)$cond
  sds <- vapply(vc, function(x) sqrt(x[1, 1]), 0); lp <- qlogis(p_nominal)
  margin <- function(b) tryCatch(integrate(function(z) plogis(b + lp + unname(sds["Species"]) * z) * dnorm(z), -Inf, Inf)$value, error = function(e) NA_real_)
  est <- function(term, b, se) data.table(Term = term, Logit_vs_H0 = b, SE = se, p_Wald = 2 * pnorm(-abs(b / se)),
    OR_vs_H0 = exp(b), OR_low = exp(b - 1.96 * se), OR_high = exp(b + 1.96 * se),
    Prob_typical = plogis(b + lp), Prob_typical_low = plogis(b - 1.96 * se + lp), Prob_typical_high = plogis(b + 1.96 * se + lp),
    Prob_mean_species = margin(b))
  b0 <- cf["(Intercept)", "Estimate"]; s0 <- cf["(Intercept)", "Std. Error"]
  rows <- if (!hg) est("all", b0, s0) else {
    b1 <- cf["Hg", "Estimate"]; s1 <- cf["Hg", "Std. Error"]
    sh <- sqrt(V["(Intercept)", "(Intercept)"] + V["Hg", "Hg"] + 2 * V["(Intercept)", "Hg"])
    rbind(est("other MRGs", b0, s0), est("mercury MRGs", b0 + b1, sh),
          data.table(Term = "mercury vs other", Logit_vs_H0 = b1, SE = s1, p_Wald = 2 * pnorm(-abs(b1 / s1)),
                     OR_vs_H0 = exp(b1), OR_low = exp(b1 - 1.96 * s1), OR_high = exp(b1 + 1.96 * s1)), fill = TRUE) }
  res <- cbind(res[rep(1, nrow(rows))], rows)
  res[, `:=`(SD_species = unname(sds["Species"]), SD_genome = unname(sds["Genome"]), SD_ARG_copy = unname(sds["ARG_copy"]),
             SD_Hg_slope = if (model == "M3_slope") attr(vc$Species, "stddev")[["Hg"]] else NA_real_,
             logLik = as.numeric(logLik(m)), AIC = AIC(m), Hessian_PD = isTRUE(m$sdr$pdHess),
             Boundary_SD = any(sds < 1e-4), Large_SD = any(sds > 5), Minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))]
  if (lrt) { m0 <- fit(paste("cbind(y, n - y) ~ 0 + offset(off) +", L$re))
    if (!inherits(m0, "error")) res[, p_LRT := pchisq(2 * (as.numeric(logLik(m)) - as.numeric(logLik(m0))), 1, lower.tail = FALSE)] }
  res[, Note := if (length(warns)) paste(unique(warns), collapse = " | ") else NA_character_]
  res
}
run_jobs <- function(jobs, f) rbindlist(mclapply(seq_len(nrow(jobs)), function(i) {
  x <- tryCatch(f(jobs[i]), error = function(e) data.table(Note = paste("error:", conditionMessage(e))))
  cbind(jobs[i], x) }, mc.cores = n_cores, mc.preschedule = FALSE), fill = TRUE)
p_nom <- function(nm) { r <- make_resp(d, nm); mean(r$p0) }

if (1 %in% parts) {
  say("PART 1. Global: ", length(RESP), " responses x M1, M2, M3")
  J <- CJ(Response = RESP, Model = c("M1", "M2", "M3"), sorted = FALSE)
  V1 <- run_jobs(J, function(j) fit_glmm(make_resp(d, j$Response), j$Model, p_nom(j$Response), lrt = TRUE))
  fwrite(V1, out(paste0("V1_global_", MODE, ".csv")))
  print(V1[, .(Response, Model, OR = round(OR_vs_H0, 3), OR_low = round(OR_low, 3), OR_high = round(OR_high, 3),
               p_Wald = signif(p_Wald, 3), Observed = round(Observed_pooled, 4), Expected = round(Expected_pooled, 4),
               Prob_typical = round(Prob_typical, 4), SD_sp = round(SD_species, 2), Hessian_PD)])
  say("PART 1b. Mercury vs other MRGs (M3 with a species random slope)")
  HJ <- run_jobs(data.table(Response = RESP), function(j) fit_glmm(make_resp(d, j$Response), "M3_slope", p_nom(j$Response), hg = TRUE))
  fwrite(HJ, out(paste0("V1_mercury_vs_other_", MODE, ".csv")))
  print(HJ[, .(Response, Term, OR = round(OR_vs_H0, 3), OR_low = round(OR_low, 3), OR_high = round(OR_high, 3), p_Wald = signif(p_Wald, 3), Hessian_PD)])
}
if (2 %in% parts) {
  for (lv in list(list(col = "ARG_Class", file = paste0("V2_ARG_class_", MODE, ".csv")),
                  list(col = "MRG_Class", file = paste0("V2_MRG_compound_", MODE, ".csv")))) {
    gn <- d[, .(Species = uniqueN(Species)), by = c(lv$col)]; setnames(gn, lv$col, "Group")
    groups <- gn[Species >= opt$min_species]$Group
    say("PART 2. ", lv$col, ": ", length(groups), " groups")
    J <- CJ(Group = groups, Response = RESP, sorted = FALSE)
    V2 <- run_jobs(J, function(j) {
      cl <- copy_level(make_resp(d[get(lv$col) == j$Group], j$Response))
      x <- fit_glmm(cl, "M1", mean(cl$p0)); x[, Mean_couples_per_copy := mean(cl$m)]; x })
    V2 <- merge(V2, gn, by = "Group", all.x = TRUE, suffixes = c("", "_in_group"))
    V2[, p_BH := p.adjust(p_Wald, method = "BH"), by = Response]
    V2[, Direction := fcase(!is.na(Note) & is.na(p_Wald), "not fitted",
                            Hessian_PD %in% FALSE | Large_SD %in% TRUE, "fit flagged",
                            p_BH > opt$alpha, "not significant", Logit_vs_H0 > 0, "MRG closer", default = "MRG farther")]
    setnames(V2, "Group", lv$col)
    fwrite(V2, out(lv$file))
    print(dcast(V2[, .N, by = .(Response, Direction)], Response ~ Direction, value.var = "N", fill = 0))
  }
}
writeLines(c(paste("VALIDATION GLMMs, mode:", MODE),
  paste("Generated", format(Sys.time(), "%Y-%m-%d %H:%M"), "by blast_glmm_validation_60k.R"),
  "Command:", paste(" ", paste(commandArgs(), collapse = " ")),
  paste0("Couples: ", big(nrow(d)), "; ARG copies: ", big(uniqueN(d$ARG_copy)), "; species: ", uniqueN(d$Species)),
  "See the script header for the responses and their H0 probabilities."), out(paste0("README_validation_", MODE, ".txt")))
say("Done: ", opt$output_dir)
