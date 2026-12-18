#!/usr/bin/env Rscript
# =============================================================================
# RANK-BASED GLMMs FOR THE PAPER: global (M1/M2/M3), per ARG class / MRG compound, per gene pair
# =============================================================================
# NEW script (2026-12-14). Nothing existing is modified. Same couples, species, genus, reference ("all genes of the
# contig but the ARG and the MRG of the couple"), offsets and glmmTMB settings as
# blast_glmm_contig_reference_m3_mercury_60k.R.
#
# RESPONSES (one row per ARG-MRG couple):
#   median_all  : ARG-MRG distance below the exact median of the reference (H0 50 %)
#   rank10_all, rank05_all, rank02_all : MRG among the closest 10 / 5 / 2 % of the genes of its contig;
#                 offset qlogis(p0), p0 = (floor(q (n_ref + 1) - 0.5) + 1) / (n_ref + 1) (exact H0 probability).
#   Intercept = log odds ratio against H0; H0: intercept = 0.
#
# PART 1  Global: M1 (1|Species); M2 + (1|Genome); M3 + (1|ARG_copy). Data aggregated by the model's grouping
#         factors x p0 (exact binomial likelihood). Wald and likelihood-ratio tests.
# PART 2  Per ARG class and per MRG compound (groups with >= --min_species species), BH within level x response x model:
#   M1_couple  couple-level, (1|Species), every response (comparison with the earlier analyses);
#   M3_couple  couple-level, M3, median only (main model for the median);
#   M1_copy    short-range responses only (main model): ONE observation per ARG copy and group,
#              y = 1 if at least one of the m couples of that copy in the group is within q,
#              p0_any = 1 - prod(1 - p0_i) over those m couples (independent-positions approximation),
#              model (1|Species), offset qlogis(p0_any). Avoids counting an operon m times.
#   M2_copy    the same with (1|Species) + (1|Genome) (sensitivity; the genome effect is barely identifiable when a
#              genome brings one copy per group, so a very large genome SD is flagged).
#   Fit flagged covers two separate reasons under one label, both left uninterpreted:
#     (a) unstable: Hessian not positive definite, or any random-effect SD > 5 (near-separation);
#     (b) no variance left to model: a random-effect SD estimated at 0 (Boundary_SD, < 1e-4). In every fit this
#         touches it is the species SD, and species is then the only random effect, so the Wald test reduces to
#         a binomial test that treats a group's couples as independent, which they are not. At the 2 % threshold
#         this is 326 of the 434 flagged gene pairs; the pairs it removes are the concentrated ones, where one
#         species carries a median 98 % of the couples, against 40 % in the pairs that are kept.
#   The rule can only remove results, never create one. Dropping (b) would turn the 2 % pair list from 148
#   closer and none farther into 215 closer and 17 farther.
#   + Mercury vs other MRGs: joint couple-level M3 with a species random slope for mercury, every response.
# PART 3  Per gene pair (ARG short name x MRG short name, e.g. sul1-merT), pairs in >= --min_species species:
#   M1_couple (1|Species) for rank02_all, rank05_all, median_all; BH within response; ranked by the lower 95 % CI
#   bound of the odds ratio against H0 among pairs significantly closer. Couples per ARG copy within a pair reported.
#
# OUTPUT (--output_dir): P1_global.csv, P2_ARG_class.csv, P2_MRG_compound.csv, P2_mercury_vs_other.csv,
#   P3_gene_pairs.csv, P0_pooled.csv, README_rank_paper.txt (run.log written by the sbatch).
# =============================================================================
suppressPackageStartupMessages({ library(optparse); library(data.table); library(parallel) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--pairs", type = "character"), make_option("--contig_ref_dir", type = "character"),
  make_option("--species", type = "character"), make_option("--output_dir", type = "character"),
  make_option("--min_species", type = "integer", default = 5L), make_option("--alpha", type = "double", default = 0.01),
  make_option("--parts", type = "character", default = "1,2,3", help = "Parts to run [default %default]"),
  make_option("--cores", type = "integer", default = 0L),
  make_option("--dry_run", action = "store_true", default = FALSE))))
for (req in c("pairs", "contig_ref_dir", "species", "output_dir")) if (is.null(opt[[req]])) stop("--", req, " is required", call. = FALSE)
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

# ------------------------------------------------------------------ data
say("Reading couples: ", opt$pairs)
pairs <- fread(cmd = paste("zcat", shQuote(opt$pairs)),
               select = c("Genome", "Species", "ARG_gene_id", "Target_gene_id", "ARG", "MRG", "ARG_MRG_distance", "ARG_Class", "MRG_Class"))
setnames(pairs, "Target_gene_id", "MRG_gene_id")
COLS <- c("Genome", "ARG_gene_id", "MRG_gene_id", "ARG_MRG_distance", "n_ref_all", "n_closer_all", "n_tie_all", "Below_median_all")
read_one <- function(g) {
  f <- file.path(opt$contig_ref_dir, g, paste0(g, "_ARG-CONTIG_reference.csv.gz"))
  if (!file.exists(f)) stop("missing ", f)
  x <- as.data.table(read.csv(f, comment.char = "", stringsAsFactors = FALSE))
  miss <- setdiff(COLS, names(x)); if (length(miss)) stop("missing columns in ", f, ": ", paste(miss, collapse = ", "))
  x[, ..COLS]
}
gl <- unique(pairs$Genome)
say("Reading the contig reference of ", big(length(gl)), " genomes")
ref <- mclapply(gl, function(g) tryCatch(read_one(g), error = function(e) conditionMessage(e)), mc.cores = max(n_cores, 16L))
bad <- which(!vapply(ref, is.data.frame, TRUE))
if (length(bad)) stop(length(bad), " genome file(s) could not be read, e.g. ", gl[bad[1]], ": ", ref[[bad[1]]], call. = FALSE)
ref <- rbindlist(ref); setnames(ref, "ARG_MRG_distance", "dist_ref")
d <- merge(pairs, ref, by = c("Genome", "ARG_gene_id", "MRG_gene_id"), all.x = TRUE)
if (d[is.na(n_ref_all), .N] > 0) stop(d[is.na(n_ref_all), .N], " couple(s) not found in the contig reference", call. = FALSE)
if (d[dist_ref != ARG_MRG_distance, .N] > 0) stop("ARG-MRG distance differs between --pairs and the contig reference", call. = FALSE)
sp <- fread(opt$species, select = c("Genome", "Genus"))
d <- merge(d, sp, by = "Genome", all.x = TRUE)
d[is.na(Genus) | Genus == "", Genus := sub(" .*", "", Species)]
gm <- d[, .N, by = .(Species, Genus)][order(Species, -N)][, .SD[1], by = Species][, .(Species, Genus_sp = Genus)]
d <- merge(d, gm, by = "Species"); d[, Genus := Genus_sp][, Genus_sp := NULL]
d[, `:=`(ARG_copy = paste(Genome, ARG_gene_id, sep = ":"), Hg = as.integer(MRG_Class == HG),
         ARG_gene = sub(".*\\|", "", ARG), MRG_gene = vapply(strsplit(MRG, "|", fixed = TRUE), `[`, "", 2))]
d[, Pair := paste(ARG_gene, MRG_gene, sep = " - ")]
if (d[, uniqueN(n_ref_all), by = ARG_copy][V1 > 1, .N] > 0) stop("n_ref differs within an ARG copy", call. = FALSE)
say("Self-check passed: ", big(nrow(d)), " couples, ", big(uniqueN(d$ARG_copy)), " ARG copies, ", big(uniqueN(d$Genome)),
    " genomes, ", uniqueN(d$Species), " species, ", uniqueN(d$Genus), " genera, ", big(uniqueN(d$Pair)), " gene pairs")

RESP <- list(median_all = NA_real_, rank10_all = 0.10, rank05_all = 0.05, rank02_all = 0.02)
make_resp <- function(dd, nm) {
  q <- RESP[[nm]]; n <- dd$n_ref_all
  if (is.na(q)) { y <- dd$Below_median_all; p0 <- rep(0.5, nrow(dd)) }
  else { y <- as.integer(dd$n_closer_all + 0.5 * dd$n_tie_all + 0.5 <= q * (n + 1) + EPS)
         p0 <- (floor(q * (n + 1) - 0.5 + EPS) + 1) / (n + 1) }
  if (any(p0 <= 0)) stop("p0 <= 0", call. = FALSE)
  data.table(Species = dd$Species, Genus = dd$Genus, Genome = dd$Genome, ARG_copy = dd$ARG_copy, Hg = dd$Hg, y = y, p0 = p0)
}
p_nom <- function(nm) if (is.na(RESP[[nm]])) 0.5 else RESP[[nm]]
copy_level <- function(r) r[, .(y = as.integer(any(y == 1L)), p0 = 1 - prod(1 - p0), m = .N), by = .(Species, Genus, Genome, ARG_copy)]

P0 <- rbindlist(lapply(names(RESP), function(nm) { r <- make_resp(d, nm)
  data.table(Response = nm, Couples = nrow(r), Observed = mean(r$y), Expected = mean(r$p0), OE = mean(r$y) / mean(r$p0)) }))
fwrite(P0, out("P0_pooled.csv")); print(P0)
ng_pair <- d[, .(Species = uniqueN(Species)), by = Pair]
cpc <- d[, .N, by = .(Pair, ARG_copy)][, .(Couples_per_ARG_copy_mean = mean(N), Share_copies_with_1_couple = mean(N == 1)), by = Pair]
say("Gene pairs in >= ", opt$min_species, " species: ", ng_pair[Species >= opt$min_species, .N],
    "; mean over those pairs of the mean couples per ARG copy: ", round(cpc[Pair %in% ng_pair[Species >= opt$min_species]$Pair, mean(Couples_per_ARG_copy_mean)], 3))
grp_n <- function(col) d[, .(Species = uniqueN(Species)), by = c(col)]
say("ARG classes >= ", opt$min_species, " species: ", grp_n("ARG_Class")[Species >= opt$min_species, .N],
    "; MRG compounds: ", grp_n("MRG_Class")[Species >= opt$min_species, .N])
if (opt$dry_run) {
  r <- copy_level(make_resp(d[MRG_Class == HG], "rank02_all"))
  say("Copy-level check, mercury rank02: copies ", big(nrow(r)), ", observed ", round(mean(r$y), 4), ", expected ", round(mean(r$p0), 4))
  say("Dry run: stop before fitting"); quit(save = "no", status = 0L)
}

# ------------------------------------------------------------------ model fitting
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
direction <- function(r, by) {
  r[, p_BH := p.adjust(p_Wald, method = "BH"), by = by]
  r[, Direction := fcase(!is.na(Note) & is.na(p_Wald), "not fitted",
                         Hessian_PD %in% FALSE | Large_SD %in% TRUE | Boundary_SD %in% TRUE, "fit flagged",
                         p_BH > opt$alpha, "not significant", Logit_vs_H0 > 0, "MRG closer", default = "MRG farther")]
  r
}

if (1 %in% parts) {
  say("PART 1. Global: 4 responses x M1, M2, M3")
  J <- CJ(Response = names(RESP), Model = c("M1", "M2", "M3"), sorted = FALSE)
  P1 <- run_jobs(J, function(j) fit_glmm(make_resp(d, j$Response), j$Model, p_nom(j$Response), lrt = TRUE))
  fwrite(P1, out("P1_global.csv"))
  print(P1[, .(Response, Model, OR = round(OR_vs_H0, 3), OR_low = round(OR_low, 3), OR_high = round(OR_high, 3), p_Wald = signif(p_Wald, 3),
               p_LRT = signif(p_LRT, 3), Prob_typical = round(Prob_typical, 4), Prob_mean_sp = round(Prob_mean_species, 4),
               SD_sp = round(SD_species, 2), SD_gen = round(SD_genome, 2), SD_copy = round(SD_ARG_copy, 2), Hessian_PD, Minutes)])
}

if (2 %in% parts) {
  for (lv in list(list(col = "ARG_Class", file = "P2_ARG_class.csv"), list(col = "MRG_Class", file = "P2_MRG_compound.csv"))) {
    gn <- d[, .(Species = uniqueN(Species)), by = c(lv$col)]; setnames(gn, lv$col, "Group")
    groups <- gn[Species >= opt$min_species]$Group
    say("PART 2. ", lv$col, ": ", length(groups), " groups with >= ", opt$min_species, " species")
    J <- rbind(CJ(Group = groups, Response = names(RESP), Model = "M1_couple", sorted = FALSE),
               CJ(Group = groups, Response = "median_all", Model = "M3_couple", sorted = FALSE),
               CJ(Group = groups, Response = c("rank10_all", "rank05_all", "rank02_all"), Model = c("M1_copy", "M2_copy"), sorted = FALSE))
    P2 <- run_jobs(J, function(j) {
      r <- make_resp(d[get(lv$col) == j$Group], j$Response)
      if (j$Model == "M1_couple") fit_glmm(r, "M1", p_nom(j$Response))
      else if (j$Model == "M3_couple") fit_glmm(r, "M3", p_nom(j$Response))
      else { cl <- copy_level(r); x <- fit_glmm(cl, if (j$Model == "M1_copy") "M1" else "M2", mean(cl$p0)); x[, Mean_couples_per_copy := mean(cl$m)]; x } })
    P2 <- merge(P2, gn, by = "Group", all.x = TRUE, suffixes = c("", "_in_group"))
    P2 <- direction(P2, c("Response", "Model")); setnames(P2, "Group", lv$col)
    P2[, Main_model := (Response == "median_all" & Model == "M3_couple") | (Response != "median_all" & Model == "M1_copy")]
    fwrite(P2, out(lv$file))
    say(lv$col, ": Direction of the main models (BH <= ", opt$alpha, ")")
    print(dcast(P2[Main_model == TRUE, .N, by = .(Response, Direction)], Response ~ Direction, value.var = "N", fill = 0))
    print(dcast(P2[Model == "M1_couple", .N, by = .(Response, Direction)], Response ~ Direction, value.var = "N", fill = 0))
  }
  say("PART 2b. Mercury vs other MRGs (M3 with species random slope)")
  J <- data.table(Response = names(RESP))
  HJ <- run_jobs(J, function(j) fit_glmm(make_resp(d, j$Response), "M3_slope", p_nom(j$Response), hg = TRUE))
  fwrite(HJ, out("P2_mercury_vs_other.csv"))
  print(HJ[, .(Response, Term, OR = round(OR_vs_H0, 3), OR_low = round(OR_low, 3), OR_high = round(OR_high, 3), p_Wald = signif(p_Wald, 3),
               Prob_typical = round(Prob_typical, 4), Hessian_PD)])
}

if (3 %in% parts) {
  pairs_ok <- ng_pair[Species >= opt$min_species]$Pair
  say("PART 3. Gene pairs: ", length(pairs_ok), " pairs x rank02_all, rank05_all, median_all (M1)")
  dp <- split(d[Pair %in% pairs_ok], by = "Pair", keep.by = TRUE)
  J <- CJ(Pair = pairs_ok, Response = c("rank02_all", "rank05_all", "median_all"), sorted = FALSE)
  P3 <- run_jobs(J, function(j) fit_glmm(make_resp(dp[[j$Pair]], j$Response), "M1", p_nom(j$Response)))
  info <- d[Pair %in% pairs_ok, .(ARG_gene = ARG_gene[1], MRG_gene = MRG_gene[1], ARG_Class = ARG_Class[1], MRG_Class = MRG_Class[1],
                                   Couples = .N, ARG_copies = uniqueN(ARG_copy), Genomes_pair = uniqueN(Genome), Species_pair = uniqueN(Species),
                                   Genera_pair = uniqueN(Genus), Median_distance_bp = median(ARG_MRG_distance)), by = Pair]
  P3 <- merge(merge(P3, info, by = "Pair"), cpc, by = "Pair")
  P3 <- direction(P3, "Response")
  P3[, Rank_closer := NA_integer_]
  P3[Direction == "MRG closer", Rank_closer := frank(-OR_low, ties.method = "min"), by = Response]
  setorder(P3, Response, Rank_closer, na.last = TRUE)
  fwrite(P3, out("P3_gene_pairs.csv"))
  print(dcast(P3[, .N, by = .(Response, Direction)], Response ~ Direction, value.var = "N", fill = 0))
  print(P3[Response == "rank02_all" & !is.na(Rank_closer)][order(Rank_closer)][1:min(.N, 25),
           .(Rank_closer, Pair, Species_pair, Genera_pair, OR = round(OR_vs_H0, 2), OR_low = round(OR_low, 2), Observed_pooled = round(Observed_pooled, 3),
             Median_kb = round(Median_distance_bp / 1e3, 1), Couples_per_ARG_copy_mean = round(Couples_per_ARG_copy_mean, 2))])
}
writeLines(c("RANK-BASED GLMMs FOR THE PAPER", paste("Generated", format(Sys.time(), "%Y-%m-%d %H:%M"), "by blast_glmm_rank_paper_60k.R"),
  "Command:", paste(" ", paste(commandArgs(), collapse = " ")),
  paste0("Couples: ", big(nrow(d)), "; ARG copies: ", big(uniqueN(d$ARG_copy)), "; genomes: ", big(uniqueN(d$Genome)),
         "; species: ", uniqueN(d$Species), "; genera: ", uniqueN(d$Genus)),
  "See the script header for models, columns and definitions."), out("README_rank_paper.txt"))
say("Done: ", opt$output_dir)
