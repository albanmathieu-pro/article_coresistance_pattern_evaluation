#!/usr/bin/env Rscript
# =============================================================================
# SINGLE-SUBSTRATE ARG GENE CALLS: INSIDE AN INTEGRON?
# =============================================================================
# NEW script (2026-11-16), copy of integron_arg_overlap_60k.R (unchanged) restricted,
# at Emilie's request, to the single-substrate set: the genomes and ARG copies
# (Genome + ARG_gene_id) of --pairs = raw_scg_all_chi2_median_single_substrate/
# both_single/PAIRS_classified.csv.gz (ARG with one CARD class AND MRG with one
# BacMet compound; 821,099 pairs, 76,676 ARG copies). Every ARG copy of that file
# must be found in its flank file, otherwise the script stops.
# Plan: all_refseq/output/integrons/TODO_integrons.md.
# Inputs read only: IntegronFinder results (<integron_dir>/<genome>/*.integrons,
# DONE) and the ARG gene calls with positions (gen_env/flank100/<genome>_flank100.tsv.gz,
# rows is_ARG = TRUE: the filtered ARG hits used by the distances).
#
# METHOD
#   Integron span = first to last element (integrase, attC, cassette proteins)
#   of one IntegronFinder integron, on one contig. Type: complete (integrase +
#   attC), In0 (integrase alone), CALIN (attC without integrase).
#   anvi'o start is 0-based, stop exclusive; IntegronFinder positions are
#   1-based inclusive, so the ARG covers start+1 .. stop.
#   ARG inside = overlaps the span. For every ARG, the distance (bp) to the
#   nearest integron of each type on the same contig is also written (0 =
#   inside; NA = no such integron on the contig). No cut-off is applied.
#   A genome without DONE stops the script (incomplete run).
#
# Usage:
#   Rscript integron_arg_overlap_single_substrate_60k.R --pairs <PAIRS_classified.csv.gz> \
#     --integron_dir .../integrons/all_localmax_anvio --flank_dir .../gen_env/flank100 \
#     --output_dir <new dir> [--cores 8]
# =============================================================================

suppressPackageStartupMessages({ library(optparse); library(data.table); library(parallel) })

opt <- parse_args(OptionParser(option_list = list(
  make_option("--pairs", type = "character"), make_option("--integron_dir", type = "character"),
  make_option("--flank_dir", type = "character"), make_option("--output_dir", type = "character"),
  make_option("--cores", type = "integer", default = 8L)
)))
for (req in c("pairs", "integron_dir", "flank_dir", "output_dir")) {
  if (is.null(opt[[req]])) stop("--", req, " is required", call. = FALSE)
}
dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
setDTthreads(1L)
say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
out <- function(f) file.path(opt$output_dir, f)
TYPES <- c("complete", "In0", "CALIN")

keep <- unique(fread(opt$pairs, select = c("Genome", "ARG_gene_id")))
genomes <- sort(unique(keep$Genome))
keep_by_genome <- split(keep$ARG_gene_id, keep$Genome)
say("Single-substrate set: ", format(nrow(keep), big.mark = ","), " ARG copies in ",
    format(length(genomes), big.mark = ","), " genomes")
not_done <- genomes[!file.exists(file.path(opt$integron_dir, genomes, "DONE"))]
if (length(not_done)) {
  fwrite(data.table(Genome = not_done), out("REPORT_genomes_not_done.csv"))
  stop(length(not_done), " genomes have no DONE file (REPORT_genomes_not_done.csv): IntegronFinder run incomplete", call. = FALSE)
}
say("Genomes: ", format(length(genomes), big.mark = ","))

one_genome <- function(g) {
  fl <- fread(cmd = paste("zcat", shQuote(file.path(opt$flank_dir, paste0(g, "_flank100.tsv.gz")))),
              sep = "\t", quote = "", select = c("ARG_id", "gene_callers_id", "is_ARG", "ARG_name", "contig", "start", "stop"),
              colClasses = c(is_ARG = "character"))
  # The ARG's own row (an ARG can also appear as the neighbour of another ARG)
  a <- unique(fl[is_ARG == "TRUE" & gene_callers_id == ARG_id, .(Genome = g, gene = gene_callers_id, ARG = ARG_name, contig, beg = start + 1L, end = stop)])
  want <- keep_by_genome[[g]]
  miss <- setdiff(want, a$gene)
  if (length(miss)) stop(g, ": ", length(miss), " single-substrate ARG copies not in the flank file (e.g. gene ", miss[1], ")")
  a <- a[gene %in% want]
  f <- list.files(file.path(opt$integron_dir, g), pattern = "\\.integrons$", full.names = TRUE)
  ints <- if (length(f) && length(grep("^integron", readLines(f[1]), value = TRUE))) {
    i <- fread(f[1], sep = "\t", skip = "ID_integron", select = c("ID_integron", "ID_replicon", "pos_beg", "pos_end", "type"))
    i[, .(i_beg = min(pos_beg), i_end = max(pos_end), type = type[1]), by = .(ID_integron, contig = ID_replicon)]
  } else data.table(ID_integron = character(), contig = character(), i_beg = integer(), i_end = integer(), type = character())
  n_int <- ints[, .N, by = type]
  for (t in TYPES) {
    col <- paste0("Dist_", t, "_bp"); idc <- paste0("Integron_", t)
    a[, (col) := NA_real_]; a[, (idc) := NA_character_]
    it <- ints[type == t]
    if (nrow(it)) for (k in seq_len(nrow(a))) {
      x <- it[contig == a$contig[k]]
      if (!nrow(x)) next
      d <- pmax(0, x$i_beg - a$end[k], a$beg[k] - x$i_end)
      j <- which.min(d)
      set(a, k, col, d[j]); set(a, k, idc, x$ID_integron[j])
    }
  }
  list(arg = a, ints = if (nrow(ints)) cbind(Genome = g, ints) else NULL)
}

res <- mclapply(genomes, function(g) tryCatch(one_genome(g), error = function(e) stop(g, ": ", conditionMessage(e))),
                mc.cores = opt$cores, mc.preschedule = FALSE)
err <- which(vapply(res, function(r) inherits(r, "try-error"), logical(1)))
if (length(err)) { print(res[[err[1]]]); stop(length(err), " genomes failed", call. = FALSE) }
arg <- rbindlist(lapply(res, `[[`, "arg"))
ints <- rbindlist(lapply(res, `[[`, "ints"))
rm(res); invisible(gc())
if (nrow(arg) != nrow(keep)) stop(nrow(arg), " ARG gene calls written but ", nrow(keep), " single-substrate ARG copies expected", call. = FALSE)

arg[, In_integron := fifelse(Dist_complete_bp %in% 0, "complete",
                     fifelse(Dist_In0_bp %in% 0, "In0",
                     fifelse(Dist_CALIN_bp %in% 0, "CALIN", "none")))]
fwrite(arg, out("TABLE_ARG_gene_calls_integrons.csv"))
fwrite(ints, out("TABLE_integrons_found.csv"))

rep <- data.table(Genomes = length(genomes), Genomes_with_integron = uniqueN(ints$Genome),
                  Integrons_complete = ints[type == "complete", .N], Integrons_In0 = ints[type == "In0", .N],
                  Integrons_CALIN = ints[type == "CALIN", .N], ARG_gene_calls = nrow(arg),
                  ARG_in_complete = arg[In_integron == "complete", .N], ARG_in_In0 = arg[In_integron == "In0", .N],
                  ARG_in_CALIN = arg[In_integron == "CALIN", .N])
fwrite(rep, out("REPORT_integrons.csv"))
print(rep)

per_arg <- arg[, .(ARG_gene_calls = .N, Genomes = uniqueN(Genome),
                   In_complete = sum(In_integron == "complete"), In_In0 = sum(In_integron == "In0"),
                   In_CALIN = sum(In_integron == "CALIN")), by = ARG]
per_arg[, Percent_in_any_integron := round(100 * (In_complete + In_In0 + In_CALIN) / ARG_gene_calls, 1)]
setorder(per_arg, -ARG_gene_calls)
fwrite(per_arg, out("TABLE_per_ARG_integrons.csv"))
say("Done.")
