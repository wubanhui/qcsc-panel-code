#!/usr/bin/env Rscript
# =============================================================================
# external_arm_auc.R
#
# Arm-level decomposition of the 20-gene mismatch-repair panel in the two
# external validation cohorts, GSE13294 and GSE13067.
#
# Question answered
#   In GSE39582 the three downregulated genes of the panel reach an AUC for
#   mismatch repair status that is slightly higher than that of the full 20-gene
#   panel. The reviewer asked whether the same holds in the external cohorts.
#   This script computes that comparison for GSE13294 and GSE13067.
#
# -----------------------------------------------------------------------------
# DATA SOURCES
# -----------------------------------------------------------------------------
#   GSE13294 : curatedCRCData::GSE13294_eset
#   GSE13067 : curatedCRCData::GSE13067_eset
#
#   Both objects carry gene symbols in rownames and log-scale values, and they
#   are the same objects used in the original external validation. No probe
#   mapping and no further normalisation are applied, so the full-panel AUCs
#   reproduce the published values (0.703 for GSE13294, 0.742 for GSE13067).
#
# -----------------------------------------------------------------------------
# SCORES
# -----------------------------------------------------------------------------
#   up_arm   =  mean(expression of the 17 upregulated genes)
#   down_arm = -mean(expression of the 3 downregulated genes)
#   panel    = up_arm + down_arm
#
#   The sign of the downregulated arm is flipped exactly once. BCL11A, PABPC1L
#   and CPNE7 are expressed at LOWER levels in MSI tumours, so the raw mean of
#   those genes points in the opposite direction to the panel. After the flip,
#   every score has the same orientation: higher = more likely MSI/dMMR. Without
#   the flip the downregulated arm would report an AUC of roughly 1 - AUC.
#
# -----------------------------------------------------------------------------
# STATISTICS
# -----------------------------------------------------------------------------
#   AUC from pROC with direction = "<"
#   95% confidence interval by the DeLong method
#   DeLong test for the paired comparisons down arm vs panel, up arm vs panel,
#   and down arm vs up arm
#
# -----------------------------------------------------------------------------
# USAGE
# -----------------------------------------------------------------------------
#   Rscript external_arm_auc.R --output /path/to/output_directory
#
#   --output defaults to ./external_arm_auc_output
#
# -----------------------------------------------------------------------------
# OUTPUTS
# -----------------------------------------------------------------------------
#   external_arm_auc_by_cohort.csv   one row per cohort
#   external_arm_auc_genes.csv       per gene means by MMR status
#   external_arm_auc_scores.csv      per sample scores
#   session_info.txt                 sessionInfo() from the run
#   external_arm_auc_log.txt         console log
# =============================================================================

suppressPackageStartupMessages({
  missing_pkgs <- c("pROC", "curatedCRCData", "Biobase")[
    !vapply(c("pROC", "curatedCRCData", "Biobase"),
            requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs)) {
    stop(paste0(
      "Missing R package(s): ", paste(missing_pkgs, collapse = ", "), "\n",
      "Install with:\n",
      "  install.packages('BiocManager')\n",
      "  BiocManager::install(c('pROC', 'curatedCRCData', 'Biobase'))\n",
      "Then re-run this script."))
  }
  library(pROC)
  library(curatedCRCData)
  library(Biobase)
})

# ---------------------------------------------------------------- arguments
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (!is.na(i) && length(args) >= i + 1L) args[i + 1L] else default
}
OUT_DIR <- get_arg("--output", file.path(getwd(), "external_arm_auc_output"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

log_lines <- character()
say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n", sep = "")
  log_lines <<- c(log_lines, msg)
}

# ---------------------------------------------------------------- panel
UP   <- c("TSPAN1", "MUC1", "REG4", "EMP1", "FXYD3", "SDCBP2", "PDZK1IP1",
          "GSN", "F3", "CEACAM1", "CD55", "AGR3", "PLAC8", "FCGBP", "CYP3A5",
          "KLK10", "DUOX2")
DOWN <- c("BCL11A", "PABPC1L", "CPNE7")
stopifnot(length(UP) == 17L, length(DOWN) == 3L)

# ---------------------------------------------------------------- helpers
auc_ci <- function(score, label) {
  ok <- !is.na(score) & !is.na(label)
  r  <- pROC::roc(label[ok], score[ok], levels = c(0, 1),
                  direction = "<", quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
  c(AUC = as.numeric(pROC::auc(r)), low = ci[1], high = ci[3], n = sum(ok))
}

delong_p <- function(s1, s2, label) {
  ok <- !is.na(s1) & !is.na(s2) & !is.na(label)
  r1 <- pROC::roc(label[ok], s1[ok], levels = c(0, 1), direction = "<", quiet = TRUE)
  r2 <- pROC::roc(label[ok], s2[ok], levels = c(0, 1), direction = "<", quiet = TRUE)
  as.numeric(pROC::roc.test(r1, r2, method = "delong")$p.value)
}

score_eset <- function(eset) {
  ex <- exprs(eset)
  pd <- as(phenoData(eset), "data.frame")

  linear <- max(ex, na.rm = TRUE) > 50
  if (linear) ex <- log2(ex + 1)
  rownames(ex) <- toupper(rownames(ex))

  up_ok <- intersect(UP,   rownames(ex))
  dn_ok <- intersect(DOWN, rownames(ex))

  mean_up   <- colMeans(ex[up_ok, , drop = FALSE])
  mean_down <- colMeans(ex[dn_ok, , drop = FALSE])

  label <- ifelse(pd$msi == "MSI", 1L,
                  ifelse(pd$msi == "MSS", 0L, NA_integer_))

  list(mat       = ex,
       up_arm    = as.numeric(mean_up),
       down_arm  = as.numeric(-mean_down),   # flipped: the genes are LOWER in MSI
       panel     = as.numeric(mean_up - mean_down),
       mean_up   = as.numeric(mean_up),
       mean_down = as.numeric(mean_down),
       n_up      = length(up_ok),
       n_down    = length(dn_ok),
       miss_up   = setdiff(UP, up_ok),
       miss_dn   = setdiff(DOWN, dn_ok),
       log_applied = linear,
       label     = label)
}

run_cohort <- function(cohort, eset) {
  say("")
  say(strrep("=", 74))
  say("cohort: ", cohort)
  say(strrep("=", 74))

  s <- score_eset(eset)
  say("  samples: ", ncol(s$mat), " ; features: ", nrow(s$mat))
  say("  log2(x+1) applied: ", s$log_applied)
  say("  genes matched: up = ", s$n_up, "/17, down = ", s$n_down, "/3")
  if (length(s$miss_up)) say("  missing up   : ", paste(s$miss_up, collapse = ", "))
  if (length(s$miss_dn)) say("  missing down : ", paste(s$miss_dn, collapse = ", "))

  ok <- !is.na(s$label) & is.finite(s$panel)
  y  <- s$label[ok]
  say("  analysable cases: ", sum(ok), " (MSI ", sum(y == 1), " / MSS ", sum(y == 0), ")")

  a_panel <- auc_ci(s$panel[ok],    y)
  a_up    <- auc_ci(s$up_arm[ok],   y)
  a_down  <- auc_ci(s$down_arm[ok], y)

  p_dp <- delong_p(s$down_arm[ok], s$panel[ok], y)
  p_up <- delong_p(s$up_arm[ok],   s$panel[ok], y)
  p_du <- delong_p(s$down_arm[ok], s$up_arm[ok], y)

  say(sprintf("  panel    = mean(up) - mean(down) : AUC %.3f (%.3f-%.3f)",
              a_panel["AUC"], a_panel["low"], a_panel["high"]))
  say(sprintf("  up arm   = +mean(up)             : AUC %.3f (%.3f-%.3f)",
              a_up["AUC"], a_up["low"], a_up["high"]))
  say(sprintf("  down arm = -mean(down)           : AUC %.3f (%.3f-%.3f)",
              a_down["AUC"], a_down["low"], a_down["high"]))
  say(sprintf("  DeLong down arm vs panel : P = %.3g", p_dp))
  say(sprintf("  DeLong up arm   vs panel : P = %.3g", p_up))
  say(sprintf("  DeLong down arm vs up arm: P = %.3g", p_du))
  say(if (a_down["AUC"] > a_panel["AUC"]) {
    "  -> the downregulated arm reaches a HIGHER AUC than the full panel"
  } else {
    "  -> the downregulated arm does NOT reach a higher AUC than the full panel"
  })

  byc <- data.frame(
    cohort          = cohort,
    n               = as.integer(a_panel["n"]),
    n_MSI           = sum(y == 1),
    n_MSS           = sum(y == 0),
    AUC_panel       = round(a_panel["AUC"], 4),
    panel_low       = round(a_panel["low"], 4),
    panel_high      = round(a_panel["high"], 4),
    AUC_up_arm      = round(a_up["AUC"], 4),
    up_low          = round(a_up["low"], 4),
    up_high         = round(a_up["high"], 4),
    AUC_down_arm    = round(a_down["AUC"], 4),
    down_low        = round(a_down["low"], 4),
    down_high       = round(a_down["high"], 4),
    P_down_vs_panel = signif(p_dp, 3),
    P_up_vs_panel   = signif(p_up, 3),
    P_down_vs_up    = signif(p_du, 3),
    down_gt_panel   = a_down["AUC"] > a_panel["AUC"],
    genes_matched   = sprintf("up %d/17, down %d/3", s$n_up, s$n_down),
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  gn <- do.call(rbind, lapply(c(UP, DOWN), function(g) {
    if (!g %in% rownames(s$mat)) return(NULL)
    v  <- as.numeric(s$mat[g, ok])
    m1 <- mean(v[y == 1], na.rm = TRUE)
    m0 <- mean(v[y == 0], na.rm = TRUE)
    data.frame(cohort = cohort, gene = g,
               arm = if (g %in% DOWN) "DOWN" else "UP",
               mean_MSI = round(m1, 3), mean_MSS = round(m0, 3),
               diff_MSI_minus_MSS = round(m1 - m0, 3),
               higher_in = if (m1 > m0) "MSI" else "MSS",
               stringsAsFactors = FALSE, row.names = NULL)
  }))

  sc <- data.frame(
    cohort = cohort,
    sample = colnames(s$mat)[ok],
    mmr    = ifelse(y == 1, "MSI", "MSS"),
    mean_up   = round(s$mean_up[ok], 4),
    mean_down = round(s$mean_down[ok], 4),
    up_arm    = round(s$up_arm[ok], 4),
    down_arm  = round(s$down_arm[ok], 4),
    panel     = round(s$panel[ok], 4),
    stringsAsFactors = FALSE, row.names = NULL
  )

  list(byc = byc, gn = gn, sc = sc)
}

# ---------------------------------------------------------------- main
say("external_arm_auc.R")
say("  R version : ", R.version.string)
say("  pROC      : ", as.character(packageVersion("pROC")))
say("  output    : ", OUT_DIR)
say("  UP genes  : ", length(UP))
say("  DOWN genes: ", length(DOWN))

data(GSE13294_eset, package = "curatedCRCData")
data(GSE13067_eset, package = "curatedCRCData")

r1 <- run_cohort("GSE13294", GSE13294_eset)
r2 <- run_cohort("GSE13067", GSE13067_eset)

byc_all <- rbind(r1$byc, r2$byc)
gene_all <- rbind(r1$gn, r2$gn)
score_all <- rbind(r1$sc, r2$sc)

utils::write.csv(byc_all,   file.path(OUT_DIR, "external_arm_auc_by_cohort.csv"), row.names = FALSE)
utils::write.csv(gene_all,  file.path(OUT_DIR, "external_arm_auc_genes.csv"),     row.names = FALSE)
utils::write.csv(score_all, file.path(OUT_DIR, "external_arm_auc_scores.csv"),    row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "session_info.txt"))

say("")
say("=== summary ===")
print(byc_all[, c("cohort", "n", "n_MSI", "n_MSS", "AUC_panel",
                  "AUC_up_arm", "AUC_down_arm", "P_down_vs_panel",
                  "down_gt_panel")], row.names = FALSE)
say("")
say("written: external_arm_auc_by_cohort.csv, external_arm_auc_genes.csv,")
say("         external_arm_auc_scores.csv, session_info.txt, external_arm_auc_log.txt")

writeLines(log_lines, file.path(OUT_DIR, "external_arm_auc_log.txt"))
say("done -> ", OUT_DIR)
