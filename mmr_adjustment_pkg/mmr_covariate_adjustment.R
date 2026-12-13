#!/usr/bin/env Rscript
# =============================================================================
# mmr_covariate_adjustment.R
#
# Reviewer comment
#   "In colorectal cancer, tumour location and histological differentiation are
#    important clinical and pathological characteristics. I think their potential
#    influence on the association between the panel score and MMR status deserves
#    further consideration."
#
# What this script does
#   It extends the logistic model of mismatch repair (MMR) status in GSE39582,
#   which is the only one of the three cohorts that carries the clinicopathological
#   and molecular annotations required for this analysis. Five nested models are
#   fitted, each adding one block of covariates, and the odds ratio per standard
#   deviation of the panel score is reported for each.
#
#   M1  panel
#   M2  panel + age + sex + TNM stage + adjuvant chemotherapy   (model in manuscript)
#   M3  M2 + tumour location (proximal versus distal)
#   M4  M3 + BRAF mutation + KRAS mutation
#   M5  M4 + CIMP status + CIN status
#
# Panel score
#   The score is computed exactly as in the main analysis of the manuscript:
#     * GEO series matrix, GPL570, probes annotated to the 20 panel genes
#     * log2(x + 1) applied when the value range exceeds 50
#     * per gene, the probe with the highest mean expression is retained
#     * per gene z-score across samples, then
#       panel = mean(z[17 UP]) - mean(z[3 DOWN])
#
#   The outcome is dMMR versus pMMR, with pMMR as the reference level, so an odds
#   ratio above 1 means that a higher panel score is associated with a higher
#   probability of dMMR.
#
# Limitations recorded by the script
#   Histological grade and mucinous histology are not reported at the sample level
#   in any of the three cohorts, and cannot be tested here.
#
# Inputs (read only)
#   --gse39582 /path/to/GSE39582_series_matrix.txt.gz
#
# Outputs (written to --output)
#   mmr_adjustment_models.csv         odds ratio per standard deviation, per model
#   mmr_adjustment_crosstabs.csv      covariate by MMR status
#   mmr_adjustment_descriptives.csv   covariate distributions in analysed tumours
#   mmr_adjustment_log.txt            console log
#   session_info.txt                  sessionInfo() of the run
#
# Usage
#   Rscript mmr_covariate_adjustment.R \
#       --gse39582 /path/to/GSE39582_series_matrix.txt.gz \
#       --output   /path/to/output_directory
#
#   --output defaults to ./mmr_adjustment_output
# =============================================================================

suppressPackageStartupMessages({
  need <- c("pROC", "AnnotationDbi", "hgu133plus2.db")
  miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) {
    stop(paste0(
      "Missing R package(s): ", paste(miss, collapse = ", "), "\n",
      "Install with:\n",
      "  install.packages('BiocManager')\n",
      "  BiocManager::install(c('pROC', 'AnnotationDbi', 'hgu133plus2.db'))\n",
      "Then re-run this script."))
  }
  library(pROC)
  library(AnnotationDbi)
  library(hgu133plus2.db)
})

# ---------------------------------------------------------------- arguments
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (!is.na(i) && length(args) >= i + 1L) args[i + 1L] else default
}
GSE39582_FILE <- get_arg("--gse39582")
OUT_DIR       <- get_arg("--output", file.path(getwd(), "mmr_adjustment_output"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (is.null(GSE39582_FILE) || !file.exists(GSE39582_FILE)) {
  stop(paste0(
    "--gse39582 is required and must point to GSE39582_series_matrix.txt.gz.\n",
    "Download it with:\n",
    "  wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE39nnn/GSE39582/matrix/",
    "GSE39582_series_matrix.txt.gz"))
}

log_lines <- character()
say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n", sep = "")
  log_lines <<- c(log_lines, msg)
}

# ---------------------------------------------------------------- panel
UP   <- c("FXYD3", "CD55", "TSPAN1", "CYP3A5", "GSN", "PDZK1IP1", "AGR3", "MUC1",
          "PLAC8", "CEACAM1", "EMP1", "SDCBP2", "F3", "REG4", "FCGBP", "DUOX2",
          "KLK10")
DOWN <- c("BCL11A", "PABPC1L", "CPNE7")
stopifnot(length(UP) == 17L, length(DOWN) == 3L)

# ---------------------------------------------------------------- series matrix
read_gse39582 <- function(file, verbose = TRUE) {
  probe_map <- local({
    a <- suppressMessages(
      AnnotationDbi::select(hgu133plus2.db,
                            keys    = keys(hgu133plus2.db),
                            columns = "SYMBOL",
                            keytype = "PROBEID")
    )
    a <- a[!is.na(a$SYMBOL), ]
    a$SYMBOL <- toupper(a$SYMBOL)
    setNames(a$SYMBOL, a$PROBEID)
  })

  con <- gzfile(file, "rt")
  on.exit(try(close(con), silent = TRUE))

  hdr <- character()
  repeat {
    ln <- readLines(con, n = 1L, warn = FALSE)
    if (!length(ln)) break
    hdr <- c(hdr, ln)
    if (startsWith(ln, "!series_matrix_table_begin")) break
    if (length(hdr) > 30000L) stop("header too long; table_begin not found")
  }

  split_row <- function(x) gsub('^"|"$', "", strsplit(x, "\t", fixed = TRUE)[[1]])
  srows  <- hdr[grepl("^!Sample_", hdr)]
  stags  <- sub("\t.*$", "", srows)
  smat   <- lapply(srows, split_row)
  ncol_v <- vapply(smat, length, integer(1))
  keep   <- ncol_v == max(ncol_v)
  smat   <- smat[keep]; stags <- stags[keep]
  ch <- do.call(rbind, smat)[, -1, drop = FALSE]

  clin <- data.frame(gsm = ch[match("!Sample_geo_accession", stags), ],
                     stringsAsFactors = FALSE)
  ch_rows <- which(stags == "!Sample_characteristics_ch1")
  if (!length(ch_rows)) stop("no !Sample_characteristics_ch1 block in the matrix")
  vals <- ch[ch_rows, , drop = FALSE]
  pref <- sub(":.*$", "", vals[, 1])
  for (k in seq_len(nrow(vals))) {
    clin[[pref[k]]] <- sub("^[^:]*:\\s*", "", vals[k, ])
  }

  mx_hdr <- readLines(con, n = 1L, warn = FALSE)
  mx_ids <- gsub('"', "", strsplit(mx_hdr, "\t", fixed = TRUE)[[1]][-1])
  if (!identical(mx_ids, clin$gsm)) clin <- clin[match(mx_ids, clin$gsm), ]

  target_probes <- names(probe_map)[probe_map %in% c(UP, DOWN)]
  kept <- list()
  repeat {
    lines <- readLines(con, n = 4000L, warn = FALSE)
    lines <- lines[nzchar(lines) & lines != "!series_matrix_table_end"]
    if (!length(lines)) break
    ids <- gsub('"', "", sub("\t.*$", "", lines))
    idx <- which(ids %in% target_probes)
    if (length(idx)) {
      sp <- strsplit(lines[idx], "\t", fixed = TRUE)
      for (k in seq_along(sp)) {
        v <- suppressWarnings(as.numeric(gsub('"', "", sp[[k]][-1])))
        if (length(v) == length(mx_ids)) kept[[ids[idx][k]]] <- v
      }
    }
  }
  if (!length(kept)) stop("no probes captured for the 20 panel genes")

  expr <- do.call(rbind, kept)
  rownames(expr) <- names(kept)
  colnames(expr) <- mx_ids

  rng <- range(expr, na.rm = TRUE)
  transformed <- rng[2] > 50
  if (transformed) expr <- log2(expr + 1)
  if (verbose) {
    cat(sprintf("  samples: %d ; probes captured: %d ; value range %.2f-%.2f%s\n",
                ncol(expr), nrow(expr), rng[1], rng[2],
                if (transformed) " (log2 applied)" else ""))
  }

  g <- probe_map[rownames(expr)]
  ok <- !is.na(g) & g %in% c(UP, DOWN)
  expr <- expr[ok, , drop = FALSE]; g <- g[ok]
  emean <- rowMeans(expr, na.rm = TRUE)
  ord <- order(g, -emean)
  expr <- expr[ord, , drop = FALSE]; g <- g[ord]
  keep1 <- !duplicated(g)
  expr <- expr[keep1, , drop = FALSE]; g <- g[keep1]
  rownames(expr) <- g

  mu  <- rowMeans(expr, na.rm = TRUE)
  sdv <- apply(expr, 1, sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  z <- (expr - mu) / sdv

  up_ok <- intersect(UP, rownames(z))
  dn_ok <- intersect(DOWN, rownames(z))
  panel <- colMeans(z[up_ok, , drop = FALSE]) - colMeans(z[dn_ok, , drop = FALSE])
  if (verbose) cat(sprintf("  genes scored: up %d/17, down %d/3\n",
                           length(up_ok), length(dn_ok)))

  list(clin = clin, panel = as.numeric(panel))
}

say("mmr_covariate_adjustment.R")
say("  R version : ", R.version.string)
say("  pROC      : ", as.character(packageVersion("pROC")))
say("  output    : ", OUT_DIR)

obj <- read_gse39582(GSE39582_FILE)
clin <- obj$clin
clin$panel <- obj$panel

# ---------------------------------------------------------------- tidy
clean <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("N/A", "NA", "", "n/a", "NaN", "-", "+")] <- NA
  x
}
clean_status <- function(x, keep = c("-", "+")) {
  x <- trimws(as.character(x))
  x[x %in% c("N/A", "NA", "", "n/a", "NaN")] <- NA
  x
}

say("")
say("=== covariate distributions (all samples in the matrix) ===")
dist_vars <- c("dataset", "mmr.status", "tumor.location", "tnm.stage", "Sex",
               "chemotherapy.adjuvant", "braf.mutation", "kras.mutation",
               "cimp.status", "cin.status")
for (v in dist_vars) {
  if (!v %in% colnames(clin)) { say("  ", v, " : NOT PRESENT"); next }
  x <- trimws(as.character(clin[[v]]))
  tb <- table(x, useNA = "ifany")
  say("  ", v, " : ", paste(names(tb), as.integer(tb), sep = "=", collapse = ", "))
}

d <- data.frame(
  panel   = clin$panel,
  mmr     = clean(clin$`mmr.status`),
  dataset = clean(clin$dataset),
  loc     = clean(clin$`tumor.location`),
  stage   = clean(clin$`tnm.stage`),
  sex     = clean(clin$Sex),
  chemo   = clean(clin$`chemotherapy.adjuvant`),
  braf    = clean(clin$`braf.mutation`),
  kras    = clean(clin$`kras.mutation`),
  cimp    = clean_status(clin$`cimp.status`),
  cin     = clean_status(clin$`cin.status`),
  age     = suppressWarnings(as.numeric(clean(clin$`age.at.diagnosis (year)`))),
  stringsAsFactors = FALSE
)

# tumours with an MMR call; normal mucosa is excluded
d <- d[!is.na(d$dataset) & d$dataset != "Non Tumoral" & !is.na(d$mmr), ]
say("")
say("=== analysis frame ===")
say("  tumours with MMR annotation: ", nrow(d),
    " (dMMR ", sum(d$mmr == "dMMR"), ", pMMR ", sum(d$mmr == "pMMR"), ")")

d$y       <- as.integer(d$mmr == "dMMR")
d$stage_f <- factor(d$stage, levels = c("0", "1", "2", "3", "4"))
d$sex_f   <- stats::relevel(factor(d$sex), ref = "Female")
d$chemo_f <- stats::relevel(factor(d$chemo), ref = "N")
d$loc_f   <- stats::relevel(factor(d$loc), ref = "distal")
d$braf_f  <- stats::relevel(factor(d$braf), ref = "WT")
d$kras_f  <- stats::relevel(factor(d$kras), ref = "WT")
d$cimp_f  <- factor(d$cimp)
d$cin_f   <- factor(d$cin)
d$panel_z <- as.numeric(scale(d$panel))

# ---------------------------------------------------------------- descriptive tables
ct <- function(a, b, name) {
  tb <- table(a, b, useNA = "ifany")
  df <- as.data.frame(tb, stringsAsFactors = FALSE)
  names(df) <- c("level", "mmr", "n")
  df$variable <- name
  df[, c("variable", "level", "mmr", "n")]
}
cross <- rbind(
  ct(d$loc_f,  d$mmr, "tumor.location"),
  ct(d$stage_f, d$mmr, "tnm.stage"),
  ct(d$braf_f, d$mmr, "braf.mutation"),
  ct(d$kras_f, d$mmr, "kras.mutation"),
  ct(d$cimp_f, d$mmr, "cimp.status"),
  ct(d$cin_f,  d$mmr, "cin.status")
)
utils::write.csv(cross, file.path(OUT_DIR, "mmr_adjustment_crosstabs.csv"), row.names = FALSE)

say("")
say("=== dMMR proportion by tumour location (%) ===")
print(round(prop.table(table(d$loc_f, d$y), 1) * 100, 1))
say("")
say("=== dMMR proportion by BRAF status (%) ===")
print(round(prop.table(table(d$braf_f, d$y), 1) * 100, 1))

# ---------------------------------------------------------------- models
fit_model <- function(form, label, dat) {
  vars <- all.vars(form)
  dat  <- dat[stats::complete.cases(dat[, vars, drop = FALSE]), ]
  if (sum(dat$y) < 10) {
    say("  ", label, ": fewer than 10 events, model skipped")
    return(NULL)
  }
  f  <- stats::glm(form, data = dat, family = stats::binomial())
  co <- summary(f)$coefficients
  b  <- co["panel_z", "Estimate"]
  se <- co["panel_z", "Std. Error"]
  p  <- co["panel_z", "Pr(>|z|)"]
  a  <- pROC::auc(pROC::roc(dat$y, dat$panel_z, quiet = TRUE, direction = "<"))
  say(sprintf("  %-46s n=%3d events=%2d  OR/SD=%.2f (%.2f-%.2f)  P=%.2g",
              label, nrow(dat), sum(dat$y),
              exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), p))
  data.frame(
    model     = label,
    n         = nrow(dat),
    n_dMMR    = sum(dat$y),
    OR_per_SD = round(exp(b), 3),
    CI_low    = round(exp(b - 1.96 * se), 3),
    CI_high   = round(exp(b + 1.96 * se), 3),
    P         = signif(p, 3),
    AUC_panel_only = round(as.numeric(a), 3),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

say("")
say("=== logistic models for dMMR (outcome: dMMR versus pMMR) ===")
models <- list(
  fit_model(y ~ panel_z,
            "M1 panel only", d),
  fit_model(y ~ panel_z + age + sex_f + stage_f + chemo_f,
            "M2 panel + age + sex + stage + chemo", d),
  fit_model(y ~ panel_z + age + sex_f + stage_f + chemo_f + loc_f,
            "M3 M2 + tumour location", d),
  fit_model(y ~ panel_z + age + sex_f + stage_f + chemo_f + loc_f + braf_f + kras_f,
            "M4 M3 + BRAF + KRAS", d),
  fit_model(y ~ panel_z + age + sex_f + stage_f + chemo_f + loc_f + braf_f + kras_f +
              cimp_f + cin_f,
            "M5 M4 + CIMP + CIN", d)
)

res <- do.call(rbind, Filter(Negate(is.null), models))
if (!is.null(res)) {
  utils::write.csv(res, file.path(OUT_DIR, "mmr_adjustment_models.csv"), row.names = FALSE)
  say("")
  say("=== summary ===")
  print(res, row.names = FALSE)
}

# descriptives in the analysed tumours
desc <- do.call(rbind, lapply(c("loc", "stage", "sex", "chemo", "braf", "kras",
                                "cimp", "cin"), function(v) {
  tb <- table(d[[v]], useNA = "ifany")
  data.frame(variable = v, level = names(tb), n = as.integer(tb),
             stringsAsFactors = FALSE, row.names = NULL)
}))
utils::write.csv(desc, file.path(OUT_DIR, "mmr_adjustment_descriptives.csv"), row.names = FALSE)

say("")
say("note: histological grade and mucinous histology are not reported at the sample")
say("      level in any of the three cohorts and could not be tested.")

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "session_info.txt"))
writeLines(log_lines, file.path(OUT_DIR, "mmr_adjustment_log.txt"))

say("")
say("written: mmr_adjustment_models.csv, mmr_adjustment_crosstabs.csv,")
say("         mmr_adjustment_descriptives.csv, session_info.txt, mmr_adjustment_log.txt")
say("done -> ", OUT_DIR)
