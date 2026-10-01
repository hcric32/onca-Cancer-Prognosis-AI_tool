# CIN rounding investigation (validation log, 2026-10-01): run CINSignatureQuantification on the
# Drews authors' own unrounded TCGA segments (E1) and on the same segments rounded to whole
# numbers (E2); compare activities and sample-by-component features with the published values.
# Inputs in ONCA_DATA_DIR/validation/drews_inputs (see log entry for URLs and sha256).
suppressPackageStartupMessages({ library(CINSignatureQuantification); library(data.table) })
D <- file.path(Sys.getenv("ONCA_DATA_DIR", path.expand("~/onca-data")), "validation", "drews_inputs")
O <- file.path(D, "spike_out"); dir.create(O, showWarnings = FALSE)
segs <- as.data.frame(readRDS(file.path(D, "0_TCGA_Segments_dCIN.rds")))
segs$chromosome <- as.character(segs$chromosome); segs$sample <- as.character(segs$sample)
pub_thr <- readRDS(file.path(D, "activities_thresh.rds"))
pub_raw <- readRDS(file.path(D, "activities_raw.rds"))
pub_sxc <- readRDS(file.path(D, "TCGA_SxC_input.rds"))

run <- function(s, tag) {
  t0 <- Sys.time()
  q <- quantifyCNSignatures(s, experimentName = tag, method = "drews", cores = 1, build = "hg19")
  res <- list(thr = getActivities(q), raw = getActivities(q, type = "raw"),
              sxc = getSampleByComponent(q))
  saveRDS(res, file.path(O, paste0(tag, ".rds")))
  cat(tag, "done in", format(Sys.time() - t0), "\n")
  res
}

cmp <- function(mine, pub, label) {
  ids <- intersect(rownames(mine), rownames(pub))
  cols <- intersect(colnames(mine), colnames(pub))
  rho <- sapply(cols, function(k) {
    a <- mine[ids, k]; b <- pub[ids, k]
    if (sd(a) == 0 || sd(b) == 0) return(NA_real_)
    suppressWarnings(cor(a, b, method = "spearman"))
  })
  const <- names(rho)[is.na(rho)]
  cat(sprintf("%-14s n=%d median rho=%.3f  min=%.3f  constant=%s  max|diff|=%.3g\n", label,
              length(ids), median(rho, na.rm = TRUE), min(rho, na.rm = TRUE),
              paste(const, collapse = ","), max(abs(mine[ids, cols] - pub[ids, cols]))))
  print(round(rho, 3))
  invisible(rho)
}

e1 <- run(segs, "E1_unrounded")
r <- segs; r$segVal <- round(r$segVal)
e2 <- run(r, "E2_rounded")

for (e in list(list(e1, "E1"), list(e2, "E2"))) {
  x <- e[[1]]; n <- e[[2]]
  cmp(x$thr, pub_thr, paste(n, "thresh"))
  cmp(x$raw, pub_raw, paste(n, "raw"))
  cmp(x$sxc, pub_sxc, paste(n, "SxC"))
}
