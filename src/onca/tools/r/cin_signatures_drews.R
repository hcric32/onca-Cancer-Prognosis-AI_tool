# Usage: Rscript cin_signatures_drews.R <input.tsv> <output.json> <hg19|hg38>
# Input columns: chromosome, start, end, segVal, sample (absolute copy number).
# Every failure, including a missing package, is written to <output.json> as {"error": ...}.
# When every sample is too quiet after the package's own smoothing and filtering, it warns
# (NO_SAMPLES) and then stops; that is returned as "all excluded", not as an error.
NO_SAMPLES <- "no samples with sufficient copy number alteration counts"
args <- commandArgs(trailingOnly = TRUE)
input <- args[1]; output <- args[2]; build <- args[3]
result <- tryCatch({
  suppressPackageStartupMessages({
    library(jsonlite)
    library(CINSignatureQuantification)
  })
  segs <- read.table(input, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                     quote = "", comment.char = "", na.strings = character(0),
                     colClasses = c("character", "numeric", "numeric", "numeric", "character"))
  requested <- unique(segs$sample)
  all_quiet <- FALSE
  act <- tryCatch(
    withCallingHandlers(
      getActivities(quantifyCNSignatures(segs, experimentName = "onca", method = "drews",
                                         cores = 1, build = build)),
      warning = function(w) {
        if (grepl(NO_SAMPLES, conditionMessage(w), fixed = TRUE)) all_quiet <<- TRUE
      }),
    error = function(e) if (all_quiet) NULL else stop(e))
  kept <- intersect(requested, rownames(act))
  activities <- lapply(setNames(kept, kept), function(s) as.list(act[s, ]))
  list(package_version = as.character(packageVersion("CINSignatureQuantification")),
       activities = activities,
       excluded = I(setdiff(requested, kept)))
}, error = function(e) list(error = conditionMessage(e)))
if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(result, output, auto_unbox = TRUE, digits = NA)
} else {
  # jsonlite itself is missing: write the error object by hand.
  msg <- if (is.null(result$error)) "jsonlite is not installed" else result$error
  msg <- gsub("\\\\", "\\\\\\\\", msg)
  msg <- gsub("\"", "\\\\\"", msg)
  msg <- gsub("[\r\n\t]", " ", msg)
  writeLines(paste0("{\"error\": \"", msg, "\"}"), output)
}
