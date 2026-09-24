# Usage: Rscript cin_signatures_drews.R <input.tsv> <output.json> <hg19|hg38>
# Input columns: chromosome, start, end, segVal, sample (absolute copy number).
# Every failure, including a missing package, is written to <output.json> as {"error": ...}.
args <- commandArgs(trailingOnly = TRUE)
input <- args[1]; output <- args[2]; build <- args[3]
result <- tryCatch({
  suppressPackageStartupMessages({
    library(jsonlite)
    library(CINSignatureQuantification)
  })
  segs <- read.table(input, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                     colClasses = c("character", "numeric", "numeric", "numeric", "character"))
  requested <- unique(segs$sample)
  quant <- quantifyCNSignatures(segs, experimentName = "onca", method = "drews",
                                cores = 1, build = build)
  act <- getActivities(quant)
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
