# Convert the Drews et al. 2022 authors' TCGA input segments (0_TCGA_Segments_dCIN.rds,
# markowetzlab/Drews2022_CIN_Compendium) to the TSV read by the CIN unrounded-input
# concordance check. Data stays in ONCA_DATA_DIR; nothing is written to the repo.
# Usage: Rscript scripts/validation/convert_drews_segments.R [<in.rds> [<out.tsv>]]
args <- commandArgs(trailingOnly = TRUE)
data_dir <- Sys.getenv("ONCA_DATA_DIR", path.expand("~/onca-data"))
input <- if (length(args) >= 1) args[1] else
  file.path(data_dir, "validation", "drews_inputs", "0_TCGA_Segments_dCIN.rds")
output <- if (length(args) >= 2) args[2] else
  file.path(data_dir, "validation", "drews2022_tcga_segments.tsv")
segs <- as.data.frame(readRDS(input))
stopifnot(identical(colnames(segs), c("chromosome", "start", "end", "segVal", "sample")))
segs$chromosome <- as.character(segs$chromosome)
segs$sample <- as.character(segs$sample)
segs$start <- format(segs$start, scientific = FALSE, trim = TRUE)
segs$end <- format(segs$end, scientific = FALSE, trim = TRUE)
write.table(segs, output, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("%d segments, %d samples, %.1f%% whole-number segVal -> %s\n", nrow(segs),
            length(unique(segs$sample)), 100 * mean(segs$segVal == round(segs$segVal)), output))
