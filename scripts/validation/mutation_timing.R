# Time the copy-number gains of ONE tumour with MutationTimeR (Gerstung et al., Nature 2020).
# Usage: Rscript mutation_timing.R <snvs.tsv> <segments.tsv> <purity> <sex: female|male> <out.tsv>
#   snvs.tsv     chr, pos, ref, alt, t_ref_count, t_alt_count   (SNVs only)
#   segments.tsv chr, start, end, major, minor                  (clonal ASCAT allele-specific)
# Writes one row per segment. Segment clonal_frequency = purity; one clonal SNV cluster
# (no subclonal architecture is available for MC3, so the clusters data.frame has one row).
# No WGD column is written: every tumour here is selected because Onca calls it doubled, and
# MutationTimeR's own classWgd() needs a total_cn column this input does not carry.
suppressPackageStartupMessages({
  library(MutationTimeR)
  library(VariantAnnotation)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("usage: mutation_timing.R snvs segments purity sex out")
purity <- as.numeric(args[3])
sex <- args[4]

snv <- read.delim(args[1], stringsAsFactors = FALSE, colClasses = c(chr = "character"))
seg <- read.delim(args[2], stringsAsFactors = FALSE, colClasses = c(chr = "character"))
if (nrow(snv) == 0) stop("no SNVs for this tumour")
if (nrow(seg) == 0) stop("no segments for this tumour")

bb <- GRanges(seg$chr, IRanges(seg$start, seg$end),
              major_cn = as.integer(seg$major), minor_cn = as.integer(seg$minor),
              clonal_frequency = purity)

vr <- VRanges(seqnames = snv$chr, ranges = IRanges(snv$pos, width = 1),
              ref = snv$ref, alt = snv$alt,
              totalDepth = snv$t_ref_count + snv$t_alt_count, altDepth = snv$t_alt_count)
sampleNames(vr) <- "SAMPLE"
vcf <- as(vr, "VCF")
info(header(vcf)) <- rbind(info(header(vcf)), DataFrame(
  Number = 1, Type = "Integer",
  Description = c("Tumour ref count", "Tumour alt count"),
  row.names = c("t_ref_count", "t_alt_count")))
info(vcf)$t_alt_count <- altDepth(vr)
info(vcf)$t_ref_count <- totalDepth(vr) - altDepth(vr)

clusters <- data.frame(cluster = 1, proportion = purity, n_ssms = nrow(snv))
set.seed(1)
mt <- mutationTime(vcf, bb, clusters = clusters, purity = purity, gender = sex, n.boot = 50)

tm <- as.data.frame(mt$T)
cls <- as.character(mt$V$CLS)
cnid <- as(mt$V$CNID, "list")
seg_of <- vapply(cnid, function(x) if (length(x) > 0) x[1] else NA_integer_, integer(1))
count_cls <- function(label) {
  tab <- table(factor(seg_of[!is.na(cls) & cls == label], levels = seq_along(bb)))
  as.integer(tab)
}
clonal <- count_cls("clonal [early]") + count_cls("clonal [late]") + count_cls("clonal [NA]")

out <- data.frame(
  chromosome = as.character(seqnames(bb)), start = start(bb), end = end(bb),
  major = bb$major_cn, minor = bb$minor_cn,
  n_snv = tm$n.snv_mnv, n_clonal_snv = clonal,
  n_early = count_cls("clonal [early]"), n_late = count_cls("clonal [late]"),
  time = tm$time, time_lo = tm$time.lo, time_up = tm$time.up,
  time_2nd = tm$time.2nd, time_2nd_lo = tm$time.2nd.lo, time_2nd_up = tm$time.2nd.up,
  timing_class = as.character(tm$type), timing_tier = as.character(tm$time.star),
  purity = purity,
  stringsAsFactors = FALSE
)
write.table(out, args[5], sep = "\t", quote = FALSE, row.names = FALSE, na = "")
