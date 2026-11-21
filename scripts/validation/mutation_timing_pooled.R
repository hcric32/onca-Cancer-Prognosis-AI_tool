# Time POOLED units of ONE tumour with MutationTimeR (Gerstung et al., Nature 2020), PCAWG-style:
# the SNVs of a unit (all 2:2 SNVs of the tumour, or one arm's dominant-state SNVs) are put on one
# synthetic contig under ONE synthetic segment with the unit's major/minor, and timed once.
# Usage: Rscript mutation_timing_pooled.R <snvs.tsv> <pools.tsv> <purity> <sex> <out.tsv> <n.boot>
#   snvs.tsv  pool_id, pos, ref, alt, t_ref_count, t_alt_count   (pos = 1..n within the pool)
#   pools.tsv pool_id, major, minor                              (one row per pool)
# Writes one row per pool. Clonal_frequency = purity; one clonal SNV cluster (as the per-segment
# script). Separate from mutation_timing.R, which is left untouched.
suppressPackageStartupMessages({
  library(MutationTimeR)
  library(VariantAnnotation)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) stop("usage: mutation_timing_pooled.R snvs pools purity sex out n.boot")
purity <- as.numeric(args[3])
sex <- args[4]
n_boot <- as.integer(args[6])

snv <- read.delim(args[1], stringsAsFactors = FALSE, colClasses = c(pool_id = "character"))
pools <- read.delim(args[2], stringsAsFactors = FALSE, colClasses = c(pool_id = "character"))
if (nrow(snv) == 0) stop("no SNVs for this tumour")
if (nrow(pools) == 0) stop("no pools for this tumour")

pools$contig <- paste0("P", seq_len(nrow(pools)))
snv$contig <- pools$contig[match(snv$pool_id, pools$pool_id)]
if (anyNA(snv$contig)) stop("SNV with a pool_id absent from pools.tsv")
width <- vapply(pools$contig, function(cn) max(snv$pos[snv$contig == cn], 1L), numeric(1))

bb <- GRanges(pools$contig, IRanges(1L, as.integer(width)),
              major_cn = as.integer(pools$major), minor_cn = as.integer(pools$minor),
              clonal_frequency = purity)

vr <- VRanges(seqnames = snv$contig, ranges = IRanges(snv$pos, width = 1),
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
mt <- mutationTime(vcf, bb, clusters = clusters, purity = purity, gender = sex, n.boot = n_boot)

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
  pool_id = pools$pool_id,
  n_snv = tm$n.snv_mnv, n_clonal_snv = clonal,
  n_early = count_cls("clonal [early]"), n_late = count_cls("clonal [late]"),
  time = tm$time, time_lo = tm$time.lo, time_up = tm$time.up,
  time_2nd = tm$time.2nd, time_2nd_lo = tm$time.2nd.lo, time_2nd_up = tm$time.2nd.up,
  timing_class = as.character(tm$type), timing_tier = as.character(tm$time.star),
  purity = purity,
  stringsAsFactors = FALSE
)
write.table(out, args[5], sep = "\t", quote = FALSE, row.names = FALSE, na = "")
