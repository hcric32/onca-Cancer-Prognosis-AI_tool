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

snv <- read.delim(args[1], stringsAsFactors = FALSE, colClasses = c(pool_id = "character", ref = "character", alt = "character"))
pools <- read.delim(args[2], stringsAsFactors = FALSE, colClasses = c(pool_id = "character"))
if (nrow(snv) == 0) stop("no SNVs for this tumour")
if (nrow(pools) == 0) stop("no pools for this tumour")

pools$contig <- paste0("P", seq_len(nrow(pools)))
snv$contig <- pools$contig[match(snv$pool_id, pools$pool_id)]
if (anyNA(snv$contig)) stop("SNV with a pool_id absent from pools.tsv")

# One mutationTime call per pool inside tryCatch: a pool that fails gets an NA row with r_error
# set, so the Python side can apply the fallback per pool, not per tumour. NOTE n_clonal_snv:
# with a single cluster at purity, MutationTimeR calls an SNV "clonal" when its posterior is
# defined; it is the number of SNVs that entered the timing, not a verified clonal count
# (subclonal SNVs are forced to multiplicity 1, which biases times late).
na_row <- function(pool_id, err) {
  data.frame(
    pool_id = pool_id, n_snv = NA_integer_, n_clonal_snv = NA_integer_, n_early = NA_integer_,
    n_late = NA_integer_, time = NA_real_, time_lo = NA_real_, time_up = NA_real_,
    time_2nd = NA_real_, time_2nd_lo = NA_real_, time_2nd_up = NA_real_,
    timing_class = NA_character_, timing_tier = NA_character_, purity = purity,
    r_error = err, stringsAsFactors = FALSE
  )
}

time_pool <- function(i) {
  cn <- pools$contig[i]
  s <- snv[snv$contig == cn, , drop = FALSE]
  bb <- GRanges(cn, IRanges(1L, as.integer(max(s$pos, 1L))),
                major_cn = as.integer(pools$major[i]), minor_cn = as.integer(pools$minor[i]),
                clonal_frequency = purity)
  vr <- VRanges(seqnames = cn, ranges = IRanges(s$pos, width = 1),
                ref = s$ref, alt = s$alt,
                totalDepth = s$t_ref_count + s$t_alt_count, altDepth = s$t_alt_count)
  sampleNames(vr) <- "SAMPLE"
  vcf <- as(vr, "VCF")
  info(header(vcf)) <- rbind(info(header(vcf)), DataFrame(
    Number = 1, Type = "Integer",
    Description = c("Tumour ref count", "Tumour alt count"),
    row.names = c("t_ref_count", "t_alt_count")))
  info(vcf)$t_alt_count <- altDepth(vr)
  info(vcf)$t_ref_count <- totalDepth(vr) - altDepth(vr)
  clusters <- data.frame(cluster = 1, proportion = purity, n_ssms = nrow(s))
  set.seed(1)
  mt <- mutationTime(vcf, bb, clusters = clusters, purity = purity, gender = sex, n.boot = n_boot)
  tm <- as.data.frame(mt$T)
  cls <- as.character(mt$V$CLS)
  n_of <- function(label) sum(!is.na(cls) & cls == label)
  data.frame(
    pool_id = pools$pool_id[i],
    n_snv = tm$n.snv_mnv[1],
    n_clonal_snv = n_of("clonal [early]") + n_of("clonal [late]") + n_of("clonal [NA]"),
    n_early = n_of("clonal [early]"), n_late = n_of("clonal [late]"),
    time = tm$time[1], time_lo = tm$time.lo[1], time_up = tm$time.up[1],
    time_2nd = tm$time.2nd[1], time_2nd_lo = tm$time.2nd.lo[1], time_2nd_up = tm$time.2nd.up[1],
    timing_class = as.character(tm$type[1]), timing_tier = as.character(tm$time.star[1]),
    purity = purity, r_error = "", stringsAsFactors = FALSE
  )
}

rows <- lapply(seq_len(nrow(pools)), function(i) {
  tryCatch(time_pool(i), error = function(e) {
    na_row(pools$pool_id[i], gsub("[	
]+", " ", conditionMessage(e)))
  })
})
out <- do.call(rbind, rows)
write.table(out, args[5], sep = "	", quote = FALSE, row.names = FALSE, na = "")
