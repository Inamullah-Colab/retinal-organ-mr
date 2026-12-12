args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
scratch <- args[1]
out <- args[2]
data <- args[3]
read <- function(path) read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
write <- function(x, name) write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
ids <- c("C100001869", "C100008991", "C100004328", "C229")
catalog <- read(file.path(data, "phenotypes.tsv"))
retina <- read(file.path(out, "01_instrument_audit.tsv"))
positions <- read(file.path(scratch, "targets.tsv"))
stopifnot(!anyDuplicated(positions$snp), setequal(positions$snp, retina$snp))
retina$pos38 <- positions$start38[match(retina$snp, positions$snp)]
# METSIM reports minor-allele frequency. Effect orientation still comes from the alleles.
align <- function(id) {
  y <- read(file.path(scratch, paste0(id, ".tsv")))
  result <- lapply(seq_len(nrow(retina)), function(i) {
    x <- retina[i, ]
    hit <- subset(y, chrom == x$chr & pos == x$pos38 & rsids == x$snp &
                    ((ref == x$oa & alt == x$ea) | (alt == x$oa & ref == x$ea)))
    z <- data.frame(metabolite = id, snp = x$snp, chr = x$chr, pos38 = x$pos38,
                    ea = x$ea, oa = x$oa, bx = x$bx, sx = x$sx, F = x$F, eaf_x = x$eaf_x,
                    by = NA_real_, sy = NA_real_, maf_y = NA_real_, maf_diff = NA_real_,
                    chd_pilot_instrument = x$status == "retained", status = "unmatched_or_ambiguous")
    if (nrow(hit) != 1L) return(z)
    z$by <- if (hit$alt == x$ea) hit$beta else -hit$beta
    z$sy <- hit$sebeta
    z$maf_y <- hit$maf
    z$maf_diff <- abs(min(x$eaf_x, 1 - x$eaf_x) - hit$maf)
    ok <- all(is.finite(c(z$by, z$sy, z$maf_y, z$bx, z$sx, z$maf_diff))) &&
      z$sy > 0 && z$sx > 0 && z$maf_y > 0 && z$maf_y <= .5 && x$p_x < 5e-8 &&
      z$F >= 10 && !paste0(z$ea, z$oa) %in% c("AT", "TA", "CG", "GC")
    z$status <- if (!ok) "invalid_or_weak" else if (z$maf_diff > .10) "MAF_difference" else "retained"
    z
  })
  do.call(rbind, result)
}
source(file.path(out, "fit_univariable_mr.R"))
audit <- do.call(rbind, lapply(ids, align))
results <- do.call(rbind, lapply(ids, function(id) {
  all_iv <- subset(audit, metabolite == id & status == "retained")
  shared_iv <- subset(all_iv, chd_pilot_instrument)
  label <- catalog$phenostring[catalog$phenocode == id]
  stopifnot(length(label) == 1L)
  rbind(data.frame(id, metabolite=label, analysis="same_CHD_pilot_instruments", fit(shared_iv)),
        data.frame(id, metabolite=label, analysis="all_exposure_leads_after_METSIM_QC", fit(all_iv)))
}))
results$p_holm_four <- ave(results$p, results$analysis, FUN=function(p) p.adjust(p, "holm", n=4))
write(audit, "01_metsim_instruments.tsv")
write(results, "01_metsim_mr.tsv")
