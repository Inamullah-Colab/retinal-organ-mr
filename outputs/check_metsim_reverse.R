args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
ref <- args[1]
scratch <- args[2]
out <- args[3]
source(file.path(out, "fit_univariable_mr.R"))
read <- function(path) read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
save <- function(x, name) write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE)
pilot <- file.path(ref, "research/mendelian_randomization/metsim_pilot_v1/outputs")
retina <- read(file.path(scratch, "retinal_associations.tsv"))
ids <- c("C100001869","C100008991","C100004328","C229")
catalog <- read(file.path(ref, "data/metabolomics/metsim_yin_2022/phenotypes.tsv"))

# Use the metabolite as the exposure here. Keep the retinal effect on that same allele.
harmonize <- function(id) {
  x <- read(file.path(pilot, "03_clumped", paste0(id, ".independent.tsv")))
  lifted <- read(file.path(pilot, "02_liftover_audit", paste0(id, ".liftover_audit.tsv")))
  key <- function(snp, chr, pos, ea, oa) paste(snp, chr, pos, ea, oa, sep=":")
  keys <- with(lifted, key(rsids_source, chr_grch37, pos_grch37, effect_allele_grch37, other_allele_grch37))
  j <- with(x, match(key(source_id, chr, pos_grch37_provisional, effect_allele, other_allele), keys))
  stopifnot(!anyNA(j), !anyDuplicated(x$reference_snp), !anyDuplicated(keys[j]),
            all(x$beta == lifted$beta_alt[j]), all(x$se == lifted$se[j]))
  z <- data.frame(id, snp=x$reference_snp, chr=x$chr, pos37=x$pos_grch37_provisional,
                  ea=x$effect_allele, oa=x$other_allele, px=x$p_original,
                  bx=x$beta, sx=x$se, F=(x$beta/x$se)^2, maf_x=lifted$maf[j])
  z$by <- z$sy <- z$eaf_y <- z$maf_difference <- z$retinal_info <- NA_real_
  z$status <- "missing_or_ambiguous_outcome"
  for (i in seq_len(nrow(z))) {
    v <- z[i, ]
    hit <- subset(retina, chr == v$chr & pos == v$pos37 & rsid == v$snp &
                    ((A2 == v$ea & A1 == v$oa) | (A1 == v$ea & A2 == v$oa)))
    if (nrow(hit) != 1L) next
    same <- hit$A2 == v$ea
    z$by[i] <- if (same) hit$beta else -hit$beta
    z$sy[i] <- hit$se
    z$eaf_y[i] <- if (same) hit$af else 1-hit$af
    z$maf_difference[i] <- abs(v$maf_x - min(hit$af,1-hit$af))
    z$retinal_info[i] <- hit$info
    ok <- all(is.finite(c(v$bx,v$sx,v$px,v$F,v$maf_x,hit$beta,hit$se,hit$af,hit$info))) &&
      v$sx > 0 && v$F >= 10 && v$px < 5e-8 && v$maf_x >= .01 && v$maf_x <= .5 &&
      hit$se > 0 && hit$af > 0 && hit$af < 1 && hit$info >= .3 &&
      !paste0(v$ea, v$oa) %in% c("AT","TA","CG","GC")
    z$status[i] <- if (!ok) "failed_variant_QC" else if (z$maf_difference[i] > .10) "MAF_difference" else "retained"
  }
  z
}

audit <- do.call(rbind, lapply(ids, harmonize))
results <- do.call(rbind, lapply(ids, function(id) {
  instruments <- audit[audit$id == id & audit$status == "retained", ]
  # Use the original reported METSIM exposure p values for instrument selection.
  label <- catalog$phenostring[catalog$phenocode == id]
  stopifnot(length(label) == 1L)
  rbind(data.frame(id, metabolite=label, threshold="5e-8_primary", fit(instruments)),
        data.frame(id, metabolite=label, threshold="7.2e-11_sensitivity", fit(subset(instruments, px < 7.2e-11))))
}))
results$p_holm_four <- ave(results$p, results$threshold, FUN=function(p) p.adjust(p, "holm", n=4))
save(audit, "01_metsim_reverse_instruments.tsv")
save(results, "01_metsim_reverse_mr.tsv")
