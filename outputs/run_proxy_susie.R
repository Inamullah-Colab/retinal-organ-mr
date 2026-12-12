args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
ref <- normalizePath(args[1], mustWork = TRUE)
scratch <- normalizePath(args[2], mustWork = TRUE)
out <- normalizePath(args[3], mustWork = TRUE)
.libPaths(c(file.path(ref, "tools", "R_setup", "library"), .libPaths()))
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
panel_dir <- file.path(ref, "tools", "setup_instruments", "reference_EUR")
bfile <- file.path(panel_dir, "EUR")
panel <- fread(file.path(panel_dir, "integrated_call_samples_v3.20130502.ALL.panel"),
               header = TRUE, fill = TRUE, select = 1:2)
setnames(panel, c("sample", "pop"))
fam <- fread(paste0(bfile, ".fam"), header = FALSE)
pop <- panel$pop[match(fam$V2, panel$sample)]
stopifnot(length(pop) == nrow(fam), !anyNA(pop), !anyDuplicated(fam$V2))

bim <- fread(paste0(bfile, ".bim"), header = FALSE, select = c(1, 2, 4, 5, 6))
setnames(bim, c("chr", "id", "pos", "a1", "a2"))
bim[, bed_row := .I]
bim <- bim[(chr == 13 & between(pos, 110835494, 111335494)) |
           (chr == 22 & between(pos, 46114161, 46614161))]
bim[, key := paste(chr, pos, pmin(a1, a2), pmax(a1, a2), sep = ":")]
bim <- bim[!duplicated(key) & !duplicated(key, fromLast = TRUE) &
             !duplicated(id) & !duplicated(id, fromLast = TRUE)]
save <- function(x, name) fwrite(x, file.path(out, name), sep = "\t", na = "NA")

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "read_effect_dosages.R"))

assess <- function(lead) {
  region <- fread(file.path(scratch, paste0(lead, "_harmonized.tsv")))
  z <- merge(region, bim[, .(key, id, a1, a2, bed_row)], by = "key", sort = FALSE)
  # Positions and allele pairs uniquely identify variants; archived rs aliases can differ.
  g <- read_effect_dosages(z, bfile, nrow(fam))
  gx <- g[pop %in% c("GBR", "CEU"), , drop = FALSE]
  gy <- g[pop == "FIN", , drop = FALSE]
  afx <- colMeans(gx, na.rm = TRUE) / 2
  afy <- colMeans(gy, na.rm = TRUE) / 2
  keep <- which(pmin(afx, 1 - afx, afy, 1 - afy) >= .02 &
                  abs(afx - z$af_x) <= .10 & abs(afy - z$af_y) <= .10 &
                  colMeans(is.na(gx)) <= .05 & colMeans(is.na(gy)) <= .05)
  qc <- data.frame(locus = lead, summary_matched = nrow(region), in_reference = nrow(z),
                   after_qc = length(keep), retinal_panel_n = nrow(gx), chd_panel_n = nrow(gy),
                   lead_present = any(z$id[keep] == lead))
  print(qc)
  stopifnot(length(keep) >= 100L, qc$lead_present)
  z <- z[keep]
  # Apply the same retained variant order to both genotype matrices. The retinal and
  # coronary GWAS use different population subsets of the external reference panel.
  make_ld <- function(g) {
    g <- g[, keep, drop = FALSE]
    absent <- which(is.na(g), arr.ind = TRUE)
    g[absent] <- colMeans(g, na.rm = TRUE)[absent[, 2]]
    ld <- cor(g)
    stopifnot(all(is.finite(ld)), max(abs(diag(ld) - 1)) < 1e-10,
              identical(colnames(ld), z$key))
    ld
  }
  rx <- make_ld(gx)
  ry <- make_ld(gy)
  sd_y <- coloc:::sdY.est(z$sx^2, pmin(z$af_x, 1-z$af_x), median(z$n_x))
  d1 <- list(beta=z$bx, varbeta=z$sx^2, N=median(z$n_x), sdY=sd_y, type="quant", snp=z$key, LD=rx)
  d2 <- list(beta=z$by, varbeta=z$sy^2, N=500186, s=90714/500186, type="cc", snp=z$key, LD=ry)
  # External LD is noisy. Keep residual variance fixed and use SuSiE's credible-set purity filter.
  f1 <- coloc::runsusie(d1, L=5, maxit=1000, repeat_until_convergence=FALSE, estimate_residual_variance=FALSE)
  f2 <- coloc::runsusie(d2, L=5, maxit=1000, repeat_until_convergence=FALSE, estimate_residual_variance=FALSE)
  signals <- function(fit, trait) {
    if (!length(fit$sets$cs)) return(data.frame(locus=lead, trait, signal=NA, top_snp=NA, size=0L))
    do.call(rbind, lapply(seq_along(fit$sets$cs), function(i) {
      members <- fit$sets$cs[[i]]
      component <- fit$sets$cs_index[i]
      data.frame(locus=lead, trait, signal=component, top_snp=z$id[members[which.max(fit$alpha[component, members])]],
                 size=length(members))
    }))
  }
  qc$retinal_converged <- f1$converged
  qc$chd_converged <- f2$converged
  qc$retinal_cs <- length(f1$sets$cs)
  qc$chd_cs <- length(f2$sets$cs)
  qc$min_p_retinal <- min(z$px)
  qc$min_p_chd <- min(z$py)
  pp <- data.frame(locus=lead, status=if (!f1$converged || !f2$converged) "nonconvergent" else "no_credible_set_in_one_or_both_traits")
  if (f1$converged && f2$converged && qc$retinal_cs && qc$chd_cs) {
    pp <- rbindlist(lapply(c(1e-6, 1e-5, 5e-5), function(prior) {
      result <- as.data.table(coloc::coloc.susie(f1, f2, p1=1e-4, p2=1e-4, p12=prior)$summary)
      result[, `:=`(locus=lead, status="external_reference_sensitivity", p12=prior)]
    }), fill = TRUE)
  }
  list(qc=qc, pp=pp, signals=rbind(signals(f1, "retina"), signals(f2, "CHD")))
}
results <- lapply(c("rs6492273", "rs9330813"), assess)
save(rbindlist(lapply(results, "[[", "qc")), "02_susie_proxy_qc.tsv")
save(rbindlist(lapply(results, "[[", "signals")), "02_susie_proxy_signals.tsv")
save(rbindlist(lapply(results, "[[", "pp"), fill=TRUE), "02_susie_proxy_coloc.tsv")
