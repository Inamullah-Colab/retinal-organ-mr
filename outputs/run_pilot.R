args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3L)
track <- match.arg(args[1], c("mr", "coloc", "retained_coloc", "linked", "summary"))
stopifnot(if (track == "retained_coloc") length(args) == 4L else
            length(args) == 3L || (track == "linked" && length(args) == 4L))
reference <- normalizePath(args[2], mustWork = TRUE)
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(file.path(reference, "tools", "R_setup", "library"), .libPaths()))

audit <- file.path(reference, "research", "retinal_phenotypes_assumption_audit_2026_11_22", "outputs")
latest <- file.path(reference, "research", "all_retina_followup_2026_11_22", "outputs")
read <- function(path) read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
save <- function(x, name) write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE)
valid <- function(beta, se, af) is.finite(beta) & is.finite(se) & se > 0 & is.finite(af) & af > 0 & af < 1
orientation <- function(ea, oa, other_ea, other_oa) {
  ifelse(ea == other_ea & oa == other_oa, 1, ifelse(ea == other_oa & oa == other_ea, -1, NA_real_))
}
palindromic <- function(ea, oa) paste0(ea, oa) %in% c("AT", "TA", "CG", "GC")

if (track == "mr") {
  # Use the original exposure GWAS for significance and allele coding. The clump file
  # supplies the retained SNP identifiers; its rank-based p-values are not discovery p-values.
  trait <- "medianDiameter_artery"
  x <- read(file.path(audit, "fundus_reference", paste0(trait, ".matched.tsv")))
  clump <- read.table(file.path(audit, "fundus_clumped", paste0(trait, ".clumped")), header = TRUE)
  stopifnot(!anyDuplicated(x$reference_snp), all(clump$SNP %in% x$reference_snp))
  x <- x[match(clump$SNP, x$reference_snp), ]
  raw <- read(file.path(audit, "fundus_candidates", paste0(trait, ".tsv")))
  j <- match(x$source_id, raw$source_id)
  stopifnot(!anyNA(j), all(x$effect_allele == raw$effect_allele[j]),
            all(x$beta == raw$beta[j]))
  y <- subset(read(file.path(audit, "fundus_instrument_outcomes.tsv")), source == "CHD")
  stopifnot(!anyDuplicated(y$snp))
  y <- y[match(x$reference_snp, y$snp), ]
  s <- orientation(x$effect_allele, x$other_allele, y$ea, y$oa)
  af <- ifelse(s == 1, y$eaf_aligned, 1 - y$eaf_aligned)
  f <- (x$beta / x$se)^2
  reason <- ifelse(is.na(y$snp) | is.na(s) | y$status != "aligned" |
                     y$chr != x$chr | y$pos37 != x$pos_grch37_provisional |
                     y$position_rows != 1 | y$id_conflicts != 0, "unmatched_or_ambiguous", "retained")
  reason[is.na(reason)] <- "unmatched_or_ambiguous"
  reason[reason == "retained" & palindromic(x$effect_allele, x$other_allele)] <- "palindromic"
  reason[reason == "retained" & (!valid(x$beta, x$se, x$eaf) |
                                  !valid(y$beta_aligned, y$se, af))] <- "invalid_association"
  reason[reason == "retained" & abs(x$eaf - af) > 0.10] <- "frequency_difference"
  reason[reason == "retained" & (x$p_original >= 5e-8 | f < 10)] <- "strength_or_significance"
  z <- data.frame(snp = x$reference_snp, chr = x$chr, pos37 = x$pos_grch37_provisional,
                  ea = x$effect_allele, oa = x$other_allele, bx = x$beta, sx = x$se,
                  by = s * y$beta_aligned, sy = y$se, eaf_x = x$eaf, eaf_y = af,
                  p_x = x$p_original, F = f, status = reason)
  save(z, "01_instrument_audit.tsv")
  audited <- z
  z <- subset(z, status == "retained")
  fit <- function(z, excluded = NA_character_) {
    k <- nrow(z)
    if (!k) return(data.frame(excluded, k, method = "not_estimable", beta = NA, se = NA,
                              lower = NA, upper = NA, Q = NA, Q_p = NA))
    w <- 1 / z$sy^2
    information <- sum(w * z$bx^2)
    beta <- sum(w * z$bx * z$by) / information
    q <- sum(w * (z$by - beta * z$bx)^2)
    se <- if (k == 1) sqrt((z$sy^2 + beta^2 * z$sx^2) / z$bx^2) else
      sqrt(max(1, q / (k - 1)) / information)
    data.frame(excluded, k, method = if (k == 1) "Wald_delta" else "IVW_multiplicative",
               beta, se, lower = beta - qnorm(.975) * se, upper = beta + qnorm(.975) * se,
               Q = if (k > 1) q else NA, Q_p = if (k > 1) pchisq(q, k - 1, lower.tail = FALSE) else NA)
  }
  estimates <- fit(z)
  if (nrow(z) > 1) for (id in z$snp) estimates <- rbind(estimates, fit(z[z$snp != id, ], id))
  save(estimates, "01_mr.tsv")
  # Post-hoc sensitivity changes only the frequency screen. All other gates still apply.
  thresholds <- c(.05, .10, .15, .20)
  frequency_sensitivity <- lapply(thresholds, function(threshold) {
    eligible <- subset(audited, status %in% c("retained", "frequency_difference") &
                         p_x < 5e-8 & F >= 10 & abs(eaf_x - eaf_y) <= threshold)
    result <- fit(eligible)
    data.frame(max_frequency_difference = threshold, variants = paste(eligible$snp, collapse = ","),
               result[, setdiff(names(result), "excluded")])
  })
  save(do.call(rbind, frequency_sensitivity), "01_frequency_sensitivity.tsv")
}

if (track %in% c("coloc", "retained_coloc")) {
  if (track == "coloc") {
    raw <- readRDS(file.path(latest, "regional_retina_and_disease_inputs.rds"))
    eye <- raw$eye[["fundus:medianDiameter_artery"]]
    windows <- as.data.frame(eye$window)
    windows$snp <- "rs12913832"
    retina <- as.data.frame(eye$data)
    chd <- as.data.frame(raw$disease$CHD)
  } else {
    suppressPackageStartupMessages(library(rtracklayer))
    scratch <- args[4]
    windows <- read(file.path(scratch, "windows.tsv"))
    x <- read(file.path(scratch, "retina37.tsv"))
    x <- subset(x, is.finite(info) & info >= .3 & is.finite(N) & N > 100)
    retina <- data.frame(chr = x$chr, pos = x$pos, ea = x$A2, oa = x$A1, b = x$beta,
                         se = x$se, af = x$af, p = x$P, n = x$N, id = x$rsid)
    y <- read(file.path(scratch, "chd38.tsv"))
    chain <- function(direction) import.chain(file.path(reference, "tools", "genome_chains",
                                                       paste0(direction, ".chain")))
    coordinates <- GRanges(y[["#chrom"]], IRanges(y$pos, width = 1), strand = "+")
    mapped <- liftOver(coordinates, chain("GRCh38_to_GRCh37"))
    i <- which(lengths(mapped) == 1L)
    mapped <- unlist(mapped[i], use.names = FALSE)
    back <- liftOver(mapped, chain("GRCh37_to_GRCh38"))
    unique_back <- which(lengths(back) == 1L)
    returned <- unlist(back[unique_back], use.names = FALSE)
    original <- coordinates[i[unique_back]]
    keep <- unique_back[as.character(seqnames(returned)) == as.character(seqnames(original)) &
                          start(returned) == start(original) & as.character(strand(returned)) == "+" &
                          as.character(seqnames(mapped[unique_back])) == as.character(seqnames(original)) &
                          as.character(strand(mapped[unique_back])) == "+"]
    y <- y[i[keep], ]
    chd <- data.frame(chr = y[["#chrom"]], pos = start(mapped[keep]), ea = y$alt, oa = y$ref,
                      b = y$beta, se = y$sebeta, af = y$af_alt, p = y$pval, id = y$rsids)
  }
  filter_region <- function(z) {
    z <- subset(z, valid(b, se, af) & !palindromic(ea, oa) &
                  af > .01 & af < .99 & is.finite(p) & p >= 0 & p <= 1 &
                  ea %in% c("A","C","G","T") & oa %in% c("A","C","G","T") & ea != oa)
    z$key <- paste(z$chr, z$pos, pmin(z$ea, z$oa), pmax(z$ea, z$oa), sep = ":")
    z[!duplicated(z$key) & !duplicated(z$key, fromLast = TRUE), ]
  }
  assess_region <- function(region) {
    x <- filter_region(subset(retina, chr == region$chr & pos >= region$start37 & pos <= region$end37))
    y <- filter_region(subset(chd, chr == region$chr & pos >= region$start37 & pos <= region$end37))
    j <- match(x$key, y$key)
    s <- orientation(x$ea, x$oa, y$ea[j], y$oa[j])
    af <- ifelse(s == 1, y$af[j], 1 - y$af[j])
    conflict <- grepl("^rs[0-9]+$", x$id) & grepl("^rs[0-9]+$", y$id[j]) & x$id != y$id[j]
    keep <- which(!is.na(j) & abs(x$af - af) <= .10 & !conflict)
    a <- x[keep, ]
    b <- y[j[keep], ]
    if (track == "retained_coloc") {
      harmonized <- data.frame(chr = a$chr, pos = a$pos, ea = a$ea, oa = a$oa, key = a$key,
                               retinal_id = a$id, chd_id = b$id, bx = a$b, sx = a$se,
                               af_x = a$af, n_x = a$n, px = a$p, by = s[keep] * b$b,
                               sy = b$se, af_y = af[keep], py = b$p)
      write.table(harmonized, file.path(scratch, paste0(region$snp, "_harmonized.tsv")),
                  sep = "\t", row.names = FALSE, quote = FALSE)
    }
    coverage <- data.frame(snp = region$snp, chr = region$chr, start37 = region$start37, end37 = region$end37,
                           retina = nrow(x), chd = nrow(y), matched = nrow(a),
                           retinal_lead_present = any(a$id == region$snp, na.rm = TRUE))
    posterior <- data.frame(snp = region$snp, status = "insufficient_coverage_or_missing_retinal_lead",
                            p12 = NA_real_, retinal_sd = NA_real_, min_p_retina = NA_real_,
                            min_p_chd = NA_real_, H0 = NA_real_, H1 = NA_real_, H2 = NA_real_,
                            H3 = NA_real_, H4 = NA_real_)
    if (nrow(a) < 100 || !coverage$retinal_lead_present) {
      return(list(coverage = coverage, posterior = posterior))
    }
    sd_y <- coloc:::sdY.est(x$se^2, pmin(x$af, 1 - x$af), median(x$n))
    d1 <- list(beta = a$b, varbeta = a$se^2, snp = a$key, type = "quant", sdY = sd_y)
    d2 <- list(beta = s[keep] * b$b, varbeta = b$se^2, snp = b$key, type = "cc", s = 90714/500186)
    # Vary only the shared-signal prior here so the posterior rows are directly comparable.
    posterior <- lapply(c(1e-6, 1e-5, 5e-5), function(prior) {
      capture.output(fit <- coloc::coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = prior))
      pp <- setNames(as.list(unname(fit$summary[-1])), paste0("H", 0:4))
      stopifnot(abs(sum(unlist(pp)) - 1) < 1e-8)
      data.frame(snp = region$snp, status = "single_signal", p12 = prior, retinal_sd = sd_y,
                 min_p_retina = min(a$p), min_p_chd = min(b$p), pp)
    })
    list(coverage = coverage, posterior = do.call(rbind, posterior))
  }
  results <- lapply(seq_len(nrow(windows)), function(i) assess_region(windows[i, ]))
  prefix <- if (track == "coloc") "02" else "02_retained"
  save(do.call(rbind, lapply(results, "[[", "coverage")), paste0(prefix, "_region_qc.tsv"))
  save(do.call(rbind, lapply(results, "[[", "posterior")), paste0(prefix, "_coloc.tsv"))
}

if (track == "linked") {
  if (length(args) == 3L) {
    save(data.frame(status = "blocked", reason = "No verified authorized linked participant cohort",
                    historical_linkage = "APTOS-to-NHANES row-order IDs are invalid"),
         "03_linked_status.tsv")
  } else {
    manifest <- read(args[4])
    stopifnot(nrow(manifest) == 3L, setequal(manifest$block, c("exposure", "retina", "organ")),
              all(nzchar(trimws(manifest$cohort))),
              length(unique(manifest$cohort)) == 1L,
              all(nzchar(trimws(manifest$linkage_reference))),
              length(unique(manifest$linkage_reference)) == 1L,
              all(nzchar(trimws(manifest$authorization_reference))),
              all(manifest$id_basis %in% c("cohort_assigned_id", "approved_crosswalk")))
    ids <- lapply(manifest$path, function(path) {
      x <- read.delim(path, colClasses = "character", check.names = FALSE)
      stopifnot("participant_id" %in% names(x), nrow(x) > 0L,
                !anyNA(x$participant_id), all(nzchar(trimws(x$participant_id))),
                !anyDuplicated(x$participant_id), all(trimws(x$participant_id) == x$participant_id))
      x$participant_id
    })
    # Count overlap only after checking the common cohort, ID provenance and authorization.
    common <- Reduce(intersect, ids)
    save(data.frame(status = if (length(common)) "ids_pass_model_review_pending" else "no_common_ids",
                    block = manifest$block, rows = lengths(ids), common = length(common),
                    fraction_common = length(common) / lengths(ids)), "03_linked_status.tsv")
  }
}

if (track == "summary") {
  # Use a named metabolic exposure fixed for this pilot. The cache supplies aligned joint inputs.
  z <- read(gzfile(file.path(latest, "joint_inputs", "fundus_medianDiameter_artery.tsv.gz")))
  stopifnot("ApoB" %in% z$metabolite)
  z <- subset(z, metabolite == "ApoB" & outcome == "CHD")
  stopifnot(!anyDuplicated(z$snp),
            all(valid(z$bx_l, z$se_l, z$af_l) & valid(z$bx_r, z$se_r, z$af_r) &
                  valid(z$by, z$se_y, z$af_y)))
  x <- cbind(z$bx_l, z$bx_r)
  anchors <- subset(z, lipid_anchor)
  qc <- data.frame(k = nrow(z), apoB_anchors = nrow(anchors), retina_leads = sum(z$retina_lead),
                   rank = qr(x)$rank, condition_number = if (nrow(z)) kappa(scale(x, center = FALSE), exact = TRUE) else NA)
  save(qc, "04_summary_qc.tsv")
  # A full-rank design can still depend on a single retinal lead. Both anchor counts
  # are part of the preflight before the summary pathway can be estimated.
  if (nrow(z) < 5 || qc$rank < 2 || qc$apoB_anchors < 2 || qc$retina_leads < 2) {
    save(data.frame(status = "insufficient_instruments_or_rank"), "04_summary.tsv")
  } else {
    conditional <- function(rho) {
      objective <- function(theta) {
        u <- cos(theta)
        v <- sin(theta)
        sum((u * z$bx_l - v * z$bx_r)^2 /
              ((u * z$se_l)^2 + (v * z$se_r)^2 - 2 * rho * u * v * z$se_l * z$se_r))
      }
      grid <- seq(-pi/2, pi/2, length.out = 181)
      values <- vapply(grid, objective, numeric(1))
      i <- which.min(values)
      optimize(objective, grid[c(max(1, i - 1), min(length(grid), i + 1))])$objective / (nrow(z) - 1)
    }
    f <- vapply(c(-.3, 0, .3), conditional, numeric(1))
    first <- lm(bx_r ~ 0 + bx_l, weights = 1/se_r^2, data = anchors)
    joint <- lm(by ~ 0 + bx_l + bx_r, weights = 1/se_y^2, data = z)
    q <- sum((residuals(joint) / z$se_y)^2)
    save(data.frame(status = if (min(f) < 10) "weak_conditional_strength_sensitivity" else "exploratory",
                    apoB_to_retina_working = coef(first)[[1]], apoB_to_chd_working = coef(joint)[[1]],
                    retina_to_chd_working = coef(joint)[[2]], Q = q, Q_df = nrow(z) - 2L,
                    min_conditional_F_rho_minus_0_3 = f[1], min_conditional_F_rho_0 = f[2],
                    min_conditional_F_rho_plus_0_3 = f[3]), "04_summary.tsv")
  }
}
