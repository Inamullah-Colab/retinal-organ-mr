read_effect_dosages <- function(z, bfile, n) {
  bed <- file(paste0(bfile, ".bed"), "rb")
  on.exit(close(bed))
  stopifnot(identical(readBin(bed, "raw", 3L), as.raw(c(108, 27, 1))))

  width <- ceiling(n / 4)
  sample_index <- seq_len(n) - 1L
  g <- vapply(z$bed_row, function(row) {
    seek(bed, 3 + (row - 1) * width)
    bytes <- as.integer(readBin(bed, "raw", width))
    stopifnot(length(bytes) == width)
    codes <- bitwAnd(bitwShiftR(bytes[sample_index %/% 4L + 1L], 2L * (sample_index %% 4L)), 3L)
    c(2, NA_real_, 1, 0)[codes + 1L]
  }, numeric(n))
  # BED codes above count BIM allele A1. Complement its dosage when the GWAS effect
  # allele is A2 so signed correlations and effect estimates use the same orientation.
  reversed <- z$ea != z$a1
  g[, reversed] <- 2 - g[, reversed, drop = FALSE]
  colnames(g) <- z$key
  g
}

