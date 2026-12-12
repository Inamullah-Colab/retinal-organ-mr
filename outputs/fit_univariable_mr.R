fit <- function(z) {
  k <- nrow(z)
  b <- se <- q <- qp <- NA_real_
  # The single-SNP delta-method SE includes uncertainty in both SNP coefficients.
  # The multi-SNP model scales its variance up only when the SNP estimates overdisperse.
  if (k == 1L) {
    b <- z$by / z$bx
    se <- sqrt(z$sy^2 + b^2 * z$sx^2) / abs(z$bx)
  } else if (k > 1L) {
    w <- 1 / z$sy^2
    info <- sum(w * z$bx^2)
    b <- sum(w * z$bx * z$by) / info
    q <- sum(w * (z$by - b * z$bx)^2)
    qp <- pchisq(q, k - 1L, lower.tail = FALSE)
    se <- sqrt(max(1, q/(k-1L)) / info)
  }
  data.frame(k, beta=b, se, lower=b-qnorm(.975)*se, upper=b+qnorm(.975)*se,
             p=2*pnorm(-abs(b/se)), Q=q, Q_p=qp)
}
