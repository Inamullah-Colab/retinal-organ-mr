# Refit the reverse-direction model on retained SNPs to verify the reported primary p-values.
a <- read.delim("outputs/01_metsim_reverse_instruments.tsv")
r <- subset(read.delim("outputs/01_metsim_reverse_mr.tsv"), threshold=="5e-8_primary")
for(i in seq_len(nrow(r))) {
  z <- a[a$id==r$id[i] & a$status=="retained",]
  m <- lm(by ~ 0 + bx, weights=1/sy^2, data=z)
  se <- sqrt(summary(m)$cov.unscaled[1,1])*max(1,summary(m)$sigma)
  p <- 2*pnorm(-abs(coef(m)[1]/se))
  stopifnot(nrow(z)==r$k[i], abs(p-r$p[i])<1e-12)
}
stopifnot(all(p.adjust(r$p, "holm")==r$p_holm_four))
cat("All four primary effect tests and adjusted p-values verified.")
