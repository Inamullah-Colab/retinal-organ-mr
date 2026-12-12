# Recompute the four nominal p-values and their family-wise Holm adjustment from the saved estimates.
x <- read.delim("outputs/01_metsim_mr.tsv")
x <- subset(x, analysis == "same_CHD_pilot_instruments")
stopifnot(nrow(x)==4, !anyDuplicated(x$id))
z <- x$beta/x$se
p <- 2*pnorm(-abs(z))
adjusted <- p.adjust(p, method="holm")
stopifnot(max(abs(p-x$p))<1e-12, max(abs(adjusted-x$p_holm_four))<1e-12)
print(data.frame(id=x$id, z=round(z,3), p=round(p,4), Holm=round(adjusted,4)),row.names=FALSE)
