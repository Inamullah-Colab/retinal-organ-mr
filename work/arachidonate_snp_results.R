# Compare the two arachidonate SNP ratios with their pooled effect and heterogeneity.
source("outputs/fit_univariable_mr.R")
d <- subset(read.delim("outputs/01_metsim_reverse_instruments.tsv"), id=="C229" & status=="retained")
stopifnot(nrow(d)==2L)
snps <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) fit(d[i,])))
w <- (d$bx/d$sy)^2
pooled <- fit(d)
result <- data.frame(snp=d$snp, effect_allele=d$ea, other_allele=d$oa,
  arachidonate_beta=d$bx, arachidonate_se=d$sx, retinal_beta=d$by, retinal_se=d$sy,
  wald_ratio=snps$beta, delta_se=snps$se, lower_95=snps$lower, upper_95=snps$upper,
  p_two_sided=snps$p, ivw_weight_percent=100*w/sum(w))
q <- sum(w*(snps$beta-weighted.mean(snps$beta,w))^2)
orig <- subset(read.delim("outputs/01_metsim_reverse_mr.tsv"), id=="C229" & threshold=="5e-8_primary")
stopifnot(isTRUE(all.equal(q,orig$Q)), isTRUE(all.equal(pooled$p,orig$p)), isTRUE(all.equal(pchisq(q,df=1,lower.tail=FALSE),orig$Q_p)))
write.table(result,"outputs/01_arachidonate_snp_results.tsv",quote=FALSE,sep="\t",row.names=FALSE)
print(result,digits=6,row.names=FALSE)
cat("unscaled pooled SE", 1/sqrt(sum(w)), "SE inflation",sqrt(q),"\n")
