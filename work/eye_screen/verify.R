# Recalculate Finnish SNP-level evidence and sensitivity estimates before checking the broad-screen outputs.
r <- commandArgs(TRUE)[1]
.libPaths(c(file.path(r,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages(library(data.table))
O <- function(s) fread(file.path("outputs",paste0(s,".tsv")))
s <- O("metsim_arachidonate_csi_snps")[status=="retained"]
s[, `:=`(snp_F=(bx/sx)^2,ratio=by/bx,ratio_se=sy/abs(bx),wald_p=2*pnorm(-abs(by/sy)),abs_MAF_delta=abs(fx-pmin(fy,1-fy)))]
s[, `:=`(lower=ratio-1.96*ratio_se,upper=ratio+1.96*ratio_se)]
fwrite(s,"outputs/metsim_arachidonate_csi_snps.tsv",sep="\t")
fit <- function(d) {
 w <- 1/d$sy^2;den <- sum(w*d$bx^2);b <- sum(w*d$bx*d$by)/den
 k <- nrow(d);Q <- sum(w*(d$by-d$bx*b)^2);se <- sqrt((if(k==1)1 else max(1,Q/(k-1)))/den)
 data.table(k=k,beta=b,se=se,lower=b-1.96*se,upper=b+1.96*se,p=2*pnorm(-abs(b/se)),mean_F=mean(d$snp_F))
}
sens <- rbindlist(c(list(cbind(check="primary",fit(s)),cbind(check="MAF difference <= 0.05",fit(s[abs_MAF_delta<=.05]))),lapply(s$snp,function(id)cbind(check=paste("Omit",id),fit(s[snp!=id])))))
fwrite(sens,"outputs/metsim_arachidonate_csi_sensitivity.tsv",sep="\t")
f <- O("multi_cohort_eye_screen"); h <- O("corrected_eye_screen_hits"); co <- O("corrected_hit_index_colocalization")
ca <- O("canadian_separate_mr_snp_audit")[panel=="exposure_specific" & exposure=="Arachidonate" & outcome=="CSI" & status=="retained"]
stopifnot(nrow(f)==9338,all(is.finite(f$p)),all(f$k>=1),all(f$se>0),max(abs(f$p-2*pnorm(-abs(f$beta/f$se))))<1e-10,
 nrow(h)==47,nrow(co)==141,all(co[,abs(PP.H0.abf+PP.H1.abf+PP.H2.abf+PP.H3.abf+PP.H4.abf-1)<1e-6]),
 abs(sens$beta[1]-f[cohort=="METSIM" & trait=="arachidonate (20:4n6)" & outcome=="CSI",beta])<1e-12,
 nrow(ca)==1,abs(ca$by/ca$bx-f[cohort=="CLSA"&startsWith(trait,"arachidonate")&outcome=="CSI",beta])<1e-12)
print(sens); print(s[,.(snp,snp_F,ratio,wald_p)])
print(h[cohort!="Qiang UKB",.(trait,outcome,p,omit_index_chr_beta,omit_index_chr_p)])
print(h[family_size==9338,.(traits=uniqueN(trait),index_variants=uniqueN(index_snp),chr_removed_nominal=sum(omit_index_chr_p<.05 & sign(beta)==sign(omit_index_chr_beta),na.rm=TRUE))])
print(co[p12==1e-5 & PP.H4.abf>=.8,.(pairs=.N,traits=uniqueN(trait)),by=.(chr,index_snp)])
print(co[cohort=="METSIM" & outcome=="DRY_AMD",.(p12,PP.H4.abf)])
rc <- O("bidirectional_eye_screen");print(rc[holm_reverse<.05,.(pairs=.N),by=outcome]);print(O("eye_to_molecular_lipid_mr")[,.(fit=sum(is.finite(p)),sig=sum(holm_243<.05))])
print(O("canada_metsim_concordance")[outcome=="CSI",.(trait,p_CA,p_FI,beta_CA,beta_FI)])
print(O("retinal_joint_mr_all_results")[outcome=="CSI" & exposure=="Arachidonate",.(model,beta,p,conditional_F)])
