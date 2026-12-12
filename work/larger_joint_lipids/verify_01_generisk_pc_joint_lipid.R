# Check the GeneRISK panel using its own assay coefficients and the recorded covariance scenario.
ref <- commandArgs(TRUE)[1]
.libPaths(c(file.path(ref,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages(library(MendelianRandomization))
d <- read.delim("outputs/01_generisk_pc_joint_lipid_instruments.tsv")
res <- read.delim("outputs/01_generisk_pc_joint_lipid_mvmr.tsv")
strength <- read.delim("outputs/01_generisk_pc_joint_lipid_strength.tsv")
for (panel in c("eur","fin")) {
 a <- d[d[[panel]] & d$status=="retained",]
 X <- as.matrix(a[c("ara","gpc")]); S <- as.matrix(a[c("se_ara","se_gpc")])
 fit <- mr_mvivw(mr_mvinput(bx=X,bxse=S,by=a$by,byse=a$sy),model="random",distribution="normal")
 print(slotNames(fit))
 wanted <- res[res$panel==panel,]
 stopifnot(max(abs(wanted$beta-fit@Estimate))<1e-10,max(abs(wanted$p-fit@Pvalue))<1e-10)
 chk <- strength[strength$panel==panel & strength$scenario=="empirical_rank",]
 f <- sapply(1:2,function(k) {
  other <- 3-k
  delta <- unname(coef(lm(X[,k]~0+X[,other])))
  v <- rep(0,nrow(X))
  for (i in seq_along(v)) {
   vec <- numeric(2); vec[k] <- 1; vec[other] <- -delta
   covar <- diag(S[i,]) %*% matrix(c(1,chk$rho,chk$rho,1),2) %*% diag(S[i,])
   v[i] <- drop(crossprod(vec,covar %*% vec))
  }
  sum((X[,k]-delta*X[,other])^2/v)/(nrow(X)-1)
 })
 stopifnot(max(abs(f-c(chk$F_arachidonate,chk$F_GPC)))<1e-10)
 cat(panel,"MR estimates, both p-values and conditional F verified\n")
}

