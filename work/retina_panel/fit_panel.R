ref <- commandArgs(TRUE)[1]
.libPaths(c(file.path(ref,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(MendelianRandomization)})
base <- "work/retina_panel"
can <- file.path(base,"canada")
readx <- function(id) fread(file.path(can,paste0(id,"_panel.tsv")))
ids <- c("GCST90200358","GCST90200685")
targets <- fread(file.path(can,"targets.tsv"))
source("work/retina_panel/allele_matching.R")
raw <- lapply(ids,readx)
bg <- fread("work/larger_joint_lipids/background_C229.tsv")[,.(chr=chrom,pos38=pos,ea=alt,oa=ref,snp=rsids)]
bgx <- lapply(raw,function(x) aligned(bg,x))
bgdat <- data.table(z1=bgx[[1]]$b/bgx[[1]]$se,z2=bgx[[2]]$b/bgx[[2]]$se,
                    f1=bgx[[1]]$f,f2=bgx[[2]]$f)
bgdat <- bgdat[is.finite(z1) & is.finite(z2) & pmin(f1,1-f1,f2,1-f2)>=.05 & abs(f1-f2)<=.10]
# Use common background-marker z scores to approximate cross-exposure error correlation.
# This is a proxy for sampling covariance when both lipids were measured in the same cohort.
rho <- 2*sin(pi*with(bgdat,cor(z1,z2,method="spearman"))/6)
stopifnot(nrow(bgdat)>1000,abs(rho)<1)
bx <- lapply(raw,function(x) aligned(targets,x))
tx <- copy(targets)
tx[, `:=`(a=bx[[1]]$b,sa=bx[[1]]$se,fa=bx[[1]]$f,
          g=bx[[2]]$b,sg=bx[[2]]$se,fg=bx[[2]]$f)]
fi <- fread("outputs/01_larger_joint_lipid_instruments.tsv")[eur==TRUE]
stopifnot(setequal(fi$snp,tx[external==TRUE,snp]))
fm <- fi[,.(snp,chr,pos38,start37,ea,oa,a=ara,sa=se_ara,fa=maf_ara,g=gpc,sg=se_gpc,fg=maf_gpc)]
rho_fin <- fread("outputs/01_larger_joint_lipid_covariance.tsv")$rank_based_z

harmonise <- function(t,y,group,canadian) {
  target <- with(t,key(chr,if(group=="amd") pos38 else start37,ea,oa))
  raw <- with(y,key(chr,pos,ea_y,oa_y))
  idx <- match(target,raw)
  hit <- y[idx]
  sign <- ifelse(hit$ea_y==t$ea,1,-1)
  fy <- ifelse(sign==1,hit$f,1-hit$f)
  idok <- if(group=="oct") rep(TRUE,nrow(t)) else
    mapply(function(asked,seen) !is.na(seen) && asked %in% strsplit(seen,"[,; ]+")[[1]],t$snp,hit$snp_y)
  freq <- if(canadian) fy else pmin(fy,1-fy)
  status <- fcase(is.na(idx),"missing_coordinate_or_alleles",
                  target %in% raw[duplicated(raw)],"ambiguous",
                  !idok,"id_mismatch",
                  !is.finite(t$a) | !is.finite(t$g) | !is.finite(t$sa) | !is.finite(t$sg) |
                    t$sa<=0 | t$sg<=0,"missing_exposure",
                  !is.finite(hit$b) | !is.finite(hit$s) | hit$s<=0 |
                    !is.finite(fy) | fy<=0 | fy>=1,"invalid_outcome",
                  group=="fundus" & (!is.finite(hit$info) | hit$info<.3),"low_outcome_info",
                  !is.finite(t$fa) | !is.finite(t$fg) |
                    pmin(t$fa,1-t$fa,t$fg,1-t$fg)<.01,"low_or_unknown_exposure_maf",
                  pmax(freq,t$fa,t$fg)-pmin(freq,t$fa,t$fg)>.10,"frequency_mismatch",
                  default="retained")
  cbind(t,data.table(by=sign*hit$b,sy=hit$s,fy,n_y=hit$n,status))
}
condF <- function(b,o,s,so,r) {
  slope <- sum(b*o)/sum(o^2)
  sum((b-o*slope)^2/(s^2+slope^2*so^2-2*slope*r*s*so))/(length(b)-1)
}
fit <- function(all,r) {
  d <- all[status=="retained"]
  X <- as.matrix(d[,.(a,g)])
  nn <- nrow(d)
  est <- data.table(k=nn,exposure=c("Arachidonate","Arachidonoyl-GPC"),
                    conditional_F=NA_real_,F_zero_cov=NA_real_,beta=NA_real_,se=NA_real_,
                    lower=NA_real_,upper=NA_real_,p=NA_real_,Q_p=NA_real_)
  if(nn<3 || qr(X)$rank<2) return(est)
  W <- 1/d$sy^2
  m <- lm(by~0+a+g,data=d,weights=W)
  Q <- sum(W*residuals(m)^2)
  b <- unname(coef(m))
  s <- unname(sqrt(diag(summary(m)$cov.unscaled)*max(1,Q/(nn-2))))
  pval <- 2*pnorm(-abs(b/s))
  # Report conditional strength for each lipid at the selected correlation and at zero
  # correlation so reviewers can see how much the covariance assumption matters.
  f_at <- function(r) with(d,c(condF(a,g,sa,sg,r),condF(g,a,sg,sa,r)))
  check <- mr_mvivw(mr_mvinput(bx=X,bxse=as.matrix(d[,.(sa,sg)]),by=d$by,byse=d$sy),
                    model="random",distribution="normal")
  stopifnot(max(abs(b-check@Estimate))<1e-8,max(abs(check@Pvalue-pval))<1e-8)
  est[, `:=`(conditional_F=f_at(r),F_zero_cov=f_at(0),beta=b,se=s,
            lower=b-qnorm(.975)*s,upper=b+qnorm(.975)*s,p=pval,
            Q_p=pchisq(Q,nn-2,lower.tail=FALSE))]
  est
}
files <- list.files(file.path(base,"rows_canada"),"\\.tsv$",full.names=TRUE)
group <- sub("_.*","",basename(files))
stopifnot(sum(group=="fundus")==17,sum(group=="oct")==9,sum(group=="amd")==3)
models <- list(CLSA_external=tx[external==TRUE],CLSA_selected=tx[canadian_selected==TRUE],METSIM_external=fm)
rows <- list()
qc <- list()
for(i in seq_along(files)) {
  y <- readout(files[i],group[i])
  endpoint <- sub("^[^_]+_","",sub("\\.tsv$","",basename(files[i])))
  for (model in names(models)) {
    is_clsa <- model!="METSIM_external"
    data <- harmonise(models[[model]],y,group[i],is_clsa)
    stats <- fit(data,if(is_clsa) rho else rho_fin)
    for (v in list(data,stats)) {
      set(v,j="model",value=model);set(v,j="group",value=group[i]);set(v,j="outcome",value=endpoint)
    }
    rows[[length(rows)+1]] <- stats
    qc[[length(qc)+1]] <- data
  }
}
res <- rbindlist(rows)
res[,p_holm_58:=p.adjust(p,method="holm",n=58L),by=model]
setcolorder(res,c("model","group","outcome","exposure","k","conditional_F","p","p_holm_58"))
fwrite(res,"outputs/retinal_joint_mr_all_results.tsv",sep="\t",na="NA")
fwrite(rbindlist(qc,fill=TRUE),"outputs/retinal_joint_mr_snp_audit.tsv",sep="\t",na="NA")
cat("Canadian covariance proxy",rho,"from",nrow(bgdat),"common markers; Pearson",with(bgdat,cor(z1,z2)),"\n")
print(res[,.(k_min=min(k),k_max=max(k),min_F=min(conditional_F),max_F=max(conditional_F),
            min_p=min(p),holm_min=min(p_holm_58)),by=.(model,group)])
print(res[group=="amd" | outcome=="medianDiameter_artery",.(model,outcome,exposure,k,conditional_F,beta,p)])
