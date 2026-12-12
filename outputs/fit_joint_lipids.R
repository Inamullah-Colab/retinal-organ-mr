args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:3)
mixed <- length(args)==3L && args[3]=="generisk_pc"
larger <- length(args)==3L && args[3] %in% c("generisk","generisk_pc")
scratch <- args[1]
out <- args[2]
read <- function(name) read.delim(file.path(scratch,name), stringsAsFactors=FALSE)
save <- function(x,name) {
  if (mixed) name <- sub("01_joint_lipid","01_generisk_pc_joint_lipid",name,fixed=TRUE)
  else if (larger) name <- sub("01_joint_lipid","01_larger_joint_lipid",name,fixed=TRUE)
  write.table(x,file.path(out,name),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
z <- read("targets.tsv")
stopifnot(!anyDuplicated(z$snp))
align_lipid <- function(d,z) {
  key <- function(chr,pos,id,ref,alt) paste(chr,pos,id,pmin(ref,alt),pmax(ref,alt),sep=":")
  target <- with(z,key(chr,pos38,snp,ref38,alt38))
  source <- with(d,key(chrom,pos,rsids,ref,alt))
  index <- match(target,source)
  index[target %in% source[duplicated(source)]] <- NA_integer_
  hit <- d[index,]
  hit$beta <- ifelse(hit$alt==z$alt38,hit$beta,-hit$beta)
  hit
}
a <- align_lipid(read("C229.tsv"),z)
if (mixed) {
  d <- read("GCST90277304.tsv")
  pc <- with(d,data.frame(chrom=chromosome,pos=base_pair_location,rsids=rsid,
       ref=other_allele,alt=effect_allele,beta,sebeta=standard_error,
       maf=pmin(effect_allele_frequency,1-effect_allele_frequency),
       pval=10^(-neg_log_10_p_value),neg_log_10_p_value,info,n))
  pc <- subset(pc,info>=.8 & is.finite(beta) & sebeta>0)
  b <- align_lipid(pc,z)
} else b <- align_lipid(read("C100001869.tsv"),z)
# Exposure and retinal effects are aligned to the same build-mapped discovery allele.
z$ara <- a$beta
z$se_ara <- a$sebeta
z$maf_ara <- a$maf
z$p_ara <- a$pval
z$gpc <- b$beta
z$se_gpc <- b$sebeta
z$maf_gpc <- b$maf
z$p_gpc <- b$pval
if (mixed) {
  # Preserve extreme association strengths that underflow on the probability scale.
  z$gpc_neglog10p <- b$neg_log_10_p_value
  z$p_gpc[z$p_gpc==0 & !is.na(z$p_gpc)] <- NA_real_
}
y <- read("retina.tsv")
z$by <- z$sy <- z$af_y <- z$info_y <- NA_real_
for (i in seq_len(nrow(z))) {
  v <- z[i,]
  hit <- subset(y, rsid==v$snp & chr==v$chr & pos==v$start37 &
                  ((A2==v$ea & A1==v$oa) | (A1==v$ea & A2==v$oa)))
  if (nrow(hit)!=1L) next
  same <- hit$A2==v$ea
  z$by[i] <- if (same) hit$beta else -hit$beta
  z$sy[i] <- hit$se
  z$af_y[i] <- if (same) hit$af else 1-hit$af
  z$info_y[i] <- hit$info
}
z$maf_y <- pmin(z$af_y,1-z$af_y)
z$status <- "retained"
invalid <- !is.finite(z$ara) | !is.finite(z$gpc) | !is.finite(z$by) |
  !is.finite(z$sy) | z$sy<=0 | !is.finite(z$se_ara) | z$se_ara<=0 |
  !is.finite(z$se_gpc) | z$se_gpc<=0 | !is.finite(z$info_y) | z$info_y<.3 |
  !is.finite(z$maf_y) | z$maf_y<=0 | !is.finite(z$maf_ara) | !is.finite(z$maf_gpc) |
  z$maf_ara<.01 | z$maf_gpc<.01 | z$maf_ara>.5 | z$maf_gpc>.5
z$status[invalid] <- "missing_ambiguous_or_failed_QC"
spread <- with(z,pmax(maf_y,maf_ara,maf_gpc)-pmin(maf_y,maf_ara,maf_gpc))
z$status[!invalid & spread>.10] <- "MAF_difference"
save(z,"01_joint_lipid_instruments.tsv")

# Approximate the cross-GWAS estimation-error correlation from a common, outcome-blind
# genome-spaced marker sample. Cross-trait genetic effects can also contribute.
bg_a <- read("background_C229.tsv")
if (mixed) {
  background_targets <- with(bg_a,data.frame(chr=chrom,pos38=pos,snp=rsids,ref38=ref,alt38=alt))
  pc_bg <- align_lipid(pc,background_targets)
  bg <- data.frame(chrom=bg_a$chrom,pos=bg_a$pos,beta_a=bg_a$beta,sebeta_a=bg_a$sebeta,
                   beta_b=pc_bg$beta,sebeta_b=pc_bg$sebeta)
  bg <- bg[is.finite(pc_bg$maf) & abs(bg_a$maf-pc_bg$maf)<=.10,]
} else bg <- merge(bg_a,read("background_C100001869.tsv"),
                   by=c("chrom","pos","rsids","ref","alt"),suffixes=c("_a","_b"))
bg <- subset(bg,is.finite(beta_a/sebeta_a) & is.finite(beta_b/sebeta_b) & sebeta_a>0 & sebeta_b>0)
stopifnot(nrow(bg)>100, !anyDuplicated(paste(bg$chrom,bg$pos %/% 1000000)))
za <- bg$beta_a/bg$sebeta_a
zb <- bg$beta_b/bg$sebeta_b
rho <- 2*sin(pi*cor(za,zb,method="spearman")/6)
save(data.frame(markers=nrow(bg),chromosomes=length(unique(bg$chrom)),
                pearson_z=cor(za,zb),rank_based_z=rho),"01_joint_lipid_covariance.tsv")

if (larger && !mixed) {
  # Outcome-blind, exploratory comparison of all primary off-chr11 variants to
  # the strongest discovery signal. A zero determinant implies proportional effects.
  anchor <- subset(z,snp=="rs174537" & eur & status=="retained")
  off <- subset(z,chr!=anchor$chr & eur & status=="retained")
  stopifnot(nrow(anchor)==1L,nrow(off)>0)
  cov_form <- function(g1,g2,s1,s2) (g1*s1)^2+(g2*s2)^2+2*g1*g2*rho*s1*s2
  contrast <- with(off,ara*anchor$gpc-gpc*anchor$ara)
  variance <- with(off,cov_form(anchor$gpc,-anchor$ara,se_ara,se_gpc)+
                     cov_form(-gpc,ara,anchor$se_ara,anchor$se_gpc))
  p_contrast <- 2*pnorm(-abs(contrast/sqrt(variance)))
  save(data.frame(snp=off$snp,anchor=anchor$snp,contrast=contrast,se=sqrt(variance),
                  p=p_contrast,p_holm=p.adjust(p_contrast,"holm")),
       "01_joint_lipid_proportionality.tsv")
}

# For each lipid, quantify the instrument information remaining after accounting for
# the other lipid. The covariance term reflects uncertainty in both SNP effects.
conditional_F <- function(x, other, sx, so, rho) {
  delta <- sum(x*other)/sum(other^2)
  sum((x-delta*other)^2/(sx^2+delta^2*so^2-2*delta*rho*sx*so))/(length(x)-1)
}
analyse <- function(panel) {
  d <- z[z[[panel]] & z$status=="retained",]
  X <- as.matrix(d[c("ara","gpc")])
  k <- nrow(X)
  if (k < 3L || qr(X)$rank < 2L)
    return(list(effect=data.frame(panel=panel,k=k,status="insufficient_rank_or_residual_df"),
                strength=data.frame(panel=panel,k=k,status="insufficient_rank_or_residual_df")))
  w <- 1/d$sy^2
  model <- lm(by ~ 0 + ara + gpc, data=d, weights=w)
  bhat <- unname(coef(model))
  Q <- sum(w*resid(model)^2)
  covariance <- summary(model)$cov.unscaled * max(1,Q/(k-2))
  se <- sqrt(diag(covariance))
  p <- 2*pnorm(-abs(bhat/se))
  paired_lipid <- if (mixed) "GeneRISK PC(18:0_20:4)" else "arachidonoyl-GPC"
  result <- data.frame(panel=panel,k=k,status="fitted",exposure=c("arachidonate",paired_lipid),
                       beta=bhat,se=unname(se),lower=bhat-qnorm(.975)*se,upper=bhat+qnorm(.975)*se,
                       p=unname(p),p_holm_two=unname(p.adjust(p,"holm")),Q=Q,df=k-2,
                       Q_p=pchisq(Q,k-2,lower.tail=FALSE),condition_scaled=kappa(scale(X,center=FALSE),exact=TRUE))
  scenarios <- c(empirical_rank=rho,empirical_pearson=cor(za,zb),neg_09=-.9,neg_05=-.5,
                 zero=0,pos_05=.5,pos_09=.9)
  strength <- do.call(rbind,lapply(names(scenarios),function(s) {
    r <- unname(scenarios[s])
    data.frame(panel=panel,k=k,status="fitted",scenario=s,rho=r,
               F_arachidonate=conditional_F(d$ara,d$gpc,d$se_ara,d$se_gpc,r),
               F_GPC=conditional_F(d$gpc,d$ara,d$se_gpc,d$se_ara,r))
  }))
  list(effect=result,strength=strength)
}
reports <- lapply(c("eur","fin"),analyse)
bind <- function(which) {
  xs <- lapply(reports,"[[",which)
  cols <- unique(unlist(lapply(xs,names)))
  do.call(rbind,lapply(xs,function(x) {for(n in setdiff(cols,names(x))) x[[n]] <- NA; x[cols]}))
}
save(bind("effect"),"01_joint_lipid_mvmr.tsv")
save(bind("strength"),"01_joint_lipid_strength.tsv")
