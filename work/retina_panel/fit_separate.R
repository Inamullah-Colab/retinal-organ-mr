ref <- commandArgs(TRUE)[1]
.libPaths(c(file.path(ref,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(MendelianRandomization)})
source("work/retina_panel/allele_matching.R")
source("work/retina_panel/trait_labels.R")
source("outputs/read_effect_dosages.R")
base <- "work/retina_panel"
work <- file.path(base,"univariable")
ids <- c(Arachidonate="GCST90200358","Arachidonoyl-GPC"="GCST90200685")
matched <- fread("outputs/retinal_joint_mr_snp_audit.tsv")[model %in% c("CLSA_external","CLSA_selected")]
joint <- fread("outputs/retinal_joint_mr_all_results.tsv")[model %in% c("CLSA_external","CLSA_selected")]
groups <- unique(joint[,.(group,outcome)])
stopifnot(nrow(groups)==29L,setequal(names(label),groups$outcome))

# Test each exposure's eligible SNPs against each outcome without conditioning
# eligibility on the other exposure.
align_outcome <- function(t,y,group) {
  target <- with(t,key(chr,if(group=="amd") pos38 else start37,ea,oa))
  raw <- with(y,key(chr,pos,ea_y,oa_y))
  idx <- match(target,raw)
  hit <- y[idx]
  sign <- ifelse(hit$ea_y==t$ea,1,-1)
  fy <- ifelse(sign==1,hit$f,1-hit$f)
  idok <- if(group=="oct") rep(TRUE,nrow(t)) else
    mapply(function(asked,seen) !is.na(seen) && asked %in% strsplit(seen,"[,; ]+")[[1]],t$snp,hit$snp_y)
  status <- fcase(is.na(idx),"missing_coordinate_or_alleles",
                  target %in% raw[duplicated(raw)],"ambiguous",
                  !idok,"id_mismatch",
                  !is.finite(t$bx) | !is.finite(t$sx) | t$sx<=0 | t$bx==0,"invalid_exposure",
                  !is.finite(hit$b) | !is.finite(hit$s) | hit$s<=0 | !is.finite(fy) |
                    fy<=0 | fy>=1,"invalid_outcome",
                  group=="fundus" & (!is.finite(hit$info) | hit$info<.3),"low_outcome_info",
                  !is.finite(t$fx) | pmin(t$fx,1-t$fx)<.01,"low_or_unknown_exposure_maf",
                  abs(fy-t$fx)>.10,"frequency_mismatch", default="retained")
  cbind(t,data.table(by=sign*hit$b,sy=hit$s,fy,status))
}

fit <- function(data) {
  d <- data[status=="retained"]
  n <- nrow(d)
  if(n==0L) return(data.table(k=0L,method="unavailable"))
  w <- 1/d$sy^2
  denom <- sum(w*d$bx^2)
  b <- sum(w*d$bx*d$by)/denom
  Q <- sum(w*(d$by-b*d$bx)^2)
  s <- sqrt(if(n>1L) max(1,Q/(n-1L))/denom else 1/denom)
  pval <- 2*pnorm(-abs(b/s))
  # With first-order weights and one instrument, the Wald test reduces to the SNP-outcome
  # z test. The independent implementation below checks the multi-instrument fit.
  if(n==1L) {
    stopifnot(abs(b-d$by/d$bx)<1e-10,abs(pval-2*pnorm(-abs(d$by/d$sy)))<1e-10)
  } else {
    check <- mr_ivw(mr_input(bx=d$bx,bxse=d$sx,by=d$by,byse=d$sy),
                    model="random",weights="simple",distribution="normal")
    stopifnot(abs(b-check@Estimate)<1e-8,abs(s-check@StdError)<1e-8,abs(pval-check@Pvalue)<1e-8)
  }
  f <- (d$bx/d$sx)^2
  data.table(k=n,method=if(n==1L) "Wald ratio" else "IVW",
             mean_F=mean(f),min_F=min(f),max_F=max(f),n_F_lt_10=sum(f<10),
             beta=b,se=s,lower=b-qnorm(.975)*s,upper=b+qnorm(.975)*s,p=pval,
             Q=if(n>1L) Q else NA_real_,Q_df=if(n>1L) n-1L else NA_integer_,
             Q_p=if(n>1L) pchisq(Q,n-1L,lower.tail=FALSE) else NA_real_,
             most_weighted_snp=d$snp[which.max(w*d$bx^2)],largest_weight_fraction=max(w*d$bx^2)/denom)
}
exposures <- lapply(ids,function(id) {
  t <- fread(file.path(work,id,"targets.tsv"))
  x <- fread(file.path(base,"canada",paste0(id,"_discovery.tsv")))
  val <- aligned(t,x)
  setnames(val,c("bx","sx","fx"))
  cbind(t,val)
})
rows <- list()
audits <- list()
for(i in seq_len(nrow(groups))) {
  g0 <- groups$group[i]
  o <- groups$outcome[i]
  fname <- paste0(g0,"_",o,".tsv")
  a <- readout(file.path(base,"rows_canada",fname),g0)
  b <- readout(file.path(work,"rows_new",fname),g0)
  overlap <- intersect(with(a,key(chr,pos,ea_y,oa_y)),with(b,key(chr,pos,ea_y,oa_y)))
  stopifnot(!length(overlap))
  y <- rbind(a,b)
  for(e in names(ids)) {
    exposure_specific <- align_outcome(exposures[[e]],y,g0)
    arms <- list(exposure_specific=exposure_specific)
    for(m in c("CLSA_external","CLSA_selected")) {
      d <- matched[model==m & outcome==o]
      use <- c("snp","chr","pos38","start37","ea","oa","by","sy","fy","status")
      xnames <- if(e=="Arachidonate") c("a","sa","fa") else c("g","sg","fg")
      input <- d[,c(use,xnames),with=FALSE]
      setnames(input,xnames,c("bx","sx","fx"))
      arms[[m]] <- input
    }
    for(arm in names(arms)) {
      d <- arms[[arm]]
      d[,snp_F:=(bx/sx)^2]
      result <- fit(d)
      for(z in list(d,result)) {
        set(z,j="panel",value=arm);set(z,j="exposure",value=e)
        set(z,j="outcome",value=o);set(z,j="group",value=g0)
      }
      audits[[length(audits)+1L]] <- d
      rows[[length(rows)+1L]] <- result
    }
  }
}
res <- rbindlist(rows,fill=TRUE)
audit <- rbindlist(audits,fill=TRUE)
res[,p_holm_58:=p.adjust(p,method="holm",n=58L),by=panel]
res[,outcome_label:=unname(label[outcome])]
keys <- c("group","outcome","outcome_label","exposure")
setcolorder(res,c(keys,"panel","k","method","mean_F","p","p_holm_58"))
stopifnot(nrow(res)==174L,all(is.finite(res$p)),all(res$k>0))
fwrite(res,"outputs/canadian_separate_mr_results.tsv",sep="\t",na="NA")
fwrite(audit,"outputs/canadian_separate_mr_snp_audit.tsv",sep="\t",na="NA")
compact <- NULL
for(arm in c("exposure_specific","CLSA_external","CLSA_selected")) {
  tab <- res[panel==arm,c(keys,"k","mean_F","beta","p","p_holm_58"),with=FALSE]
  prefix <- switch(arm,exposure_specific="specific",CLSA_external="same7",CLSA_selected="same5")
  fields <- setdiff(names(tab),keys)
  setnames(tab,fields,paste(prefix,fields,sep="_"))
  compact <- if(is.null(compact)) tab else merge(compact,tab,by=keys)
}
for(m in c("CLSA_external","CLSA_selected")) {
  tab <- joint[model==m,.(group,outcome,exposure,k,conditional_F,beta,p,p_holm_58)]
  jkeys <- c("group","outcome","exposure")
  fields <- setdiff(names(tab),jkeys)
  setnames(tab,fields,paste(if(m=="CLSA_external") "joint7" else "joint5",fields,sep="_"))
  compact <- merge(compact,tab,by=jkeys)
}
stopifnot(nrow(compact)==58L,all(compact$same7_k==compact$joint7_k),all(compact$same5_k==compact$joint5_k))
setorder(compact,group,outcome,exposure)
fwrite(compact,"outputs/canadian_separate_vs_joint.tsv",sep="\t",na="NA")

# Compute LD between the two strongest discovery instruments on the same EUR reference.
leads <- rbindlist(lapply(ids,function(id) {
  a <- fread(file.path(work,id,"clump_audit.tsv"))[retained==TRUE]
  a[which.max(z)]
}))
bfile <- file.path(ref,"tools/setup_instruments/reference_EUR/EUR")
dos <- read_effect_dosages(leads,bfile,503L)
cat("Lead SNP reference r-squared:",cor(dos,use="pairwise.complete.obs")[1,2]^2,"\n")
print(res[,.(n=uniqueN(outcome),min_k=min(k),max_k=max(k),min_F=min(mean_F),
             max_F=max(mean_F),smallest_p=min(p),smallest_holm=min(p_holm_58)),by=.(exposure,panel)])
print(res[panel=="exposure_specific" & (outcome=="medianDiameter_artery" | p<.05),
          .(exposure,outcome,k,mean_F,beta,p,p_holm_58)])
