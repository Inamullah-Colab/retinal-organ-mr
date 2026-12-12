r <- commandArgs(TRUE)[1]
.libPaths(c(file.path(r,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages(library(data.table));setDTthreads(2)
source("work/retina_panel/allele_matching.R")
source("work/retina_panel/trait_labels.R")
w <- "work/eye_screen"
all <- fread(file.path(w,"instruments.tsv"))
mr <- function(d) {
 d <- d[status=="retained"]; k <- nrow(d)
 if(k==0) return(list(k=0L,beta=NA_real_,se=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_,Q_p=NA_real_,mean_F=NA_real_))
 b <- sum(d$bx*d$by/d$sy^2)/sum((d$bx/d$sy)^2)
 Q <- sum(((d$by-b*d$bx)/d$sy)^2)
 s <- sqrt((if(k>1) max(1,Q/(k-1)) else 1)/sum((d$bx/d$sy)^2))
 list(k=k,beta=b,se=s,lower=b-1.96*s,upper=b+1.96*s,p=2*pnorm(-abs(b/s)),
      Q_p=if(k>1)pchisq(Q,k-1,lower.tail=FALSE) else NA_real_,mean_F=mean((d$bx/d$sx)^2))
}
parts <- list()
follow <- list()
amdrows <- list()
for(o in names(label)){
 group <- if(o %in% c("H7_AMD","DRY_AMD","WET_AMD"))"amd" else if(o %in% c("RNFL","GCL","IPL","GCC","INL","OPL","PS","RPE","CSI"))"oct" else "fundus"
 d <- if(group=="amd") copy(all) else copy(all[!cohort %in% c("fundus exposure","OCT exposure")])
 y <- readout(file.path(w,"rows",paste0(group,"_",o,".tsv")),group)
 ky <- with(y,key(chr,pos,ea_y,oa_y))
 var <- with(d,key(chr,if(group=="amd") pos38 else pos37,ea,oa))
 idx <- match(var,ky); hit <- y[idx]
 sign <- ifelse(hit$ea_y==d$ea,1,-1)
 idok <- if(group=="oct") rep(TRUE,nrow(d)) else hit$snp_y==d$snp
 if(group!="oct"){
  more <- which(grepl("[,; ]",hit$snp_y))
  if(length(more)) idok[more] <- mapply(function(a,b)a %in% strsplit(b,"[,; ]+")[[1]],d$snp[more],hit$snp_y[more])
 }
 d[, `:=`(by=hit$b*sign,sy=hit$s,fy=ifelse(sign==1,hit$f,1-hit$f))]
 delta <- abs(d$fx-ifelse(d$freq=="MAF",pmin(d$fy,1-d$fy),d$fy))
 d[,status:=fcase(is.na(idx),"missing",var %in% ky[duplicated(ky)],"ambiguous",
    is.na(idok)|!idok,"id_mismatch",!is.finite(by)|!is.finite(sy)|sy<=0|!is.finite(fy)|fy<=0|fy>=1,"bad_outcome",
    group=="fundus"&(!is.finite(hit$info)|hit$info<.3),"low_INFO",
    !is.finite(bx)|!is.finite(sx)|sx<=0|bx==0,"bad_exposure",
    freq!="unavailable" & (!is.finite(delta)|delta>.10),"frequency_difference",default="retained")]
 if(o=="CSI") fwrite(d[cohort=="METSIM" & grepl("^arachidonate",trait)],"outputs/metsim_arachidonate_csi_snps.tsv",sep="\t")
 z <- d[,mr(.SD),by=.(cohort,trait)]
 if(group=="amd"){
  keep <- d[status=="retained"]
  amdrows[[o]] <- copy(keep)[,outcome:=o]
  setorder(keep,cohort,trait,snp)
  leads <- keep[, .SD[which.max(abs(bx/sx))],by=.(cohort,trait)]
  leads[,outcome:=o];follow[[o]] <- leads
  sens <- keep[cohort=="METSIM" & grepl("docosahexaenoyl",trait)]
  out <- rbindlist(lapply(unique(sens$chr),function(ch) cbind(data.table(omit_chr=ch),as.data.table(mr(sens[chr!=ch])))))
  fwrite(out,file.path(w,paste0("omit_chr_",o,".tsv")),sep="\t")
 }
 z[,outcome:=o];parts[[o]] <- z
}
allres <- rbindlist(parts)
arm <- allres[cohort %in% c("fundus exposure","OCT exposure")]
arm[,holm_78:=p.adjust(p,"holm",n=78)]
fwrite(arm,"outputs/retinal_features_to_amd.tsv",sep="\t")
res <- allres[!cohort %in% c("fundus exposure","OCT exposure")]
ca <- fread("outputs/canadian_separate_mr_results.tsv")[panel=="exposure_specific",
 .(cohort="CLSA",trait=ifelse(exposure=="Arachidonate","arachidonate (20:4n6)","1-stearoyl-2-arachidonoyl-GPC (18:0/20:4)"),
    outcome,k,beta,se,lower,upper,p,Q_p,mean_F)]
res <- rbind(res,ca,use.names=TRUE)
stopifnot(nrow(res)==322L*29L,nrow(arm)==78L,!anyDuplicated(res[,.(cohort,trait,outcome)]))
# Keep the full forward family in the adjustment before the heatmap filters any rows.
res[,holm_all:=p.adjust(p,method="holm",n=.N)]
res[,BH_all:=p.adjust(p,method="BH",n=.N)]
res[,holm_cohort:=p.adjust(p,method="holm",n=.N),by=cohort]
res[,outcome_label:=unname(label[outcome])]
fwrite(res,"outputs/multi_cohort_eye_screen.tsv",sep="\t",na="NA")
shared <- merge(res[cohort=="CLSA"],res[cohort=="METSIM"],by=c("trait","outcome"),suffixes=c("_CA","_FI"))
shared[,p_concordant:=ifelse(sign(beta_CA)==sign(beta_FI),pmax(p_CA,p_FI),1)]
shared[,holm_58:=p.adjust(p_concordant,"holm",n=58)]
fwrite(shared,"outputs/canada_metsim_concordance.tsv",sep="\t")
rev <- fread(file.path(r,"research/qiang_313_retina_cvd_2026_11_22/outputs/retina_to_qiang_OVERLAP_LIMITED.tsv"))
rev[,outcome:=sub("^[^:]+:","",exposure)]
rev[outcome %in% c("AMD","AMD_liability"),outcome:="H7_AMD"]
rev <- rev[outcome %in% names(label),.(trait=metabolite,outcome,k_reverse=n,beta_reverse=beta,p_reverse=p_naive)]
rev[,holm_reverse:=p.adjust(p_reverse,"holm",n=.N)]
role <- merge(res[cohort=="Qiang UKB",.(trait,outcome,k,beta,p,holm_all)],rev,by=c("trait","outcome"),all.x=TRUE)
role[,directional_pattern:=fcase(is.na(p_reverse),"reverse unavailable",holm_all<.05 & holm_reverse<.05,"both directions flagged",holm_all<.05,"metabolite to eye flagged",holm_reverse<.05,"eye to metabolite flagged",default="neither direction flagged")]
fwrite(role,"outputs/bidirectional_eye_screen.tsv",sep="\t")
tested <- rbind(res[holm_all<.05,.(cohort,trait,outcome)],arm[holm_78<.05,.(cohort,trait,outcome)])
fwrite(merge(tested,rbindlist(follow),by=c("cohort","trait","outcome")),file.path(w,"followup.tsv"),sep="\t")
hitsnps <- merge(tested,rbindlist(amdrows),by=c("cohort","trait","outcome"))
hitsnps[,snp_F:=(bx/sx)^2]
fwrite(hitsnps,"outputs/corrected_hit_snp_evidence.tsv",sep="\t")
lead <- fread(file.path(w,"followup.tsv"))[,.(cohort,trait,outcome,index_snp=snp,index_chr=chr)]
omit <- merge(hitsnps,lead,by=c("cohort","trait","outcome"))
omit <- omit[,mr(.SD[chr!=index_chr]),by=.(cohort,trait,outcome,index_snp,index_chr)]
setnames(omit,c("k","beta","se","lower","upper","p","Q_p","mean_F"),paste0("omit_index_chr_",c("k","beta","se","lower","upper","p","Q_p","mean_F")))
results <- rbind(res[holm_all<.05,.(cohort,trait,outcome,k,beta,se,lower,upper,p,Q_p,mean_F,adjusted_p=holm_all,family_size=9338L)],
 arm[holm_78<.05,.(cohort,trait,outcome,k,beta,se,lower,upper,p,Q_p,mean_F,adjusted_p=holm_78,family_size=78L)])
fwrite(merge(results,omit,by=c("cohort","trait","outcome")),"outputs/corrected_eye_screen_hits.tsv",sep="\t")
cat("Cross-cohort screen\n")
print(res[,.(tests=.N,fitted=sum(is.finite(p)),holm=sum(holm_all<.05,na.rm=TRUE),bh=sum(BH_all<.05,na.rm=TRUE)),by=cohort])
print(shared[outcome=="CSI" & grepl("^arachidonate",trait),.(beta_FI,se_FI,k_FI,lower_FI,upper_FI,p_FI,Q_p_FI,mean_F_FI,holm_58)])
print(res[cohort!="Qiang UKB"][order(p)][1:8,.(cohort,trait,outcome,k,beta,p,holm_all)])
print(arm[order(p)][1:5]);print(role[,.N,by=directional_pattern])
