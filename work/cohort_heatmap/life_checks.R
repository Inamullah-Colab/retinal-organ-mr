# Read the LIFE and UK coefficients separately so the imaging source can change while the partner GWAS stays fixed.
r <- commandArgs(TRUE)[1]
.libPaths(c(file.path(r,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages(library(data.table)); setDTthreads(2)
source("outputs/read_effect_dosages.R")
w <- "work/cohort_heatmap"
readout <- function(s) fread(file.path("outputs",paste0(s,".tsv")))
raw <- fread(file.path(w,"life.tsv"),na.strings=c("","NA","#N/A"))
raw[layer=="ISOS+PS",layer:="PS"]
pub <- unique(raw[,.(feature=layer,snp=rsid,la=LIFE_effectAllele,lo=LIFE_otherAllele,lb=as.numeric(LIFE_Beta),ls=as.numeric(LIFE_SE),
                       ua=UKBB_effectAllele,uo=UKBB_otherAllele,aligned=as.numeric(LIFE_realBeta))])
stopifnot(!anyDuplicated(pub[,.(feature,snp)]))
uk <- fread("work/eye_screen/eyes.tsv")[cohort=="OCT exposure"]
z <- merge(uk,pub,by.x=c("trait","snp"),by.y=c("feature","snp"))
pair <- function(a,b)paste0(pmin(a,b),pmax(a,b))
z <- z[pair(ea,oa)==pair(la,lo) & pair(ea,oa)==pair(ua,uo) & pair(ea,oa) %in% c("AC","AG","CT","GT") & is.finite(lb) & is.finite(ls) & ls>0]
stopifnot(all(abs(z$aligned-ifelse(z$la==z$ua,z$lb,-z$lb))<1e-7))
z[,life:=ifelse(ea==la,lb,-lb)]
panel <- file.path(r,"tools/setup_instruments/reference_EUR/EUR")
bim <- fread(paste0(panel,".bim"),header=FALSE);bim[,bed_row:=.I]
z <- merge(z,bim[V2 %in% z$snp,.(snp=V2,chr=V1,pos37=V4,a1=V5,a2=V6,bed_row)],by=c("snp","chr","pos37"))
stopifnot(all(pair(z$ea,z$oa)==pair(z$a1,z$a2)))
z[,key:=snp];G<-read_effect_dosages(z,panel,503L);z[,ref_freq:=colMeans(G,na.rm=TRUE)/2]
stopifnot(uniqueN(z$trait)==8,!anyDuplicated(z[,.(trait,snp)]))
fit <- function(b,s,y,sy){
 k <- length(b);stopifnot(k>0)
 den <- sum((b/sy)^2);v <- sum(b*y/sy^2)/den;Q <- sum(((y-v*b)/sy)^2)
 se <- sqrt((if(k>1)max(1,Q/(k-1)) else 1)/den)
 ff <- (b/s)^2
 list(k=k,beta=v,se=se,p=2*pnorm(-abs(v/se)),mean_F=mean(ff),median_F=median(ff),weak=sum(ff<10),
      Q_p=if(k>1)pchisq(Q,k-1,lower.tail=FALSE) else NA_real_)
}
groupfit <- function(d,study,name){
 if(study=="FinnGen" && name=="DRY_AMD"){
  e<-d[trait=="RPE"]
  audit<-rbindlist(lapply(e$snp,function(id){
   t<-e[snp!=id];as.data.table(c(list(omitted=id),fit(t$life,t$ls,t$by,t$sy)))
  }))
  fwrite(merge(audit,e[,.(omitted=snp,chr,life,ls,by,sy,share_information=(life/sy)^2/sum((life/sy)^2))],by="omitted"),file.path(w,"rpe_dry_sensitivity.tsv"),sep="\t")
 }
 a <- d[,fit(life,ls,by,sy),by=trait]
 b <- d[,fit(bx,sx,by,sy),by=trait]
 setnames(b,names(b)[-1],paste0("matched_UKB_",names(b)[-1]))
 res<-merge(a,b,by="trait");res[, `:=`(partner=study,measure=name)]
 stopifnot(nrow(res)==8L);res
}
match_file <- function(h,study,name,assembly,kind){
 p <- copy(z);h[,ky:=paste(chr,pos,pair(a,b))]
 h <- h[!duplicated(ky) & !duplicated(ky,fromLast=TRUE)]
 ky <- with(p,paste(chr,if(assembly==38)pos38 else pos37,pair(ea,oa)))
 idx <- match(ky,h$ky);hit <- h[idx];sg <- ifelse(hit$a==p$ea,1,-1)
 idOK <- mapply(function(id,snp) snp %in% strsplit(as.character(id),"[,; ]+")[[1]],hit$id,p$snp)
 if(study=="Cadby")idOK <- idOK|is.na(hit$id)|!startsWith(hit$id,"rs")
 fy <- ifelse(sg==1,hit$f,1-hit$f)
 good <- switch(kind,MAF=abs(pmin(p$ref_freq,1-p$ref_freq)-hit$f)<=.1,
                     EAF=abs(p$ref_freq-fy)<=.1,no_frequency=rep(TRUE,nrow(p)))
 p[, `:=`(by=hit$y*sg,sy=hit$s)];p<-p[which(idOK & good & is.finite(p$by)&is.finite(p$sy)&p$sy>0)]
 groupfit(p,study,name)
}
acc<-list();ad<-c("H7_AMD","DRY_AMD","WET_AMD")
for(a in ad){
 h<-fread(file.path("work/eye_screen/rows",paste0("amd_",a,".tsv")))[,.(chr=get("#chrom"),pos,a=alt,b=ref,id=rsids,y=beta,s=sebeta,f=af_alt)]
 acc[[a]]<-match_file(h,"FinnGen",a,38,"EAF")
}
m<-fread("work/eye_screen/extra/manifest.tsv")[cohort %in% c("METSIM","CLSA","Cadby","GeneRISK")]
for(i in seq_len(nrow(m))){
 h<-fread(file.path("work/eye_screen/extra",paste0(m$id[i],"_rows.tsv")));c<-m$cohort[i]
 h<-switch(c,METSIM=h[,.(chr=chrom,pos,a=alt,b=ref,id=rsids,y=beta,s=sebeta,f=maf)],
  CLSA=h[,.(chr=chromosome,pos=base_pair_location,a=effect_allele,b=other_allele,id=variant_id,y=beta,s=standard_error,f=effect_allele_frequency)],
  GeneRISK=h[info>=.3 & is.finite(info),.(chr=chromosome,pos=base_pair_location,a=effect_allele,b=other_allele,id=rsid,y=beta,s=standard_error,f=effect_allele_frequency)],
  Cadby=h[,.(chr=chromosome,pos=base_pair_location,a=effect_allele,b=other_allele,id=variant_id,y=beta,s=standard_error,f=NA_real_)])
 acc[[m$id[i]]] <- match_file(h,c,m$trait[i],m$assembly[i],switch(c,METSIM="MAF",Cadby="no_frequency","EAF"))
}
root <- file.path(r,"research/qiang_313_retina_cvd_2026_11_22/outputs")
qi <- fread(file.path(root,"source_manifest.tsv"))$trait
for(a in qi){
 h<-fread(file.path(root,"targets",paste0(a,".tsv")))[status=="aligned",.(chr,pos=pos37,a=ea,b=oa,id=snp,y=beta_aligned,s=se,f=eaf_aligned)]
 acc[[a]]<-match_file(h,"Qiang UKB",a,37,"EAF")
}
out<-rbindlist(acc);stopifnot(nrow(out)==8L*(322L+3L))
out[,family:=ifelse(partner=="FinnGen","LIFE OCT to AMD","LIFE OCT to metabolites")]
out[,holm:=p.adjust(p,"holm",n=.N),by=family]
orig<-readout("independent_gcl_dry_amd")[analysis=="LIFE-Adult on original-matched SNPs"]
gcl<-out[trait=="GCL" & measure=="DRY_AMD"];stopifnot(gcl$k==orig$k,abs(gcl$p-orig$p)<1e-10)
fwrite(out,file.path(w,"life_checks.tsv"),sep="\t")
print(out[,.(tests=.N,min_k=min(k),max_k=max(k),positive=sum(holm<.05)),by=family])
print(out[order(holm)][1:12,.(trait,partner,measure,k,beta,p,holm,mean_F)])
