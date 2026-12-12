r <- commandArgs(TRUE)[1]
.libPaths(c(file.path(r,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(coloc);library(rtracklayer);library(GenomicRanges)})
w <- "work/eye_screen"
path <- function(f) file.path(w,"extra",f)
m <- fread(path("manifest.tsv"))
pair <- function(a,b) paste0(pmin(a,b),pmax(a,b))
keyfun <- function(c,p,a,b) paste(c,p,pair(a,b))
uniq <- function(d) d[!duplicated(key) & !duplicated(key,fromLast=TRUE)]
std <- function(i) {
 d <- fread(path(paste0(m$id[i],"_rows.tsv")))
 a <- switch(m$cohort[i],
 "METSIM"=d[,.(chr=chrom,pos,ea=alt,oa=ref,id=rsids,b=beta,s=sebeta,fr=maf,n=if(m$id[i]=="C100008991")6107L else NA_integer_)],
 "CLSA"=d[,.(chr=chromosome,pos=base_pair_location,ea=effect_allele,oa=other_allele,id=variant_id,b=beta,s=standard_error,fr=effect_allele_frequency,n=8299L)],
 "GeneRISK"=d[is.finite(info) & info>=.3,.(chr=chromosome,pos=base_pair_location,ea=effect_allele,oa=other_allele,id=rsid,b=beta,s=standard_error,fr=effect_allele_frequency,n)],
 "Cadby"=d[,.(chr=chromosome,pos=base_pair_location,ea=effect_allele,oa=other_allele,id=variant_id,b=beta,s=standard_error,fr=NA_real_,n=NA_integer_)],
 "Qiang UKB"=d[,.(chr=get("#CHROM"),pos=POS,ea=A1,oa=AX,id=ID,b=BETA,s=SE,fr=A1_FREQ,n=OBS_CT)],
 "OCT exposure"=d[,.(chr,pos,ea=alt,oa=ref,id="",b=beta,s=se,fr=eaf,n)],
 "FinnGen"=d[,.(chr=get("#chrom"),pos,ea=alt,oa=ref,id=rsids,b=beta,s=sebeta,fr=af_alt,n=NA_integer_)])
 a <- a[ea %in% c("A","C","G","T") & oa %in% c("A","C","G","T") & ea!=oa & !pair(ea,oa) %in% c("AT","CG") & is.finite(b) & is.finite(s) & s>0]
 a[,key:=keyfun(chr,pos,ea,oa)]
 uniq(a)
}
files <- setNames(lapply(seq_len(nrow(m)),std),m$id)
eyes <- fread(file.path(w,"eyes.tsv"))
mr <- function(d) {
 k <- nrow(d)
 if(!k)return(list(k=0L,beta=NA_real_,se=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_,Q_p=NA_real_,mean_F=NA_real_))
 den <- sum((d$bx/d$sy)^2); beta <- sum(d$bx*d$by/d$sy^2)/den
 Q <- sum(((d$by-beta*d$bx)/d$sy)^2);se <- sqrt((if(k>1)max(1,Q/(k-1)) else 1)/den)
 list(k=k,beta=beta,se=se,lower=beta-1.96*se,upper=beta+1.96*se,p=2*pnorm(-abs(beta/se)),Q_p=if(k>1)pchisq(Q,k-1,lower.tail=FALSE) else NA_real_,mean_F=mean((d$bx/d$sx)^2))
}
idmatch <- function(id,snp) mapply(function(a,b) b %in% strsplit(a,"[,; ]+")[[1]],as.character(id),snp,USE.NAMES=FALSE)
rev <- list()
for(i in 1:9) {
 d <- copy(eyes); y <- files[[m$id[i]]]
 d[,key:=keyfun(chr,if(m$assembly[i]==38)pos38 else pos37,ea,oa)]
 h <- y[match(d$key,y$key)]; sg <- ifelse(d$ea==h$ea,1,-1)
 delta <- if(m$cohort[i]=="METSIM") abs(pmin(d$fx,1-d$fx)-h$fr) else abs(d$fx-ifelse(sg==1,h$fr,1-h$fr))
 idok <- idmatch(h$id,d$snp)
 if(m$cohort[i]=="Cadby") idok <- idok|is.na(h$id)|!startsWith(h$id,"rs")
 ok <- is.finite(h$s) & idok & (m$cohort[i]=="Cadby"| (is.finite(delta)&delta<=.10))
 d[, `:=`(by=h$b*sg,sy=h$s,ok=ok)]
 res <- d[,mr(.SD[ok==TRUE]),by=.(eye_exposure=trait)]
 res[,`:=`(cohort=m$cohort[i],metabolite_outcome=m$trait[i])]
 rev[[i]] <- res
}
rev <- rbindlist(rev)
# The reverse screen counts each study-assay combination within its original 243 tests.
rev[,holm_243:=p.adjust(p,"holm",n=243)]
fwrite(rev,"outputs/eye_to_molecular_lipid_mr.tsv",sep="\t")
print(rev[eye_exposure=="CSI" & startsWith(metabolite_outcome,"arachidonate")])
print(rev[order(p)][1:3]);stopifnot(nrow(rev)==243)

f <- fread(file.path(w,"followup.tsv"))
f[,id:=fcase(cohort=="METSIM","C100008991",cohort=="OCT exposure","GCL",default=trait)]
needs <- unique(rbindlist(lapply(unique(f[cohort!="METSIM",id]),function(id) files[[id]][,.(chr,pos)])))
gr <- GRanges(as.character(needs$chr),IRanges(needs$pos,width=1),strand="+")
lift <- function(x,direction) liftOver(x,import.chain(file.path(r,"tools/genome_chains",paste0(direction,".chain"))))
mapped <- lift(gr,"GRCh37_to_GRCh38"); inds <- which(lengths(mapped)==1); h <- unlist(mapped[inds])
back <- lift(h,"GRCh38_to_GRCh37"); ok <- which(lengths(back)==1); z <- unlist(back[ok])
ok <- ok[as.character(seqnames(h[ok]))==as.character(seqnames(gr[inds[ok]])) & as.character(strand(h[ok]))=="+" & as.character(strand(z))=="+" & as.character(seqnames(z))==as.character(seqnames(gr[inds[ok]])) & start(z)==start(gr[inds[ok]])]
map <- copy(needs[inds[ok]]);map[,pos38:=start(h[ok])]
out <- list()
for(i in seq_len(nrow(f))){
 fi <- f[i]; x <- copy(files[[fi$id]]);y <- copy(files[[fi$outcome]])
 if(fi$cohort!="METSIM") x <- merge(x,map,by=c("chr","pos")) else x[,pos38:=pos]
 x <- x[chr==fi$chr & abs(pos38-fi$pos38)<=500000 & between(fr,.01,.99)]
 x[,key:=keyfun(chr,pos38,ea,oa)];x <- uniq(x)
 y <- y[chr==fi$chr & abs(pos-fi$pos38)<=500000 & between(fr,.01,.99)]
 d <- merge(x,y,by="key",suffixes=c("_x","_y"))
 if(fi$cohort!="OCT exposure")d <- d[idmatch(id_y,id_x)]
 d[,fy:=ifelse(ea_x==ea_y,fr_y,1-fr_y)]
 d <- if(fi$cohort=="METSIM") d[abs(fr_x-pmin(fy,1-fy))<=.10] else d[abs(fr_x-fy)<=.10]
 anchor <- d[pos38==fi$pos38 & pair(ea_x,oa_x)==pair(fi$ea,fi$oa)]
 stopifnot(nrow(anchor)==1,abs(anchor$b_x*(if(anchor$ea_x==fi$ea)1 else -1)-fi$bx)<1e-6,nrow(d)>50)
 sdY <- suppressWarnings(coloc:::sdY.est(d$s_x^2,pmin(d$fr_x,1-d$fr_x),median(d$n_x)))
 ds1 <- list(snp=d$key,beta=d$b_x,varbeta=d$s_x^2,sdY=sdY,type="quant")
 ds2 <- list(snp=d$key,beta=d$b_y,varbeta=d$s_y^2,type="cc")
 for(prior in c(1e-6,1e-5,5e-5)){
  co <- suppressWarnings(coloc.abf(ds1,ds2,p1=1e-4,p2=1e-4,p12=prior))
  out[[length(out)+1]] <- cbind(fi[,.(cohort,trait,outcome,index_snp=snp,chr,pos38,flank_bp=500000L)],data.table(p12=prior,exposure_min_p=2*pnorm(-max(abs(d$b_x/d$s_x))),AMD_min_p=2*pnorm(-max(abs(d$b_y/d$s_y))),sd_exposure=sdY),as.data.table(as.list(co$summary)))
 }
}
tab <- rbindlist(out)
fwrite(tab,"outputs/corrected_hit_index_colocalization.tsv",sep="\t")
print(tab[p12==1e-5,.(pairs=.N,strong_H4=sum(PP.H4.abf>=.8),strong_H3=sum(PP.H3.abf>=.8)),by=cohort])
print(tab[p12==1e-5 & cohort!="Qiang UKB",.(trait,outcome,nsnps,PP.H3.abf,PP.H4.abf)])
