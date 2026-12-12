r <- commandArgs(TRUE)[1]
.libPaths(c(file.path(r,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(coloc);library(rtracklayer);library(GenomicRanges)})
source("outputs/read_effect_dosages.R")
w <- "work/eye_screen"
x <- fread(file.path(w,"fads_canada.tsv"))
y <- fread(file.path(w,"fads_csi.tsv"))
pair <- function(a,b) paste0(pmin(a,b),pmax(a,b))
valid <- function(a,b) a %in% c("A","C","G","T") & b %in% c("A","C","G","T") & a!=b & !pair(a,b) %in% c("AT","CG")
x <- x[valid(effect_allele,other_allele) & standard_error>0 & is.finite(beta) & between(effect_allele_frequency,.01,.99)]
y <- y[valid(alt,ref) & se>0 & is.finite(beta) & between(eaf,.01,.99)]
lift <- function(x,c) liftOver(x,import.chain(file.path(r,"tools/genome_chains",paste0(c,".chain"))))
gr <- GRanges("11",IRanges(x$base_pair_location,width=1),strand="+")
hits <- lift(gr,"GRCh38_to_GRCh37")
idx <- which(lengths(hits)==1); h <- unlist(hits[idx]); back <- lift(h,"GRCh37_to_GRCh38")
j <- which(lengths(back)==1); orig <- unlist(back[j])
j <- j[as.character(seqnames(h[j]))=="11" & as.character(strand(h[j]))=="+" &
       as.character(seqnames(orig))=="11" & as.character(strand(orig))=="+" & start(orig)==start(gr[idx[j]])]
x <- x[idx[j],.(id=variant_id,pos=start(h[j]),pos38=base_pair_location,ea=effect_allele,oa=other_allele,
         fx=effect_allele_frequency,bx=beta,sx=standard_error,px=p_value)]
x[,key:=paste(pos,pair(ea,oa))]
y[,key:=paste(pos,pair(alt,ref))]
unique_key <- function(d) d[!duplicated(key) & !duplicated(key,fromLast=TRUE)]
z <- merge(unique_key(x),unique_key(y)[,.(key,alt,eaf,by=beta,sy=se,py=p,n)],by="key")
z[,fy:=ifelse(ea==alt,eaf,1-eaf)]
z[,by:=ifelse(ea==alt,by,-by)]
z <- z[abs(fx-fy)<=.10]
stopifnot(nrow(z[id=="rs102275"])==1L,all(is.finite(z$n)),median(z$n)>30000)
dataset <- function(d,which,scaling) {
 x <- which=="x"; b <- if(x)d$bx else d$by; s <- if(x)d$sx else d$sy
 freq <- if(x)d$fx else d$fy; N <- if(x)8299 else median(d$n)
 sdY <- if(scaling=="unit") 1 else suppressWarnings(coloc:::sdY.est(s^2,pmin(freq,1-freq),N))
 list(beta=b,varbeta=s^2,N=N,sdY=sdY,type="quant",snp=d$key,position=d$pos38)
}
out <- list()
for(flank in c(250000,500000,1000000)) {
 d <- z[abs(pos38-61790331)<=flank]
 for(scale in c("estimated","unit")) for(prior in c(1e-6,1e-5,5e-5)) {
  a <- dataset(d,"x",scale); b <- dataset(d,"y",scale)
  co <- suppressWarnings(coloc.abf(a,b,p1=1e-4,p2=1e-4,p12=prior))
  out[[length(out)+1L]] <- cbind(data.table(flank_bp=flank,scale=scale,p12=prior,
     x_lead=d$id[which.max(abs(d$bx/d$sx))],x_min_p=min(d$px),y_lead=d$id[which.min(d$py)],
     y_min_p=min(d$py),sd_x=a$sdY,sd_y=b$sdY),as.data.table(as.list(co$summary)))
 }
}
fwrite(rbindlist(out),"outputs/fads_csi_colocalization.tsv",sep="\t")
fwrite(z,file.path(w,"coloc_harmonized.tsv"),sep="\t")
# Secondary multi-signal sensitivity uses the smaller central window and external EUR LD.
panel <- file.path(r,"tools/setup_instruments/reference_EUR/EUR")
bim <- fread(paste0(panel,".bim"),header=FALSE);bim[,bed_row:=.I]
bim <- bim[V1==11 & abs(V4-61557803)<300000,.(key=paste(V4,pair(V5,V6)),a1=V5,a2=V6,bed_row,rid=V2)]
d <- merge(z[abs(pos38-61790331)<=250000],unique_key(bim),by="key")
g <- read_effect_dosages(d,panel,503L)
# The signed LD and summary effects must agree on variant order and effect allele.
# The frequency and missingness filters below restrict the external reference panel.
af <- colMeans(g,na.rm=TRUE)/2; keep <- which(is.finite(af) & pmin(af,1-af)>=.02 & abs(af-d$fx)<=.10 & abs(af-d$fy)<=.10 & colMeans(is.na(g))<=.05)
d <- d[keep]; g <- g[,keep,drop=FALSE]
for(j in seq_len(ncol(g))) g[is.na(g[,j]),j] <- mean(g[,j],na.rm=TRUE)
R <- cor(g)
set.seed(1712)
fits <- lapply(c("x","y"),function(tr){
 ds <- dataset(d,tr,"estimated");ds$LD <- R
 coloc::runsusie(ds,L=5,maxit=500,repeat_until_convergence=FALSE,estimate_residual_variance=FALSE)
})
qc <- data.table(flank_bp=250000,n_snps=nrow(d),reference_n=503,anchor_present="rs102275" %in% d$id,
      min_CSI_p=min(d$py),arachidonate_cs=length(fits[[1]]$sets$cs),CSI_cs=length(fits[[2]]$sets$cs),
      arachidonate_converged=fits[[1]]$converged,CSI_converged=fits[[2]]$converged)
fwrite(qc,"outputs/fads_csi_susie_status.tsv",sep="\t")
if(all(qc[,.(arachidonate_converged,CSI_converged)]) && all(qc[,.(arachidonate_cs,CSI_cs)]>0)){
 pp <- coloc::coloc.susie(fits[[1]],fits[[2]])$summary
 fwrite(pp,"outputs/fads_csi_susie_pairs.tsv",sep="\t")
}
