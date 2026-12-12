# Identify published LIFE leads and preserve membership of the original GCL instrument panel for matching.
r <- commandArgs(TRUE)[1]
.libPaths(c(file.path(r,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(rtracklayer);library(GenomicRanges)})
source("outputs/read_effect_dosages.R")
w <- "work/independent_oct"
d <- unique(fread(file.path(w,"LIFE_GCL.tsv"))[,.(snp=rsid,ea=as.character(LIFE_effectAllele),oa=as.character(LIFE_otherAllele),
 bx=as.numeric(LIFE_Beta),sx=as.numeric(LIFE_SE),p_life=as.numeric(LIFE_P),uk_ea=UKBB_effectAllele,uk_oa=UKBB_otherAllele,
 b_uk=as.numeric(UKBB_Beta),s_uk=as.numeric(UKBB_SE),aligned_uk=as.numeric(LIFE_realBeta))])
stopifnot(!anyDuplicated(d$snp))
prior <- fread("outputs/corrected_hit_snp_evidence.tsv")[trait=="GCL" & outcome=="DRY_AMD"]
d[,original_panel:=snp %in% prior$snp]
panel <- file.path(r,"tools/setup_instruments/reference_EUR/EUR")
bim <- fread(paste0(panel,".bim"),header=FALSE);bim[,bed_row:=.I]
d <- merge(d,bim[V2 %in% d$snp,.(snp=V2,chr=V1,pos37=V4,a1=V5,a2=V6,bed_row)],by="snp",all.x=TRUE)
pair <- function(a,b)paste0(pmin(a,b),pmax(a,b))
d[,status:=fcase(is.na(bed_row),"missing LD",!is.finite(bx)|!is.finite(sx)|sx<=0,"missing LIFE effect",
 !pair(ea,oa) %in% c("AC","AG","CT","GT"),"ambiguous allele pair",pair(ea,oa)!=pair(a1,a2)|pair(ea,oa)!=pair(uk_ea,uk_oa),"allele mismatch",default="eligible")]
z <- d[status=="eligible"]
stopifnot(all(abs(z$aligned_uk-ifelse(z$ea==z$uk_ea,z$bx,-z$bx))<1e-7))
g <- GRanges(as.character(z$chr),IRanges(z$pos37,width=1),strand="+")
lift <- function(x,c)liftOver(x,import.chain(file.path(r,"tools/genome_chains",paste0(c,".chain"))))
h <- lift(g,"GRCh37_to_GRCh38");stopifnot(all(lengths(h)==1))
h <- unlist(h); back <- lift(h,"GRCh38_to_GRCh37")
stopifnot(all(lengths(back)==1),all(start(unlist(back))==start(g)),all(as.character(strand(h))=="+"),all(seqnames(h)==seqnames(g)))
z[,pos38:=start(h)];z[,key:=snp]; setorder(z,snp)
G <- read_effect_dosages(z,panel,503);L <- cor(G,use="pairwise.complete.obs")^2;z[,fref:=colMeans(G,na.rm=TRUE)/2]
kept <- integer()
for(i in order(-abs(z$b_uk/z$s_uk))){
 near <- kept[z$chr[kept]==z$chr[i] & abs(z$pos37[i]-z$pos37[kept])<1e7]
 if(all(is.finite(L[i,near])) && all(L[i,near]<.001))kept<-c(kept,i)
}
z[,published_panel:=seq_len(.N) %in% kept]
fwrite(d,file.path(w,"candidate_status.tsv"),sep="\t")
fwrite(z,file.path(w,"candidates.tsv"),sep="\t")
fwrite(z[,.(snp,chr,pos38,pos37)],file.path(w,"targets.tsv"),sep="\t")
print(d[,.N,by=status]);print(z[,table(original_panel,published_panel)])
