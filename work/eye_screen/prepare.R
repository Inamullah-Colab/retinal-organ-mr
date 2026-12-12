# Keep cohort, trait and allele-frequency convention with each instrument before outcome lookup.
r <- commandArgs(TRUE)[1]
.libPaths(c(file.path(r,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(rtracklayer);library(GenomicRanges)})
source("outputs/read_effect_dosages.R")
w <- "work/eye_screen"
research <- file.path(r,"research")
readr <- function(folder,file) fread(file.path(research,folder,"outputs",file))
ms <- "mendelian_randomization/metsim_pilot_v1"
base <- function(x,cohort,trait,freq="EAF"){
 data.table(snp=x$reference_snp,chr=x$chr,pos37=x$pos_grch37_provisional,
  ea=x$effect_allele,oa=x$other_allele,bx=x$beta,sx=x$se,fx=x$eaf,
  cohort=cohort,trait=trait,freq=freq)
}
catlog <- fread(file.path(r,"data/metabolomics/metsim_yin_2022/phenotypes.tsv"))
small <- lapply(c("C229","C100001869","C100004328","C100008991"),function(id){
 x <- readr(ms,paste0("03_clumped/",id,".independent.tsv"))
 m <- readr(ms,paste0("02_liftover_audit/",id,".liftover_audit.tsv"))
 j <- match(x$source_id,m$rsids_source)
 stopifnot(!anyNA(j),all(x$effect_allele==m$effect_allele_grch37[j]),all(x$beta==m$beta_alt[j]))
 x$eaf <- m$maf[j]
 base(x,"METSIM",catlog[phenocode==id,phenostring],"MAF")
})
small[[5]] <- base(readr("two_study_in_scope_2026_11_22","03_clumped/GCST90277304.independent.tsv"),"GeneRISK","PC(18:0_20:4)")
for(id in c("cadby_PC_P_18_0_22_5","cadby_TG_48_3_NL_18_2")){
 small[[length(small)+1L]] <- base(readr("mendelian_randomization/pilot_v1",paste0("03_clumped/",id,".independent.tsv")),"Cadby",id,"unavailable")
}
s <- rbindlist(small)
panel <- file.path(r,"tools/setup_instruments/reference_EUR/EUR")
bim <- fread(paste0(panel,".bim"),header=FALSE)
bim[,bed_row:=.I]
s <- merge(s,bim[V2 %in% s$snp,.(snp=V2,chr=V1,pos37=V4,a1=V5,a2=V6,bed_row)],by=c("snp","chr","pos37"))
s <- s[ea!=oa & !paste0(ea,oa) %in% c("AT","TA","GC","CG") &
      ((ea==a1 & oa==a2)|(ea==a2 & oa==a1))]
s[,key:=snp]
setorder(s,trait)
filtered <- s[,{
 d <- .SD[order(-abs(bx/sx))]
 dos <- read_effect_dosages(d,panel,503L)
 ld <- cor(dos,use="pairwise.complete.obs")^2
 kept <- integer()
 for(i in seq_len(nrow(d))){
  near <- kept[d$chr[kept]==d$chr[i] & abs(d$pos37[kept]-d$pos37[i])<=1e7]
  if(is.finite(ld[i,i]) && all(is.finite(ld[i,near])) && all(ld[i,near]<.001)) kept <- c(kept,i)
 }
 d[kept]
},by=.(cohort,trait)]
g <- GRanges(as.character(filtered$chr),IRanges(filtered$pos37,width=1),strand="+")
chain <- function(s) import.chain(file.path(r,"tools/genome_chains",paste0(s,".chain")))
lift <- liftOver(g,chain("GRCh37_to_GRCh38"));stopifnot(all(lengths(lift)==1))
h <- unlist(lift); back <- liftOver(h,chain("GRCh38_to_GRCh37"))
stopifnot(all(lengths(back)==1),all(start(unlist(back))==start(g)),all(as.character(strand(h))=="+"),all(seqnames(h)==seqnames(g)))
filtered[,pos38:=start(h)]
filtered[,c("a1","a2","bed_row","key"):=NULL]
add <- function(folder,file,cohort) {
 x <- readr(folder,file); z <- base(x,cohort,x$trait);z[,pos38:=x$pos38];z
}
qdir <- "qiang_313_retina_cvd_2026_11_22"
edir <- "retinal_phenotypes_assumption_audit_2026_11_22"
all <- rbindlist(list(filtered,add(qdir,"qiang_instruments.tsv","Qiang UKB"),
            add(edir,"fundus_independent_instruments.tsv","fundus exposure"),
            add(edir,"zekavat_independent_instruments.tsv","OCT exposure")),use.names=TRUE)
stopifnot(!anyDuplicated(all[,.(cohort,trait,snp)]))
fwrite(all,file.path(w,"instruments.tsv"),sep="\t")
t <- unique(all[,.(snp,chr,pos38,start37=pos37)])
stopifnot(!anyDuplicated(t$snp))
fwrite(t,file.path(w,"targets.tsv"),sep="\t")
print(all[,.(traits=uniqueN(trait),SNPs=uniqueN(snp)),by=cohort])
