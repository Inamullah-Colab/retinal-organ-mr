args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2)
ref <- args[1]
.libPaths(c(file.path(ref,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(rtracklayer);library(GenomicRanges)})
source("outputs/read_effect_dosages.R")
dir <- "work/retina_panel/canada"
ids <- c("GCST90200358","GCST90200685")
single_exposure <- length(args)==2L
destination <- dir
if (single_exposure) {
  stopifnot(args[2] %in% ids)
  ids <- args[2]
  destination <- file.path("work/retina_panel/univariable",ids)
  dir.create(destination,recursive=TRUE,showWarnings=FALSE)
}
candidates <- rbindlist(lapply(ids,function(id) {
  x <- fread(file.path(dir,paste0(id,"_discovery.tsv")),colClasses=list(character="p_value"))
  x[,p_original_text:=p_value]
  x[,p_value:=as.numeric(p_original_text)]
  x[p_value<5e-8 & is.finite(beta/standard_error) & standard_error>0 &
      (beta/standard_error)^2>=10 & effect_allele_frequency>=.01 & effect_allele_frequency<=.99 &
      chromosome %in% 1:22 & effect_allele %in% c("A","C","G","T") &
      other_allele %in% c("A","C","G","T") & effect_allele!=other_allele &
      !paste0(effect_allele,other_allele) %in% c("AT","TA","GC","CG"),
    .(id=variant_id,chr=chromosome,pos38=base_pair_location,ea=effect_allele,oa=other_allele,
      study=id,p=p_value,p_original_text,z=abs(beta/standard_error))]
}))
candidates[,pair:=paste0(pmin(ea,oa),pmax(ea,oa))]
setorder(candidates,p,-z)
candidates <- unique(candidates,by=c("chr","pos38","pair"))
chain <- function(f) import.chain(file.path(ref,"tools/genome_chains",paste0(f,".chain")))
x38 <- GRanges(as.character(candidates$chr),IRanges(candidates$pos38,width=1),strand="+")
x37 <- liftOver(x38,chain("GRCh38_to_GRCh37"))
single <- which(lengths(x37)==1L)
forward <- unlist(x37[single])
back <- liftOver(forward,chain("GRCh37_to_GRCh38"))
good <- which(lengths(back)==1L)
# The return lift to the original build checks that each retained position maps back uniquely.
origin <- unlist(back[good])
ok <- as.character(seqnames(forward[good]))==as.character(seqnames(x38[single[good]])) &
      as.character(strand(forward[good]))=="+" &
      as.character(seqnames(origin))==as.character(seqnames(x38[single[good]])) &
      start(origin)==start(x38[single[good]]) & as.character(strand(origin))=="+"
candidates[,pos:=NA_integer_]
candidates$pos[single[good[ok]]] <- start(forward[good[ok]])
panel <- file.path(ref,"tools/setup_instruments/reference_EUR/EUR")
bim <- fread(paste0(panel,".bim"),header=FALSE,select=c(1,2,4,5,6))
setnames(bim,c("chr","reference_id","pos","a1","a2"))
bim[,bed_row:=.I]
bim <- bim[pos %in% candidates$pos]
bim[,pair:=paste0(pmin(a1,a2),pmax(a1,a2))]
z <- merge(candidates,bim,by=c("chr","pos","pair"))
z <- z[(is.na(id) | id=="" | id=="NA" | id==reference_id) & grepl("^rs[0-9]+$",reference_id)]
z <- z[!duplicated(reference_id) & !duplicated(reference_id,fromLast=TRUE)]
setorder(z,p,-z,reference_id)
z[,key:=reference_id]
n <- nrow(fread(paste0(panel,".fam"),header=FALSE))
g <- read_effect_dosages(z,panel,n)
r <- suppressWarnings(cor(g,use="pairwise.complete.obs"))
kept <- integer()
for (i in seq_len(nrow(z))) {
  near <- kept[z$chr[kept]==z$chr[i] & abs(z$pos[kept]-z$pos[i])<=1e7]
  if (is.finite(r[i,i]) && all(is.finite(r[i,near])) && all(r[i,near]^2 < .001)) kept <- c(kept,i)
}
stopifnot(n==503L,length(kept)>0)
z[,retained:=seq_len(.N) %in% kept]
fwrite(z,file.path(destination,"clump_audit.tsv"),sep="\t")
internal <- z[retained==TRUE,.(snp=reference_id,chr,pos38,start37=pos,ea,oa)]
if (single_exposure) {
  fwrite(internal,file.path(destination,"targets.tsv"),sep="\t")
  cat(ids,nrow(candidates),"eligible candidates,",nrow(z),"LD-matched,",nrow(internal),"selected SNPs\n")
  print(internal)
  quit(save="no")
}
fixed <- fread("work/larger_joint_lipids/targets.tsv")[eur==TRUE,.(snp,chr,pos38,start37,ea,oa)]
all <- unique(rbind(fixed,internal),by="snp")
all[,external:=snp %in% fixed$snp]
all[,canadian_selected:=snp %in% internal$snp]
stopifnot(!anyDuplicated(all[,.(chr,start37)]),!anyDuplicated(all[,.(chr,pos38)]))
fwrite(all,file.path(dir,"targets.tsv"),sep="\t")
cat(nrow(candidates),"distinct eligible Canadian candidates;",nrow(z),"matched;",length(kept),"Canadian leads\n")
print(all)
