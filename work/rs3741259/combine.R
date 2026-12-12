# Express this cross-assay lookup on allele T so the sign is comparable across source files.
args <- commandArgs(TRUE)
ref <- args[1]
s <- "rs3741259"
scratch <- "work/rs3741259"
ids <- c("C229","C100001869","C100008991","C100004328")
catalog <- read.delim(file.path(ref,"data/metabolomics/metsim_yin_2022/phenotypes.tsv"))
row <- function(cohort, trait, id, b, se, p, n) {
 data.frame(cohort,trait,id,snp=s,build="GRCh38",chr=11,pos=61514878,effect_allele="T",other_allele="C",beta_T=b,se,p,study_or_variant_n=n)
}
metsim <- do.call(rbind, lapply(ids,function(id) {
 d <- read.delim(file.path(scratch,paste0(id,".tsv")),colClasses=c(ref="character",alt="character"))
 stopifnot(nrow(d)==1,d$rsids==s,d$chrom==11,d$pos==61514878,d$alt=="T",d$ref=="C")
 row("METSIM", catalog$phenostring[match(id,catalog$phenocode)],id,d$beta,d$sebeta,d$pval,NA_integer_)
}))
r <- read.delim(file.path(ref,"research/all_retina_followup_2026_11_22/outputs/species_target_GCST90277304.tsv"))
r <- r[r$snp==s,]
stopifnot(nrow(r)==1,r$chr==11,r$pos38==61514878,r$status=="aligned",r$seen==1,r$id_conflicts==0,r$ea=="C",r$oa=="T")
gr <- row("GeneRISK","Phosphatidylcholine (18:0_20:4)","GCST90277304",-r$beta_aligned,r$se,10^(-r$p_or_neglog),7174L)
q <- read.delim(file.path(scratch,"qiang.tsv"),colClasses=c(ea="character",oa="character"))
stopifnot(nrow(q)==313,!anyDuplicated(q$trait),all(q$status=="aligned" & q$chr==11 & q$pos38==61514878 & q$snp==s & q$position_rows==1 & q$id_conflicts==0 & q$ea=="C" & q$oa=="T"))
uk <- row("Qiang UK Biobank", q$trait,q$trait,-q$beta_aligned,q$se,q$p,q$observed_n)
a <- rbind(metsim,gr,uk[order(uk$p),])
write.table(a, "outputs/rs3741259_lipid_associations.tsv",sep="\t",row.names=FALSE,quote=FALSE,na="NA")
print(head(a,12)[,c("cohort","trait","beta_T","p")],row.names=FALSE)
