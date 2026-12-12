args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4)
larger <- length(args) == 4L && args[4] == "generisk"
ref <- args[1]
scratch <- args[2]
out <- args[3]
.libPaths(c(file.path(ref, "tools/R_setup/library"), .libPaths()))
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
source(file.path(out, "read_effect_dosages.R"))
pilot <- file.path(ref, "research/mendelian_randomization/metsim_pilot_v1/outputs")
panel_dir <- file.path(ref, "tools/setup_instruments/reference_EUR")
bfile <- file.path(panel_dir, "EUR")
# The union is exposure-selected. Keep each metabolite identifier so the joint
# instrument panel can be traced to its discovery assay.
ids <- c("C229", "C100001869")
leads <- rbindlist(lapply(ids, function(id) {
  x <- fread(file.path(pilot, "02_reference_matching", paste0(id, ".matched.tsv")))
  m <- fread(file.path(pilot, "02_liftover_audit", paste0(id, ".liftover_audit.tsv")))
  x <- x[p_original < 5e-8 & F_approx >= 10]
  m <- m[, .(source_id=rsids_source, pos38=pos_grch38, chr=chr_grch37,
             pos_grch37_provisional=pos_grch37, effect_allele=effect_allele_grch37,
             other_allele=other_allele_grch37, ref38=ref_grch38, alt38=alt_grch38)]
  j <- merge(x, m, by=c("source_id","chr","pos_grch37_provisional","effect_allele","other_allele"))
  stopifnot(nrow(x)==nrow(j), !anyDuplicated(j$reference_snp))
  j[, .(id=reference_snp, chr, pos=pos_grch37_provisional, pos38, ea=effect_allele,
        oa=other_allele, ref38, alt38, exposure=id, p=p_original, score=neglog10p)]
}))
stopifnot(all(leads$exposure %in% ids))
setorder(leads, p, id, exposure)
if (larger) {
  cohort <- file.path(ref,"research/two_study_in_scope_2026_11_22/outputs")
  gwas <- "GCST90277304"
  x <- fread(file.path(cohort,"02_reference_matching",paste0(gwas,".matched.tsv")))
  m <- fread(file.path(cohort,"02_liftover_audit",paste0(gwas,".liftover_audit.tsv")))
  x <- x[p_original < 5e-8 & F_approx >= 10]
  m <- m[lift_strand=="+" & chr==chr_grch37, .(source_id=rsids_source,chr,
         pos_grch37_provisional=pos_grch37,pos38=pos_grch38,
         effect_allele=effect_allele38,other_allele=other_allele38)]
  j <- merge(x,m,by=c("source_id","chr","pos_grch37_provisional","effect_allele","other_allele"))
  stopifnot(nrow(j)==nrow(x),!anyDuplicated(j$reference_snp))
  leads <- rbind(leads,j[,.(id=reference_snp,chr,pos=pos_grch37_provisional,pos38,
                 ea=effect_allele,oa=other_allele,ref38=other_allele,alt38=effect_allele,
                 exposure=gwas,p=p_original,score=neglog10p)])
  setorder(leads,-score,id,exposure)
}
z <- leads[!duplicated(id)]
bim <- fread(paste0(bfile, ".bim"), header=FALSE, select=c(1,2,4,5,6))
setnames(bim,c("chr","id","pos","a1","a2"))
bim[, bed_row := .I]
z <- merge(z, bim[id %in% z$id], by=c("id","chr","pos"),sort=FALSE)
stopifnot(nrow(z) == uniqueN(leads$id), all((z$ea==z$a1 & z$oa==z$a2) | (z$ea==z$a2 & z$oa==z$a1)))
setorder(z,p,id)
if (larger) setorder(z,-score,id)
z[,key := id]
fam <- fread(paste0(bfile,".fam"),header=FALSE)
panel <- fread(file.path(panel_dir,"integrated_call_samples_v3.20130502.ALL.panel"),
               fill=TRUE,header=TRUE,select=1:2)
pop <- panel[[2]][match(fam$V2,panel[[1]])]
stopifnot(!anyNA(pop), length(pop)==503L, sum(pop=="FIN")==99L)
g <- read_effect_dosages(z,bfile,nrow(fam))
prune <- function(dosage) {
  r <- suppressWarnings(cor(dosage, use="pairwise.complete.obs"))
  kept <- integer()
  for (i in seq_len(nrow(z))) {
    if (!is.finite(r[i,i]) || sd(dosage[,i],na.rm=TRUE)==0) next
    near <- kept[z$chr[kept]==z$chr[i] & abs(z$pos[kept]-z$pos[i])<=1e7]
    if (any(!is.finite(r[i,near])) || any(r[i,near]^2 >= .001)) next
    kept <- c(kept,i)
  }
  z$id %in% z$id[kept]
}
z[, eur := prune(g)]
z[, fin := prune(g[pop=="FIN",,drop=FALSE])]
fwrite(z[,.(id,chr,pos,pos38,p,exposure,eur,fin)], file.path(scratch,"clump_audit.tsv"), sep="\t")
if (larger) {
  fwrite(merge(leads,z[,.(id,eur,fin)],by="id"),
         file.path(out,"01_larger_joint_lipid_discovery.tsv"),sep="\t")
}
w <- z[eur | fin, .(snp=id,chr,pos38,start37=pos,end37=pos,end38=pos38,
                     ea,oa,ref38,alt38,eur,fin)]
fwrite(w, file.path(scratch,"targets.tsv"),sep="\t")
print(w)
