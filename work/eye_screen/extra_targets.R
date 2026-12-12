# Assemble additional point and interval lookups by source study for the follow-up analyses.
r <- commandArgs(TRUE)[1]
.libPaths(c(file.path(r,"tools/R_setup/library"),.libPaths()))
library(data.table)
w <- "work/eye_screen"
f <- fread(file.path(w,"followup.tsv"))
f[,id:=fcase(cohort=="METSIM","C100008991",cohort=="OCT exposure","GCL",default=trait)]
inst <- fread(file.path(w,"instruments.tsv"))[cohort %in% c("fundus exposure","OCT exposure")]
amd <- fread(file.path(r,"research/expanded_retina_mediator_2026_11_22/outputs/amd_instruments/amd_independent.tsv"))
eyes <- rbind(inst,amd[,.(cohort="AMD liability",trait="H7_AMD",snp=reference_snp,chr,pos37=pos_grch37_provisional,ea=effect_allele,oa=other_allele,bx=beta,sx=se,fx=eaf,freq="EAF",pos38)],use.names=TRUE)
fwrite(eyes,file.path(w,"eyes.tsv"),sep="\t")
ms <- fread(file.path(r,"data/metabolomics/metsim_yin_2022/phenotypes.tsv"))
m <- ms[phenocode %in% c("C229","C100001869","C100004328","C100008991"),.(id=phenocode,trait=phenostring,cohort="METSIM",assembly=38L,path=file.path(r,"data/metabolomics/metsim_yin_2022",paste0(phenocode,".tsv.gz")))]
cafile <- function(id) file.path("work/retina_panel/canada",paste0(id,"_buildGRCh38.tsv.gz"))
cc <- c("GCST90200358","GCST90200685")
cad <- c("GCST90024949","GCST90025147")
m <- rbind(m,data.table(id=cc,trait=c("arachidonate (20:4n6)","1-stearoyl-2-arachidonoyl-GPC (18:0/20:4)"),cohort="CLSA",assembly=38L,path=cafile(cc)),
 data.table(id=cad,trait=c("cadby_PC_P_18_0_22_5","cadby_TG_48_3_NL_18_2"),cohort="Cadby",assembly=37L,path=file.path(r,"data/metabolomics/cadby_2022_pilot",paste0(cad,"_buildGRCh37.tsv.gz"))),
 data.table(id="GCST90277304",trait="PC(18:0_20:4)",cohort="GeneRISK",assembly=38L,path=file.path(r,"studies/zhu_2024_aortic_stenosis_omics/data/gwas_catalog_selected/GCST90277304/GCST90277304.tsv.gz")))
qi <- unique(f[cohort=="Qiang UKB",trait]); a <- unique(f$outcome)
m <- rbind(m,data.table(id=qi,trait=qi,cohort="Qiang UKB",assembly=37L,path=file.path(r,"data/metabolomics/public_gwas_qiang_2025/files",paste0(qi,".tsv.gz"))),
 data.table(id="GCL",trait="GCL",cohort="OCT exposure",assembly=37L,path=file.path(r,"data/retinal/oct_zekavat_2024/Zekavat2021_RetinalLayerThickness_EU.GCL.standardized.tsv.gz")),
 data.table(id=a,trait=a,cohort="FinnGen",assembly=38L,path=file.path(r,"studies/han_2023_amd_metabolomics/data/finngen_r13_amd",paste0("finngen_R13_",a,".gz"))))
stopifnot(all(file.exists(m$path)),!anyDuplicated(m$id))
dir.create(file.path(w,"extra"),showWarnings=FALSE)
for(i in seq_len(nrow(m))) {
 id0 <- m$id[i]; asmb <- m$assembly[i]; field <- paste0("pos",asmb)
 v <- if(i<=9) unique(eyes[,.(chr,pos=get(field))]) else data.table(chr=integer(),pos=integer())
 win <- unique(f[id==id0|outcome==id0,.(chr,pos=get(field))])
 t <- rbind(v[,.(chr,low=pos,high=pos)],win[,.(chr,low=pos-510000,high=pos+510000)])
 fwrite(t,file.path(w,"extra",paste0(id0,"_targets.tsv")),sep="\t")
}
fwrite(m,file.path(w,"extra","manifest.tsv"),sep="\t")
