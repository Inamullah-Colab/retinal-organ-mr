# Use the saved joint-model estimates and instrument diagnostics when formatting the analysis report.
ref <- commandArgs(TRUE)[1]
.libPaths(c(file.path(ref,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages(library(data.table))
r <- fread("outputs/retinal_joint_mr_all_results.tsv")
q <- fread("outputs/retinal_joint_mr_snp_audit.tsv")
stopifnot(nrow(r)==174L,all(is.finite(r$p)),all(r$p>=0 & r$p<=1))
prev <- fread("outputs/01_larger_joint_lipid_mvmr.tsv")[panel=="eur"]
replicate <- r[model=="METSIM_external" & outcome=="medianDiameter_artery"]
stopifnot(max(abs(prev$p-replicate$p))<1e-10,max(abs(prev$beta-replicate$beta))<1e-10)
for (m in unique(r$model)) for (o in unique(r$outcome)) {
  input <- q[model==m & outcome==o & status=="retained"]
  output <- r[model==m & outcome==o]
  rho <- if(m=="METSIM_external") .428733657437713 else .3839891
  x <- as.matrix(input[,.(a,g)])
  s <- as.matrix(input[,.(sa,sg)])
  for (k in 1:2) {
    j <- 3-k
    delta <- unname(coef(lm(x[,k]~0+x[,j])))
    coefvec <- numeric(2); coefvec[k] <- 1; coefvec[j] <- -delta
    variances <- vapply(seq_len(nrow(x)),function(i) {
      v <- s[i,]*coefvec
      drop(t(v)%*%matrix(c(1,rho,rho,1),2)%*%v)
    },numeric(1))
    alt_F <- sum(drop(x%*%coefvec)^2/variances)/(nrow(x)-1L)
    stopifnot(abs(alt_F-output$conditional_F[k])<1e-5)
  }
}
source("work/retina_panel/trait_labels.R")
stopifnot(setequal(names(label),unique(r$outcome)))
file <- file("outputs/canadian_lipid_retinal_mr.md","w",encoding="UTF-8")
line <- function(...) cat(...,"\n",file=file,sep="")
line("# Canadian joint MR of arachidonate and arachidonoyl-GPC for retinal outcomes\n")
line("The two exact Canadian metabolites gave nominal associations with median arterial diameter on the original instrument panel. The conditional F-statistics were 1.19 and 1.24. The panel could not reliably separate the two effects. None of the 58 primary tests passed Holm correction. All nine OCT measures and all three FinnGen AMD outcomes had nominal p-values above 0.05.\n")
line("## Canadian exposure data\n")
line("We downloaded the two original GRCh38 GWAS files and matched each to the publisher's MD5. The Canadian Longitudinal Study on Aging measured arachidonate (20:4n6) and 1-stearoyl-2-arachidonoyl-GPC (18:0/20:4). The study included up to 8,299 participants. The two files contained 15,431,405 and 15,429,840 variant rows respectively. [Chen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7614162/)\n")
line("| Exposure | Verified data file | MD5 |\n|---|---|---|")
for(i in c(1,2)){
  id <- c("GCST90200358","GCST90200685")[i]
  name <- paste0(id,"_buildGRCh38.tsv.gz")
  link <- paste0("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90200001-GCST90201000/",id,"/",name)
  line("| ",c("Arachidonate","Arachidonoyl-GPC")[i]," | [",name,"](",link,") | ",c("fe2b0987244d4b5bb90c94f1832c0a25","532ce6f649d942cd841aca9d5b0a487c")[i]," |")
}
line("\n## Instruments and conditional strength\n")
line("| Exposure coefficients and selection | Fundus and AMD SNPs | Fundus and AMD F, arachidonate / GPC | OCT SNPs | OCT F, arachidonate / GPC |\n|---|---:|---:|---:|---:|")
models <- c(CLSA_external="Canadian, previous Finnish-selected panel (primary)",CLSA_selected="Canadian, Canadian-selected panel",METSIM_external="Finnish METSIM, previous Finnish-selected panel")
for(m in names(models)) {
 p <- r[model==m & outcome=="medianDiameter_artery"]; o <- r[model==m & outcome=="GCL"]
 pair <- function(x) paste(sprintf("%.2f",x),collapse=" / ")
 line("| ",models[m]," | ",p$k[1]," | ",pair(p$conditional_F)," | ",o$k[1]," | ",pair(o$conditional_F)," |")
}
line("\nThe primary analysis reused the previously chosen eight European-reference SNPs from Finnish METSIM/GeneRISK discovery. Seven passed the Canadian checks. The frequency of rs57815521 was 0.62% in Canadian arachidonate and 0.61% in Canadian GPC, below the 1% threshold. Each primary outcome retained the same seven SNPs, so conditional F is identical across outcomes. Selection in Canada gave five instruments from 610 eligible distinct genome-wide candidates, 596 of which matched the LD reference. We selected by exposure p < 5 x 10^-8 and marginal F >= 10, retained common non-palindromic SNPs, round-trip mapped GRCh38 and GRCh37 positions, and pruned at r^2 < 0.001 within 10 Mb in the 503-person 1000 Genomes European panel. Selection used exposure data alone. Reusing Canadian data for selection can exaggerate SNP-exposure associations.\n")
line("Each effect is a direct-effect coefficient from a joint inverse-variance weighted regression through the origin with multiplicative overdispersion and a floor of one on the residual scale. P-values are two-sided normal approximations. The Sanderson conditional F calculation used the two SNP-exposure standard errors and an estimated sampling-error correlation of 0.384, based on 1,879 common, genome-spaced background SNPs. Assuming zero correlation gave primary F values of 0.85 and 0.88. The usual benchmark is 10. Individual-level exposure covariance was unavailable. [Conditional F method](https://doi.org/10.1002/sim.9133)\n")
line("## Median retinal arterial diameter\n")
line("| Exposure | Primary beta | Nominal 95% CI | Primary MR p | Holm p across 58 | Canadian-selected beta | Canadian-selected MR p |\n|---|---:|---:|---:|---:|---:|---:|")
for(e in unique(r$exposure)) {
  a <- r[model=="CLSA_external" & outcome=="medianDiameter_artery" & exposure==e]
  b <- r[model=="CLSA_selected" & outcome=="medianDiameter_artery" & exposure==e]
  line(sprintf("| %s | %+.3f | %+.3f to %+.3f | %.4f | %.3f | %+.3f | %.3f |",e,a$beta,a$lower,a$upper,a$p,a$p_holm_58,b$beta,b$p))
}
line("\nThe Canadian-selected model reversed both point-estimate signs. Both panels were conditionally weak, so neither the direction nor the size of a lipid-specific causal effect is established. Effect sizes refer to retinal GWAS units per metabolite GWAS unit. AMD effects in the downloadable table are on the log-odds scale.\n")
for(g in c("fundus","oct","amd")){
  line("## ",c(fundus="Fundus vascular phenotypes",oct="OCT layer measures",amd="Age-related macular degeneration")[[g]],"\n")
  line("| Outcome | Primary arachidonate p | Primary GPC p | Canadian-selected arachidonate p | Canadian-selected GPC p |\n|---|---:|---:|---:|---:|")
  for(o in intersect(names(label),r[group==g,outcome])) {
    a <- r[model=="CLSA_external" & outcome==o,p]
    b <- r[model=="CLSA_selected" & outcome==o,p]
    line(sprintf("| %s | %.4f | %.4f | %.4f | %.4f |",label[o],a[1],a[2],b[1],b[2]))
  }
  line()
}
line("## Quality checks and limits\n")
line("Fundus outcomes were matched by rsID, coordinate and allele pair using A2 as the published effect allele. FinnGen R13 outcomes were matched using GRCh38, rsID and ALT. For OCT, the files lack rsIDs and imputation INFO. We matched the GRCh37 position and forward allele pair, using the ALT-effect convention supported by the reference workspace's cross-check against published signals. The OCT portal reports 33,129 unrelated participants while the extracted records report 38,485. The model uses the supplied beta and SE independently of that sample-count field. The OCT results remain exploratory. [Fundus source](https://zenodo.org/records/12779552)  /  [OCT dataset](https://kp4cd.org/node/1158)  /  [FinnGen summary-statistic definitions](https://finngen.gitbook.io/documentation/data-description)\n")
line("We required a maximum aligned frequency spread of 0.10 for Canadian instruments. For METSIM, only minor allele frequencies were available, so the comparison used minor allele frequency. One Finnish instrument failed this check for OCT. FinnGen overall, dry and wet AMD and the UK Biobank retinal imaging traits include related outcomes and possibly overlapping participants. These analyses reuse the same outcomes across instrument panels. Participant overlap between the exposure and outcome GWAS could not be checked directly. The Canadian and Finnish results are therefore a comparison of exposure data sources with shared outcome data. [Overall AMD](https://r13.risteys.finngen.fi/endpoints/H7_AMD)  /  [Dry AMD](https://r13.risteys.finngen.fi/endpoints/DRY_AMD)  /  [Wet AMD](https://r13.risteys.finngen.fi/endpoints/WET_AMD)\n")
line("Conditional relevance was weak in every panel. Independence from confounders remains unverified. The FADS-region instruments affect other lipids, leaving horizontal pleiotropy and the exclusion restriction unresolved. All effect p-values and intervals are conventional IVW approximations under these limitations. Holm correction covers the 29 outcomes and two exposures within each model. The smallest primary p-value was 0.00357 for GPC and venous vascular density (Holm p = 0.207).\n")
line("The complete table contains 174 direct-effect estimates across three analyses, including conditional F, confidence intervals, nominal and Holm p-values and heterogeneity p-values. The SNP audit records allele alignment and exclusions. The MR estimates and nominal p-values were checked against the MendelianRandomization R package, the F-statistics against a separate covariance-matrix calculation, and the Finnish median arterial diameter results against the previous thesis run. [Full numerical results](retinal_joint_mr_all_results.tsv)  /  [SNP-level audit](retinal_joint_mr_snp_audit.tsv)")
close(file)
