# Keep the separate and joint estimates aligned by exposure and endpoint when formatting their comparison.
ref <- commandArgs(TRUE)[1]
.libPaths(c(file.path(ref,"tools/R_setup/library"),.libPaths()))
suppressPackageStartupMessages(library(data.table))
source("work/retina_panel/trait_labels.R")
out <- "outputs"
readtab <- function(name) fread(file.path(out,name))
comp <- readtab("canadian_separate_vs_joint.tsv")
res <- readtab("canadian_separate_mr_results.tsv")
aud <- readtab("canadian_separate_mr_snp_audit.tsv")
joint <- readtab("retinal_joint_mr_all_results.tsv")
src <- readtab("retinal_joint_mr_snp_audit.tsv")
stopifnot(nrow(comp)==58L,nrow(res)==174L,length(unique(comp$outcome))==29L)
for (arm in c("CLSA_external","CLSA_selected")) {
  old <- src[model==arm & status=="retained"]
  check <- merge(aud[panel==arm & status=="retained"],old,by=c("group","outcome","snp"),
                 suffixes=c("_new","_old"))
  stopifnot(nrow(check)==2*nrow(old),all(check$ea_new==check$ea_old),
            all(check$by_new==check$by_old),all(check$sy_new==check$sy_old),
            all(check$bx==ifelse(check$exposure=="Arachidonate",check$a,check$g)))
}
gpc <- comp[exposure=="Arachidonoyl-GPC"]
stopifnot(max(abs(gpc$specific_p-gpc$same5_p))<1e-12,
          all(comp[exposure=="Arachidonate",specific_k]==1L),
          all(gpc$specific_k==5L),all(comp$specific_p_holm_58>.05))
stopifnot(max(abs(comp$specific_p_holm_58-p.adjust(comp$specific_p,"holm")))<1e-12)
report <- file(file.path(out,"canadian_separate_vs_joint_mr.md"),"w",encoding="UTF-8")
line <- function(...) cat(...,"\n",file=report,sep="")
fmt <- function(p) ifelse(p<.01,sprintf("%.5f",p),sprintf("%.3f",p))
line("# Canadian retinal MR for each lipid separately\n")
line("Neither lipid showed an association with median retinal arterial diameter when analysed separately. The smallest univariable p-value across 29 outcomes and two lipids was 0.00175 for arachidonate and the OCT choroid-sclera interface (Holm p = 0.102). None of the 58 primary tests passed that correction.\n")
line("## Median retinal arterial diameter\n")
line("| Canadian exposure | Exposure-specific SNPs | Marginal F | Separate beta (95% CI) | Separate p | Same seven SNPs, separate p | Same seven SNPs, joint beta (nominal 95% CI) | Joint conditional F | Joint p |")
line("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
for(e in c("Arachidonate","Arachidonoyl-GPC")) {
  a <- res[outcome=="medianDiameter_artery" & panel=="exposure_specific" & exposure==e]
  b <- comp[outcome=="medianDiameter_artery" & exposure==e]
  j <- joint[outcome=="medianDiameter_artery" & model=="CLSA_external" & exposure==e]
  line(sprintf("| %s | %d | %.2f | %+.4f (%+.4f to %+.4f) | %s | %s | %+.3f (%+.3f to %+.3f) | %.2f | %s |",e,a$k,a$mean_F,a$beta,a$lower,a$upper,fmt(a$p),fmt(b$same7_p),j$beta,j$lower,j$upper,j$conditional_F,fmt(j$p)))
}
line("\nOn the identical seven-SNP panel, the smaller nominal joint p-values came with conditional F-statistics near one. The instruments predict the shared lipid signal much more precisely than they distinguish the two exposures. The direct-effect signs and magnitudes remain poorly determined.\n")
line("## Instrument strength\n")
line("Marginal F is the squared exposure z-statistic for each SNP, averaged without weights when there are several. Conditional F assesses how much information is available for one lipid after accounting for the other. All outcomes retained the same SNPs within each panel, so each F applies to all 29 outcomes. [Conditional strength method](https://doi.org/10.1002/sim.9133)\n")
line("| Instrument panel | Lipid | SNPs | Mean marginal F | Per-SNP F range | SNPs with F < 10 | Conditional F in joint model |")
line("|---|---|---:|---:|---:|---:|---:|")
model_names <- c(exposure_specific="Selected separately in Canada",CLSA_external="Original seven, selected in Finland",CLSA_selected="Five, selected jointly in Canada")
for(m in names(model_names)) for(e in c("Arachidonate","Arachidonoyl-GPC")) {
  a <- res[outcome=="medianDiameter_artery" & panel==m & exposure==e]
  val <- joint[outcome=="medianDiameter_artery" & model==m & exposure==e,conditional_F]
  line(sprintf("| %s | %s | %d | %.2f | %s | %d | %s |",model_names[m],e,a$k,a$mean_F,
       if(a$k==1L) sprintf("%.2f",a$min_F) else sprintf("%.3g to %.2f",a$min_F,a$max_F),
       a$n_F_lt_10,if(length(val)) sprintf("%.2f",val) else "See matched panels below"))
}
line("\nOnly rs102275 passed independent selection for arachidonate. GPC had five instruments. Its FADS-region lead rs174564 carried 92.3% of the IVW weight for median arterial diameter. The two lead SNPs had r-squared = 0.960 in the 503-person European reference. A single SNP cannot support a between-SNP heterogeneity test. Shared lipid pathways or other effects of this locus could explain nominal associations.\n")
line("| Lipid | Exposure-specific SNP | Aligned allele | Marginal F |")
line("|---|---|---|---:|")
s <- aud[panel=="exposure_specific" & outcome=="medianDiameter_artery"][order(exposure,-snp_F)]
for(i in seq_len(nrow(s))) {
  line(sprintf("| %s | %s | %s | %.2f |",s$exposure[i],s$snp[i],s$ea[i],s$snp_F[i]))
}
line("\n## P-values across all 29 outcomes\n")
line("**Specific** uses each lipid's own Canadian instruments. **Seven, separate** fits each lipid alone on the exact seven SNPs in the earlier primary joint model. **Seven, joint** gives the earlier p-value for each lipid holding the other fixed. All table entries are nominal two-sided p-values.\n")
for(g in c("fundus","oct","amd")) {
  line("### ",c(fundus="Fundus vascular phenotypes",oct="OCT layers and boundaries",amd="FinnGen R13 age-related macular degeneration")[[g]],"\n")
  line("| Outcome | Arachidonate, specific | Arachidonate, seven, separate | Arachidonate, seven, joint | GPC, specific | GPC, seven, separate | GPC, seven, joint |")
  line("|---|---:|---:|---:|---:|---:|---:|")
  for(o in intersect(names(label),comp[group==g,outcome])) {
    a <- comp[outcome==o & exposure=="Arachidonate"]
    b <- comp[outcome==o & exposure=="Arachidonoyl-GPC"]
    vals <- c(a$specific_p,a$same7_p,a$joint7_p,b$specific_p,b$same7_p,b$joint7_p)
    line("| ",label[o]," | ",paste(fmt(vals),collapse=" | ")," |")
  }
  line()
}
line("## Analysis and interpretation\n")
line("The two Canadian Longitudinal Study on Aging exposures were arachidonate (20:4n6), GCST90200358, and 1-stearoyl-2-arachidonoyl-GPC (18:0/20:4), GCST90200685. Both raw files matched the publisher's MD5. We selected instruments independently for each exposure from genome-wide significant variants (p < 5 x 10^-8), with marginal F >= 10 and minor allele frequency >= 1%. We excluded palindromic SNPs, verified forward-strand coordinate conversion in both directions, and pruned at r-squared < 0.001 within 10 Mb using 503 European 1000 Genomes participants. Arachidonate had 244 eligible candidates and 238 reference matches. GPC had 610 and 596, respectively. Outcome associations did not enter selection. [Canadian GWAS](https://pmc.ncbi.nlm.nih.gov/articles/PMC7614162/)\n")
line("We used a first-order Wald ratio for a single SNP and inverse-variance weighted regression through the origin for multiple SNPs. IVW standard errors allow multiplicative overdispersion, with a lower bound of one on the residual scale. We verified the multi-SNP fits against the MendelianRandomization R package and the Wald p-values against the single SNP's outcome z-statistic. Each beta represents a change per one exposure GWAS unit. Imaging effects are on the respective outcome GWAS scale and AMD effects are log odds. We applied Holm correction across 58 lipid-outcome tests separately for each panel. [MR methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7384151/)\n")
line("Single-exposure MR targets an overall effect under the instrument assumptions. It cannot identify which pathway through correlated lipids produced an association. Selection and estimation in the same Canadian study can inflate apparent marginal strength, and participant overlap with outcomes could not be verified directly. The fundus GWAS uses A2 as the effect allele and FinnGen uses ALT on GRCh38. The OCT match uses GRCh37 position, allele pair and the provisionally verified ALT-effect convention. The OCT file sample count of 38,485 differs from the portal count of 33,129. Estimates use the reported betas and standard errors. [Fundus](https://zenodo.org/records/12779552) / [OCT](https://kp4cd.org/node/1158) / [FinnGen](https://finngen.gitbook.io/documentation/data-description)\n")
line("[Full numerical comparison, including the five-SNP sensitivity analysis](canadian_separate_vs_joint.tsv) / [All separate estimates, intervals and heterogeneity tests](canadian_separate_mr_results.tsv) / [SNP-level strength and harmonisation audit](canadian_separate_mr_snp_audit.tsv)")
close(report)
