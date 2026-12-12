# From retinal GWAS inputs to cross-cohort MR

Run commands from the `retinal-organ-mr/` directory. There are two reproducibility routes. The named-lipid replay takes five archived summary tables and verifies the published-analysis calculations. The upstream route begins with study GWAS, selected variant panels and a read-only reference workspace. The code retains the original relative directory layout so scripts can call one another.

## Data sources and phenotype identity

S1 in the table refers to the data-provenance section of the accompanying manuscript supplement.

| Source and design | Material actually used | Key identification and access |
|---|---|---|
| UK Biobank fundus, Ortín Vela / Beyeler | Archive `main_gwas_sumstats.tar.gz`. Seventeen vascular measurements, including the ratio of median arterial and venous diameters. The central retinal arteriolar-to-venular equivalent ratio is a different trait. The source processed images from nearly 72,000 people. | Use A2 and A2 frequency. Coordinates treated as GRCh37 with harmonization checks. [Source archive](https://zenodo.org/records/12779552) |
| UK Biobank OCT, Zekavat | Nine standardized files for RNFL, GCL, IPL, GCC, INL, OPL plus ONL, photoreceptor segments, RPE and CSI. The source-file list with its portal URLs is in S1. | Position/ALT effect treated as GRCh37/provisional, checked against alleles and frequencies. File N = 38,485 versus portal N = 33,129 remains unresolved. [OCT source](https://kp4cd.org/node/1158) |
| LIFE-Adult, Leipzig | LIFE-only effects and SEs from Zekavat Supplementary Table 9, selected UK-discovery variants in eight OCT measures. Replication sample 6,313. The local table `work/cohort_heatmap/life.tsv` retains author-reported and aligned effects. | Independent imaging exposure estimates. No fundus or CSI. Selecting only published lead variants makes these data unsuitable as an unbiased OCT outcome lookup for the lipid instruments. [Workbook source](https://www.medrxiv.org/content/10.1101/2023.05.16.23290063v1.supplementary-material) |
| UK Biobank plasma NMR, Qiang | 313 assay/ratio GWAS from up to 254,825 people. All entered the relevant original screens. The retinal heatmap retains 237 lipid-related measures. S1 includes all source filenames, download URLs and publisher MD5s. | Composition percentages, concentrations and between-analyte ratios have separate names and denominators. UKB imaging and lipid participants may overlap. [Data collection](https://doi.org/10.6084/m9.figshare.28827143.v1) · [Study](https://doi.org/10.1038/s41467-025-62126-w) |
| Canadian Longitudinal Study on Aging, Chen | Up to 8,299 participants. Exact arachidonate, GCST90200358 (MD5 fe2b0987244d4b5bb90c94f1832c0a25), and 1-stearoyl-2-arachidonoyl-GPC, GCST90200685 (MD5 532ce6f649d942cd841aca9d5b0a487c). GRCh38. Both source files passed MD5. | [Arachidonate file](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90200001-GCST90201000/GCST90200358/GCST90200358_buildGRCh38.tsv.gz) · [GPC file](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90200001-GCST90201000/GCST90200685/GCST90200685_buildGRCh38.tsv.gz) |
| Finnish METSIM, Yin | Four convenience-selected LC-MS/MS traits from 1,391. Arachidonate C229 (N = 6,136), arachidonoyl-GPC C100001869 (6,130), 1-palmitoyl-2-docosahexaenoyl-GPE C100008991 (6,107), and sphingomyelin (d18:1/14:0, d16:1/16:0) C100004328 (6,136). The latter two carry source annotation asterisks. | Men only. GRCh38, ALT effect, MAF field. Finnish overlap with FinnGen is unquantified. [Phenotype catalog](https://pheweb.org/metsim-metab/phenotypes) · [Study](https://doi.org/10.1038/s41467-022-29143-5) |
| Finnish GeneRISK, Ottensmann | One of 179 species, PC(18:0_20:4), GCST90277304, from 7,174 people. The assay does not establish sn-position identical to the CLSA/METSIM GPC annotation. | GRCh38. Retain its own molecular identity when checking replication. [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90277304) |
| Cadby lipidomics | Two GWAS from a discovery/validation meta-analysis of 6,057 people (Busselton, ADNI and AIBL). GCST90024949, alkenylphosphatidylcholine (P-18:0/22:5), and GCST90025147, TG(48:3) [NL-18:2]. | GRCh37. The files omit EAF and round associations. The neutral-loss annotation does not uniquely identify all fatty-acid chains. [Study](https://doi.org/10.1038/s41467-022-30875-7) |
| FinnGen R13 | Full public GRCh38 ALT-effect disease GWAS. Overall H7_AMD, DRY_AMD, WET_AMD, and separately I9_CHD major coronary event (90,714 cases and 409,472 controls). S1 includes the original AMD file checksums. | Overlapping Finnish AMD endpoints cannot be treated as independent replications. The official R13 manifest gives 13,947/458,803 cases/controls for overall AMD, 9,533/333,701 for dry and 7,529/335,608 for wet. [R13 overall AMD](https://r13.risteys.finngen.fi/endpoints/H7_AMD) · [Dry](https://r13.risteys.finngen.fi/endpoints/DRY_AMD) · [Wet](https://r13.risteys.finngen.fi/endpoints/WET_AMD) · [CHD](https://r13.risteys.finngen.fi/endpoints/I9_CHD) |
| LD, lift and external coverage | Cached 1000 Genomes EUR PLINK reference (503 people) for main clumping and locus checks. CHD multiple-signal sensitivity used separate GBR/CEU (190) and FIN (99) proxies. Lee consortium supplement was searched for signed choroidal OCT effects. | Study-matched signed LD and a population-matched phenotype are separate requirements. The Lee workbook supplies no signed effects for the four focal SNPs. [1000 Genomes](https://doi.org/10.1038/nature15393) · [Lee supplement](https://www.medrxiv.org/content/10.64898/2026.05.26.26354075v2.supplementary-material) |

## Replay the named-lipid analysis

Unpack `supplementary_data.zip` supplied with the combined manuscript PDF or LaTeX project. Use the following five files from `Supplementary_material/S7/replay/`. Copy them into an analysis copy of this repository folder, retaining their relative paths.

| Source and destination relative path | Contents |
|---|---|
| `outputs/retinal_cohort_heatmap_tests.tsv` | Original cohort-specific MR estimates and multiplicity adjustments |
| `outputs/retinal_cohort_replication.tsv` | Exact paired contrasts and cohort identities |
| `work/paper/snapshot/eye.tsv` | Retinal effects and alleles for the two diameter-ratio instruments |
| `work/paper/snapshot/targets.tsv` | Matched alleles and effects for the 19 lipid outcomes |
| `work/paper/snapshot/lipid.tsv` | Outcome associations used to recompute the individual SNP and pooled estimates |

Run with Python 3 and ReportLab installed.

```sh
python work/paper/named.py
python work/paper/agreement.py
```

The first script aligns the SNP effects, recalculates the 19 two-instrument IVW estimates and nominal p-values, and checks them against the archived screen. It writes `outputs/named_ratio_lipids.tsv`, a vector figure, the interactive heatmap and an SNP audit. The second produces `outputs/named_cohort_agreement.pdf`. A missing external match means that the comparison was unavailable. The comparisons require matching retinal feature, assay, denominator and MR direction.

## Upstream analysis order

1. **Prepare a reference root.** Stage the study releases and release-specific file manifests from the source table. The pilot expects the derived caches under `research/retinal_phenotypes_assumption_audit_2026_11_22/outputs` and `research/all_retina_followup_2026_11_22/outputs`. The Qiang screen additionally uses `research/qiang_313_retina_cvd_2026_11_22/outputs`. Retain the clumped panels, PLINK reference genotypes, liftOver chains and allele-frequency columns used by the corresponding scripts. Source GWAS alone do not recreate those intermediate inputs. The manuscript supplement S1 and S7 identify inputs by release and describe the cached workspace.
2. **Run the four pilot tracks.** Define the external reference root in PowerShell. Supply a local writable output directory. The archived environment used R 4.6.2, PowerShell and a .NET compiler for the extraction helpers. R dependencies across analyses include `data.table`, `coloc`, `susieR`, `MendelianRandomization`, `GenomicRanges` and `rtracklayer`. The reference also supplies PLINK and chain files. See [pilot implementation](outputs/run_pilot.R).

```powershell
$ref = 'D:/research/retina-reference'  # substitute your staged reference root
$r = Join-Path $ref 'tools/R_setup/R-4.6.2/bin/Rscript.exe'
foreach ($track in 'mr', 'coloc', 'linked', 'summary') {
    & $r --vanilla outputs/run_pilot.R $track $ref outputs
    if ($LASTEXITCODE -ne 0) { throw "Failed track $track" }
}
```

3. **Follow up the retained coronary loci.** Run `./outputs/extract_retained_regions.ps1 -Reference $ref`, followed by `& $r --vanilla outputs/run_pilot.R retained_coloc $ref outputs work/retained_coloc`. With the LD input panels prepared, run `& $r --vanilla outputs/run_proxy_susie.R $ref work/retained_coloc outputs`. Record the ancestry panel, build, signed LD order and allele orientation. Separate proxy-panel sensitivity from confirmation using official FinnGen fine-mapping and study-matched UK Biobank LD.
4. **Fit the molecular models.** The [Finnish forward](outputs/check_metsim.ps1), [reverse](outputs/check_metsim_reverse.ps1) and [joint](outputs/run_joint_lipids.ps1) runners prepare and fit the METSIM contrasts. For the Canadian analyses, stage the two exact GCST files, variant extraction targets, background covariance panel and retinal outcome rows before running [variant selection](work/retina_panel/select_canadian.R), [outcome extraction](work/retina_panel/scan.ps1), [joint MR](work/retina_panel/fit_panel.R) and [separate MR](work/retina_panel/fit_separate.R). Check marginal strength in univariable models and conditional strength for each exposure in the joint model.
5. **Run the broad screen.** After staging the exposure panels and Canadian lookup files expected by [the preparation script](work/eye_screen/prepare.R), run `./work/eye_screen/run.ps1 -Reference $ref`. This runs variant extraction, the bidirectional screen, regional follow-up and verification. The original forward family contains 322 exposures × 29 outcomes. Apply Holm correction within the original analysis families. A filtered heatmap is a display subset. Recomputing the correction using only its cells changes the testing question.
6. **Test cross-cohort agreement.** Stage the author-reported UK Biobank and LIFE OCT effects from Zekavat Supplementary Table 9. The [LIFE check](work/cohort_heatmap/life_checks.R) realigns alleles and refits the UK panel on the matching variants. The [table builder](work/cohort_heatmap/tables.py) pairs results by phenotype, assay, direction and cohort. Distinguish sign agreement, agreement at nominal significance, and adjusted evidence in both analyses. A pair that reuses a lipid or outcome GWAS supplies only partial independence.

## Instrument assumptions and interpretation

| MR assumption | What to check in these analyses | Scientific limit |
|---|---|---|
| Relevance | Exposure-selected genome-wide associations, per-SNP marginal F, conditional F for each jointly modelled lipid, and the number of retained SNPs | Lipids can have strong marginal instruments but nearly proportional SNP effects and weak conditional strength. |
| Independence from confounders | Ancestry and population structure, selection, possible exposure–outcome overlap and LD panel suitability | Summary associations alone cannot demonstrate independence. Overlap can be uncertain for UK Biobank and Finnish sources. |
| Exclusion restriction | Inspect single-SNP estimates, cross-lipid associations, heterogeneity, leave-one-out results and regional signal structure where available | Pleiotropy can affect multiple SNPs in the same direction. With few variants the diagnostics have limited power. Colocalization can support a shared signal while leaving the biological pathway unresolved. |

Use retinal A2 as the effect allele for the Beyeler archive. Match build, alleles and frequency before interpreting signs. METSIM reports minor-allele frequency. The broad screen uses first-order one-SNP inference, whereas the coronary pilot uses a delta-method SE for its one-SNP sensitivity estimates. Read the method field when comparing p-values.

The linked-data track requires genuine participant linkage. Row-order assignments between APTOS and NHANES cannot supply it. The summary-only track includes identification and quality checks. Treat optional cis-eQTLs as gene- and tissue-specific molecular follow-up requiring signed regional data and suitable LD. Neither the proposed expression analyses nor the unestimated participant pathways supply a mediation result here.
