# Guide for peer reviewers

This repository accompanies the cross-cohort Mendelian randomization (MR) study of retinal imaging, circulating lipids and disease. The [study workflow](WORKFLOW.md) identifies each GWAS release, its effect-allele convention and the inputs required for an upstream analysis. The [anatomical overview](assets/readme/retinal-mr-overview.webp) shows which part of each comparison changes across cohorts.

## Verification tools

The [verification guide](verification/README.md) covers testing families, the two FADS extraction windows and the guarded launcher for any future linkage review. Each check runs locally. Use the guarded launcher for participant manifests because the historical text check can accept missing metadata. The archived summary analysis is unchanged.

## Start with the two-SNP replay

This is the smallest check that reconstructs a reported result from SNP-level inputs. Obtain the five aggregate input tables from the manuscript's separately supplied electronic supplement, under `Supplementary_material/S7/replay/`. Copy them into a working copy of this repository using the relative paths in the [replay instructions](WORKFLOW.md#replay-the-named-lipid-analysis). The code repository contains the analysis scripts and figure template. The five input tables are supplied with the review materials.

With Python 3 and ReportLab installed, run these commands from the repository root.

```sh
python work/paper/named.py
python work/paper/agreement.py
```

Compare `outputs/named_ratio_lipids.tsv` with the 19-row table in supplement S2, and `work/paper/ratio_snp_audit.tsv` with its 38-row SNP audit. Each lipid has two aligned outcome effects, one per retinal instrument. The [replay script](work/paper/named.py) checks the recomputed coefficient and nominal p-value for every lipid. It also checks that an exact external comparison was unavailable for these 19 measurements. The agreement figure uses cohort pairs from the wider analysis.

## Inspect a specific analysis

| Review question | Entry point | What to inspect |
|---|---|---|
| Does allele harmonization preserve direction? | [Source readers and allele alignment](work/retina_panel/allele_matching.R) | Fundus effects are coded on A2. Look at how reversed alleles change the beta and effect-allele frequency, and how ambiguous lookups are handled. |
| Can the two lipids be distinguished? | [Joint model](work/retina_panel/fit_panel.R) and [separate models](work/retina_panel/fit_separate.R) | Match the outcome, instrument panel and exposure. Compare marginal F with the conditional F for each lipid, and inspect sensitivity to cross-exposure covariance. |
| What changed in the external OCT check? | [LIFE GCL and dry-AMD model](work/independent_oct/fit.R) | Compare UK and LIFE exposure estimates on the same retained variants. The FinnGen outcome is shared. The leave-one-out table gives each variant's influence. |
| How was shared regional signal assessed? | [Single-signal coronary pilot](outputs/run_pilot.R), [proxy-LD sensitivity](outputs/run_proxy_susie.R) and [FADS analysis](work/eye_screen/coloc.R) | Read the LD panel, allele order, coverage, convergence and credible-set status alongside each posterior. |
| Were participant pathways estimated? | [Pilot and preflight code](outputs/run_pilot.R) | The linked track reports a linkage status. The summary track reports whether the specified instrument and rank conditions permit estimation. |

## Checks on the reviewer copy

The release check compared the annotated scripts against the archived analysis source. The only script edits were 71 added comment lines across 52 R, Python, PowerShell and C# files. Parsed R expressions and Python syntax trees also matched. The HTML template and five illustration/navigation assets were preserved.

Using the archived inputs in a temporary working directory, the following reruns reproduced the headers and every cell of 17 tab-separated tables. These checks start from the study's staged inputs. Repeating the original GWAS or regenerating all exposure clumps would require the upstream resources listed in the workflow.

| Rerun | Tables compared | Contents |
|---|---:|---|
| Named-lipid replay | 2 | All 19 lipid estimates and the 38 SNP-level records |
| Four pilot tracks | 7 | Coronary estimates and instrument audit, regional posterior and QC, linkage status, summary-model status and QC |
| LIFE GCL and dry AMD | 3 | Four cohort/panel estimates, 26 SNP audit rows, and 17 leave-one-out estimates |
| Separate and joint lipid models | 5 | Joint results and their SNP audit, separate-model results and their SNP audit, and 58 Canadian exposure–outcome comparisons |

For the broad screen, retain the original testing families when examining adjusted p-values. For cross-cohort comparisons, record which imaging, molecular or disease GWAS was reused. [Instrument assumptions and interpretation](WORKFLOW.md#instrument-assumptions-and-interpretation)

