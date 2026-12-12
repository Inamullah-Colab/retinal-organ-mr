# Retinal imaging, circulating lipids and macular disease

**For peer reviewers:** The [reviewer guide](REVIEWERS.md) explains how to reproduce the two-SNP lipid analysis, inspect the joint models and compare the annotated code's outputs with the archived results.

[![Anatomical overview of the retinal, circulating lipid and heart analyses, with cohort comparisons and the exploratory coronary result.](assets/readme/retinal-mr-overview.webp)](assets/readme/retinal-mr-overview.webp)

<p>
  <a href="WORKFLOW.md#data-sources-and-phenotype-identity"><img src="assets/readme/fundus-oct.svg" width="130" height="28" alt="Fundus &amp; OCT"></a>
  <a href="work/retina_panel/fit_panel.R"><img src="assets/readme/lipid-models.svg" width="120" height="28" alt="Lipid models"></a>
  <a href="WORKFLOW.md#instrument-assumptions-and-interpretation"><img src="assets/readme/mr-assumptions.svg" width="150" height="28" alt="MR assumptions"></a>
  <a href="work/eye_screen/screen.R"><img src="assets/readme/disease-outcomes.svg" width="154" height="28" alt="Disease outcomes"></a>
</p>

This thesis project uses summary-level Mendelian randomization (MR) to ask whether genetically predicted retinal traits are associated with circulating lipids, age-related macular degeneration (AMD) or coronary disease, and whether lipid instruments are associated with retinal imaging traits. The retinal phenotypes include vessel measurements from fundus images and individual layers measured by optical coherence tomography (OCT).

Start with the [study workflow](WORKFLOW.md) for the datasets, allele conventions, analysis order, software, input requirements and replication criteria. All paths below start in `retinal-organ-mr/`.

## Analysis workflows

| Analysis | Main entry points | What the code estimates or checks |
|---|---|---|
| Summary MR | [Pilot](outputs/run_pilot.R) · [Screen](work/eye_screen/screen.R) | Single-SNP and multi-SNP estimates, heterogeneity, strength and multiplicity across specified families |
| Regional colocalization | [Retained loci](outputs/extract_retained_regions.ps1) · [Proxy-LD SuSiE](outputs/run_proxy_susie.R) · [FADS follow-up](work/eye_screen/coloc.R) | Shared and distinct regional signals, with study and LD provenance |
| Linked-participant RetiSEM | [Linkage preflight](outputs/run_pilot.R) | A verified shared cohort is required. Historical row-order IDs cannot establish linkage. This study reports a preflight only. |
| Summary-only RetiSEM-style analysis | [Summary preflight](outputs/run_pilot.R) | Assesses identification of the specified pathway from summary statistics. The study panel had insufficient retinal anchors for a path fit. |
| Separate and joint lipid MR | [Finnish joint model](outputs/fit_joint_lipids.R) · [Canadian joint model](work/retina_panel/fit_panel.R) · [Canadian separate models](work/retina_panel/fit_separate.R) | Marginal and conditional strength for arachidonate and arachidonoyl-GPC across fundus, OCT and AMD |
| Cross-cohort checks and figures | [LIFE OCT](work/cohort_heatmap/life_checks.R) · [Comparison table](work/cohort_heatmap/tables.py) · [Named-lipid replay](work/paper/named.py) | Compares matching traits and MR directions and records which side of the comparison changes |

For a small reproducibility check, follow **Replay the named-lipid analysis** in the workflow. It uses five summary-level input tables from the manuscript's electronic supplement. The upstream analyses also require the original study releases, aligned variant caches and LD resources described there.

This folder distributes study code and documentation. The manuscript and its electronic supplement are distributed separately.
