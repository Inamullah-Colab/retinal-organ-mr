# Verification tools

These additions leave the original MR, harmonization and colocalization routines unchanged. Run the commands from the repository root on a local copy. Keep input data, manifests and generated results outside version control. The utilities never download study data.

## Recheck adjustment and selection

Use Python 3.10 or later with the electronic tables supplied separately. The second argument is optional.

```powershell
python verification/check_families.py D:/review/Supplementary_CSV --cardiovascular D:/review/Cardiovascular_CSV/All_799_instruments.csv
```

The program checks complete fitted families in E05–E08, E11 and E13. It verifies the union in E24 against the forward and retinal-to-AMD selections. Missing reverse estimates for the two AMD subtypes are checked separately. A paired P value uses the larger nominal P for concordant estimates and one for discordance. Replacing one cohort leaves the other GWAS in common. Shared samples and imperfectly matched measurements limit the interpretation of agreement.

The optional lookup check adjusts both cardiovascular endpoints together and counts unique variants separately from tests. The AMD columns in the lookup file are for ocular context. The MR adjustment is a different calculation. The historical Benjamini–Hochberg family crossed 17 retinal traits with major coronary events, operated calcific aortic stenosis and overall AMD. The 34 cardiovascular models are a subset of those 51 models. Retinal-to-AMD estimates use a separate 78-test Holm family. Do not recompute adjusted values from selected display rows.

A passing check establishes arithmetic agreement for the data provided. It cannot establish instrument validity. In a joint analysis, large marginal F-statistics can coexist with weak prediction conditional on the other exposure.

## Compare the FADS extractions

Use PowerShell 7, the reference layout in [WORKFLOW.md](../WORKFLOW.md), the original GRCh38 Canadian arachidonate file and a new output path. The optional `-ArchivedOct` argument checks byte equality to the supplied wider extract. The source paths must be accessible to the current user.

```powershell
pwsh -NoProfile -File verification/replay_fads.ps1 -Reference D:/reference -CanadianGwas D:/data/GCST90200358_buildGRCh38.tsv.gz -Destination D:/review/fads-run1 -ArchivedOct D:/archive/fads_csi.tsv
```

The script calls the existing C# reader and R model twice in distinct directories. The Canadian interval is held fixed on GRCh38 at 61,790,331 ± 1,000,000 bp. The GRCh37 OCT intervals on chromosome 11 are inclusive.

| Extraction | Start | End | Flank |
|---|---:|---:|---:|
| Released workflow | 60,507,803 | 62,607,803 | 1,050,000 bp |
| Wider archival reconstruction | 60,357,803 | 62,757,803 | 1,200,000 bp |

Compare raw membership separately from the aligned variant file, posterior estimates and multi-signal status. Each output has a row count and SHA-256 digest in `comparison.csv`. The model evaluates flanks of 250 kb, 500 kb and 1 Mb in GRCh38 following alignment. The primary analysis uses individual variants within 500 kb. A 2-kb plotting interval is only a display unit. Run with matching software and reference files because byte comparison is sensitive to serialization. Failure to form a credible set prevents a signal-pair comparison.

Before running the complete eye screen, stage the Canadian separate-model results, separate-model SNP audit and joint results table. The final verification in `work/eye_screen/verify.R` reads all three through the workflow. The retinal panel report also reads `outputs/01_larger_joint_lipid_mvmr.tsv` from the expanded Finnish panel.

## Validate linkage metadata before any ID checks

For a future approved manifest, use the guarded launcher below. The historical entry point can accept missing text because base R can evaluate `nzchar(NA_character_)` as true. The wrapper checks all required columns and prevents missing values from reaching the ID check. Use a new output directory. The test command requires only base R and uses fictional IDs.

```powershell
Rscript --vanilla verification/test_preflight.R
Rscript --vanilla verification/linked_preflight.R D:/reference D:/private/review1 D:/private/manifest.tsv
```

Run the second command only with authorized, genuinely linked records. An ID match is a review step. The program cannot validate the authenticity of permissions, infer linkage from row order or establish a causal pathway. It fits no participant-level model.

