# The reference root contains the study inputs; intermediate lookups are written under the scratch path.
param([Parameter(Mandatory)][string]$Reference, [string]$Scratch, [switch]$IncludeGeneRisk)
$ErrorActionPreference = 'Stop'
$r = Join-Path $Reference 'tools/R_setup/R-4.6.2/bin/Rscript.exe'
if (-not $Scratch) { $Scratch = if ($IncludeGeneRisk) { 'work/larger_joint_lipids' } else { 'work/joint_lipids' } }
$modeArgs = @()
if ($IncludeGeneRisk) { $modeArgs += 'generisk' }
$path = [IO.Path]::GetFullPath($Scratch)
New-Item -ItemType Directory -Force -Path $path | Out-Null
& $r --vanilla (Join-Path $PSScriptRoot 'prepare_joint_lipids.R') $Reference $path $PSScriptRoot @modeArgs
if ($LASTEXITCODE -ne 0) { throw 'Joint instrument selection failed' }
$targets = Join-Path $path 'targets.tsv'
Add-Type -Path (Join-Path $PSScriptRoot 'JointLipidMarkers.cs')
foreach ($id in 'C229','C100001869') {
    $src = Join-Path $Reference "data/metabolomics/metsim_yin_2022/$id.tsv.gz"
    [JointLipidMarkers]::Scan($src, $targets, "$path/$id.tsv", "$path/background_$id.tsv")
}
Add-Type -Path (Join-Path $PSScriptRoot 'RetainedRegionScan.cs')
$retina = Join-Path $Reference 'data/retinal/fundus_beyeler_2024/main_gwas_sumstats.tar.gz'
[RetainedRegionScan]::Retina($retina, "$path/retina.tsv", $targets)
& $r --vanilla (Join-Path $PSScriptRoot 'fit_joint_lipids.R') $path $PSScriptRoot @modeArgs
if ($LASTEXITCODE -ne 0) { throw 'Joint lipid analysis failed' }
if ($IncludeGeneRisk) {
    $pc = Join-Path $Reference 'studies/zhu_2024_aortic_stenosis_omics/data/gwas_catalog_selected/GCST90277304/GCST90277304.tsv.gz'
    if ((Get-FileHash $pc -Algorithm MD5).Hash -ne '6b137c857b3cb511c1da0b01c28798da') { throw 'GeneRISK checksum mismatch' }
    [JointLipidMarkers]::ScanGeneRisk($pc,$targets,"$path/background_C229.tsv","$path/GCST90277304.tsv")
    & $r --vanilla (Join-Path $PSScriptRoot 'fit_joint_lipids.R') $path $PSScriptRoot generisk_pc
    if ($LASTEXITCODE -ne 0) { throw 'Analysis with GeneRISK PC effects failed' }
}
