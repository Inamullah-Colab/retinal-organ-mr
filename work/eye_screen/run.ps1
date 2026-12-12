# The extraction steps depend on the prepared exposure targets and the source-specific GWAS manifests.
param([Parameter(Mandatory)][string]$Reference)
$ErrorActionPreference = 'Stop'
$Reference = (Resolve-Path $Reference).Path
$project = (Resolve-Path (Join-Path $PSScriptRoot '../..')).Path
Push-Location $project
try {
    $rscript = Join-Path $Reference 'tools/R_setup/R-4.6.2/bin/Rscript.exe'
    function Run-R([string]$step) {
        & $rscript --vanilla (Join-Path $PSScriptRoot "$step.R") $Reference
        if ($LASTEXITCODE -ne 0) { throw "R step failed: $step" }
    }
    $rows = (New-Item -ItemType Directory -Force -Path (Join-Path $PSScriptRoot 'rows')).FullName
    $targets = Join-Path $PSScriptRoot 'targets.tsv'
    $assemblies = (Get-ChildItem "$PSHOME/ref/*.dll").FullName
    if (-not ('OutcomeScan' -as [type])) {Add-Type -Path work/retina_panel/OutcomeScan.cs -ReferencedAssemblies $assemblies}
    if (-not ('FadsRegion' -as [type])) {Add-Type -Path work/eye_screen/Region.cs -ReferencedAssemblies $assemblies}
    if (-not ('EyeRegions' -as [type])) {Add-Type -Path work/eye_screen/ExtractMore.cs -ReferencedAssemblies $assemblies}
    Run-R prepare
    [OutcomeScan]::Fundus((Join-Path $Reference 'data/retinal/fundus_beyeler_2024/main_gwas_sumstats.tar.gz'),$targets,$rows)
    $layers = Join-Path $Reference 'data/retinal/oct_zekavat_2024'
    $manifest = Import-Csv (Join-Path $layers 'file_manifest.csv')
    foreach ($layer in $manifest) {
        [OutcomeScan]::Position((Join-Path $layers $layer.file_name),$targets,"$rows/oct_$($layer.trait).tsv",$false)
    }
    $amd = Join-Path $Reference 'studies/han_2023_amd_metabolomics/data/finngen_r13_amd'
    foreach ($name in 'H7_AMD','DRY_AMD','WET_AMD') {
        [OutcomeScan]::Position("$amd/finngen_R13_$name.gz",$targets,"$rows/amd_$name.tsv",$true)
    }
    Run-R screen
    [FadsRegion]::Extract('work/retina_panel/canada/GCST90200358_buildGRCh38.tsv.gz','work/eye_screen/fads_canada.tsv',61790331,1000000)
    $csi = $manifest | Where-Object trait -eq 'CSI'
    [FadsRegion]::Extract((Join-Path $layers $csi.file_name),'work/eye_screen/fads_csi.tsv',61557803,1050000)
    Run-R coloc
    Run-R extra_targets
    [EyeRegions]::Scan((Join-Path $PSScriptRoot 'extra'))
    Run-R extra_analysis
    Run-R verify
} finally {Pop-Location}
