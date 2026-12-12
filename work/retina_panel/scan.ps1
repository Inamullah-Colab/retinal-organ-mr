# Choose the GWAS reader from the outcome group so coordinates are interpreted in the intended source build.
param([Parameter(Mandatory)][string]$Reference,[Parameter(Mandatory)][ValidateSet('fundus','layers','amd')][string]$Group,
      [string]$TargetFile='work/larger_joint_lipids/targets.tsv',[string]$Rows='rows')
$ErrorActionPreference = 'Stop'
Add-Type -Path (Join-Path $PSScriptRoot 'OutcomeScan.cs') -ReferencedAssemblies (Get-ChildItem "$PSHOME/ref/*.dll").FullName
$targets = (Resolve-Path $TargetFile).Path
$dest = (New-Item -ItemType Directory -Path (Join-Path $PSScriptRoot $Rows) -Force).FullName
if ($Group -eq 'fundus') {
    [OutcomeScan]::Fundus((Join-Path $Reference 'data/retinal/fundus_beyeler_2024/main_gwas_sumstats.tar.gz'),$targets,$dest)
} elseif ($Group -eq 'layers') {
    $dir = Join-Path $Reference 'data/retinal/oct_zekavat_2024'
    foreach ($trait in (Import-Csv "$dir/file_manifest.csv")) {
        [OutcomeScan]::Position((Join-Path $dir $trait.file_name),$targets,"$dest/oct_$($trait.trait).tsv",$false)
    }
} else {
    $dir = Join-Path $Reference 'studies/han_2023_amd_metabolomics/data/finngen_r13_amd'
    foreach ($endpoint in 'H7_AMD','DRY_AMD','WET_AMD') {
        [OutcomeScan]::Position("$dir/finngen_R13_$endpoint.gz",$targets,"$dest/amd_$endpoint.tsv",$true)
    }
}
