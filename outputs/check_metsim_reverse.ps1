# Prepare the reverse direction using the metabolite-selected instruments and retinal lookups.
param([Parameter(Mandatory)][string]$Reference, [string]$Scratch = 'work/metsim_reverse')
$ErrorActionPreference = 'Stop'
$inputs = Join-Path $Reference 'research/mendelian_randomization/metsim_pilot_v1/outputs'
$scratchPath = [IO.Path]::GetFullPath($Scratch)
New-Item -ItemType Directory -Force -Path $scratchPath | Out-Null
$targets = foreach ($id in 'C100001869','C100008991','C100004328','C229') {
    foreach ($v in (Import-Csv (Join-Path $inputs "03_clumped/$id.independent.tsv") -Delimiter "`t")) {
        [pscustomobject]@{snp=$v.reference_snp;chr=$v.chr;trait=$id;start37=$v.pos_grch37_provisional;end37=$v.pos_grch37_provisional}
    }
}
$windows = Join-Path $scratchPath 'instrument_positions.tsv'
$targets | ConvertTo-Csv -Delimiter "`t" -UseQuotes Never | Set-Content $windows
Add-Type -Path (Join-Path $PSScriptRoot 'RetainedRegionScan.cs')
$retina = Join-Path $Reference 'data/retinal/fundus_beyeler_2024/main_gwas_sumstats.tar.gz'
[RetainedRegionScan]::Retina($retina, (Join-Path $scratchPath 'retinal_associations.tsv'), $windows)
$r = Join-Path $Reference 'tools/R_setup/R-4.6.2/bin/Rscript.exe'
& $r --vanilla (Join-Path $PSScriptRoot 'check_metsim_reverse.R') $Reference $scratchPath $PSScriptRoot
if ($LASTEXITCODE -ne 0) { throw 'Reverse METSIM MR failed' }
