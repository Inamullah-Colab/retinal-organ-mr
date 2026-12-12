# Use the pilot instrument audit to request the corresponding Finnish metabolite rows.
param([Parameter(Mandatory)][string]$Reference, [string]$Scratch = 'work/metsim')
$ErrorActionPreference = 'Stop'
$data = Join-Path $Reference 'data/metabolomics/metsim_yin_2022'
$scratchPath = [IO.Path]::GetFullPath($Scratch)
New-Item -ItemType Directory -Force -Path $scratchPath | Out-Null
$snps = @(Import-Csv (Join-Path $PSScriptRoot '01_instrument_audit.tsv') -Delimiter "`t")
$positions = Import-Csv (Join-Path $Reference 'research/retinal_phenotypes_assumption_audit_2026_11_22/outputs/fundus_instrument_outcomes.tsv') -Delimiter "`t"
$targets = foreach ($snp in $snps) {
    $at = @($positions | Where-Object { $_.source -eq 'CHD' -and $_.snp -eq $snp.snp })
    if ($at.Count -ne 1 -or $at[0].pos37 -ne $snp.pos37 -or $at[0].chr -ne $snp.chr) {
        throw "Unverified coordinates for $($snp.snp)"
    }
    [pscustomobject]@{snp=$snp.snp; chr=$snp.chr; start38=$at[0].pos38; end38=$at[0].pos38}
}
$windows = Join-Path $scratchPath 'targets.tsv'
$targets | ConvertTo-Csv -Delimiter "`t" -UseQuotes Never | Set-Content $windows
Add-Type -Path (Join-Path $PSScriptRoot 'RetainedRegionScan.cs')
foreach ($id in 'C100001869','C100008991','C100004328','C229') {
    $source = Join-Path $data "$id.tsv.gz"
    if ((Get-FileHash -LiteralPath $source).Hash -ne (Get-Content "$source.sha256" -Raw).Trim()) {
        throw "Local SHA-256 mismatch for $id"
    }
    [RetainedRegionScan]::Metsim($source, (Join-Path $scratchPath "$id.tsv"), $windows)
}
$r = Join-Path $Reference 'tools/R_setup/R-4.6.2/bin/Rscript.exe'
& $r --vanilla (Join-Path $PSScriptRoot 'check_metsim.R') $scratchPath $PSScriptRoot $data
if ($LASTEXITCODE -ne 0) { throw 'METSIM MR failed' }
