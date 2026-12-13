# Compare two raw OCT extraction windows while holding the lipid data, allele
# matching, reference LD, priors and estimation code fixed. PowerShell 7.
# This entry point never writes into the analytical work directories.
[CmdletBinding()]
param(
    [Parameter(Mandatory)] [string] $Reference,
    [Parameter(Mandatory)] [string] $CanadianGwas,
    [Parameter(Mandatory)] [string] $Destination,
    [string] $ArchivedOct
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$project = Split-Path -Parent $PSScriptRoot
$Reference = (Resolve-Path -LiteralPath $Reference).Path
$CanadianGwas = (Resolve-Path -LiteralPath $CanadianGwas).Path
if ($ArchivedOct) { $ArchivedOct = (Resolve-Path -LiteralPath $ArchivedOct).Path }
$octDirectory = Join-Path $Reference 'data/retinal/oct_zekavat_2024'
$manifest = Import-Csv -LiteralPath (Join-Path $octDirectory 'file_manifest.csv')
$entries = @($manifest | Where-Object { $_.trait -eq 'CSI' })
if ($entries.Count -ne 1) { throw 'Expected exactly one CSI file in the OCT manifest.' }
$oct = Join-Path $octDirectory $entries[0].file_name
$rscript = Join-Path $Reference 'tools/R_setup/R-4.6.2/bin/Rscript.exe'
$reader = Join-Path $project 'work/eye_screen/Region.cs'
$model = Join-Path $project 'work/eye_screen/coloc.R'
$dosages = Join-Path $project 'outputs/read_effect_dosages.R'
foreach ($source in @($oct,$rscript,$reader,$model,$dosages,$CanadianGwas)) {
    if (-not (Test-Path -LiteralPath $source -PathType Leaf)) { throw "Missing input $source" }
}
# Compile in a fresh process to avoid accidentally reusing a different assembly.
if ('FadsRegion' -as [type]) { throw 'Start a fresh pwsh process for this run.' }
Add-Type -Path $reader -ReferencedAssemblies (Get-ChildItem "$PSHOME/ref/*.dll").FullName
if (Test-Path -LiteralPath $Destination) { throw 'Choose a new destination.' }
$root = (New-Item -ItemType Directory -Path $Destination).FullName
$widths = [ordered]@{ released = 1050000; wider = 1200000 }
$records = foreach ($label in $widths.Keys) {
    $run = Join-Path $root $label
    $work = (New-Item -ItemType Directory -Path (Join-Path $run 'work/eye_screen')).FullName
    $out = (New-Item -ItemType Directory -Path (Join-Path $run 'outputs')).FullName
    Copy-Item -LiteralPath $dosages -Destination $out
    $lipidSlice = Join-Path $work 'fads_canada.tsv'
    $octSlice = Join-Path $work 'fads_csi.tsv'
    # Coordinates differ by genome assembly. The C# reader includes both ends.
    [FadsRegion]::Extract($CanadianGwas,$lipidSlice,61790331,1000000) # GRCh38
    [FadsRegion]::Extract($oct,$octSlice,61557803,$widths[$label]) # GRCh37
    foreach ($slice in @($lipidSlice,$octSlice)) {
        if (@(Get-Content -LiteralPath $slice -TotalCount 2).Count -lt 2) { throw "Empty slice $slice" }
    }
    Push-Location -LiteralPath $run
    try {
        & $rscript --vanilla $model $Reference *> (Join-Path $run 'model.log')
        if ($LASTEXITCODE -ne 0) { throw "Regional model failed. Inspect $label/model.log." }
    } finally { Pop-Location }
    foreach ($file in @($lipidSlice,$octSlice,(Join-Path $work 'coloc_harmonized.tsv'),
                       (Join-Path $out 'fads_csi_colocalization.tsv'),
                       (Join-Path $out 'fads_csi_susie_status.tsv'))) {
        $rows = ([IO.File]::ReadLines($file) | Measure-Object).Count - 1
        if ($rows -le 0) { throw "No rows in $file" }
        [pscustomobject]@{run=$label; file=[IO.Path]::GetFileName($file); rows=$rows
                         sha256=(Get-FileHash -LiteralPath $file -Algorithm SHA256).Hash}
    }
}
$records | Export-Csv -LiteralPath (Join-Path $root 'comparison.csv')
$records | Format-Table run,file,rows
foreach ($group in ($records | Group-Object file)) {
    # Raw OCT membership may differ. Any change downstream needs review.
    if ($group.Name -ne 'fads_csi.tsv' -and $group.Group[0].sha256 -ne $group.Group[1].sha256) {
        throw "Downstream mismatch in $($group.Name). Inspect both versions."
    }
}
if ($ArchivedOct) {
    $wide = Join-Path $root 'wider/work/eye_screen/fads_csi.tsv'
    if ((Get-FileHash -LiteralPath $wide).Hash -ne (Get-FileHash -LiteralPath $ArchivedOct).Hash) {
        throw 'The wider OCT slice differs from the supplied archive.'
    }
}
Write-Output 'Matching aligned data, single-signal results and multi-signal status. Review raw counts and credible sets separately.'

