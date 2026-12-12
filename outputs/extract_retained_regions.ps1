# Build regional lookup windows from the SNPs retained by the coronary MR audit.
param(
    [Parameter(Mandatory)][string]$Reference,
    [string]$Audit = 'outputs/01_instrument_audit.tsv',
    [string]$Scratch = 'work/retained_coloc'
)
$ErrorActionPreference = 'Stop'
$referencePath = (Resolve-Path -LiteralPath $Reference).Path
$scratchPath = [IO.Path]::GetFullPath($Scratch)
New-Item -ItemType Directory -Force -Path $scratchPath | Out-Null
$loci = @(Import-Csv -LiteralPath $Audit -Delimiter "`t" | Where-Object status -eq 'retained')
if ($loci.Count -eq 0) { throw 'No retained MR loci' }
$oldAudit = Join-Path $referencePath 'research/retinal_phenotypes_assumption_audit_2026_11_22/outputs/fundus_instrument_outcomes.tsv'
$outcomes = Import-Csv -LiteralPath $oldAudit -Delimiter "`t" | Where-Object source -eq 'CHD'
$windows = foreach ($locus in $loci) {
    $match = @($outcomes | Where-Object snp -eq $locus.snp)
    if ($match.Count -ne 1) { throw "Ambiguous CHD lead coordinate for $($locus.snp)" }
    [pscustomobject]@{
        snp = $locus.snp
        chr = [int]$locus.chr
        lead37 = [int]$locus.pos37
        start37 = [int]$locus.pos37 - 250000
        end37 = [int]$locus.pos37 + 250000
        start38 = [int]$match[0].pos38 - 1000000
        end38 = [int]$match[0].pos38 + 1000000
    }
}
$windowPath = Join-Path $scratchPath 'windows.tsv'
$windows | ConvertTo-Csv -Delimiter "`t" -UseQuotes Never | Set-Content -LiteralPath $windowPath
Add-Type -Path (Join-Path $PSScriptRoot 'RetainedRegionScan.cs')
$chd = Join-Path $referencePath 'data/cardiovascular/finngen_r13/finngen_R13_I9_CHD.gz'
[RetainedRegionScan]::Chd($chd, (Join-Path $scratchPath 'chd38.tsv'), $windowPath)
$retina = Join-Path $referencePath 'data/retinal/fundus_beyeler_2024/main_gwas_sumstats.tar.gz'
[RetainedRegionScan]::Retina($retina, (Join-Path $scratchPath 'retina37.tsv'), $windowPath)
