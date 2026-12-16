# Windows counterpart of start.command: serve PhenoQC (loopback only unless -PublicName is given).
# Usage:  powershell -ExecutionPolicy Bypass -File start.ps1 [-Root D:\data[,E:\more]] [-Runs D:\phenoqc-runs] [-Port 8765]
#         [-PublicName qc.example.org -Users D:\phenoqc-users.json]   # internal access with login
# Cell SNR needs PHENOQC_PIPEX_PYTHON (python.exe of the PIPEX conda env) and PHENOQC_STARDIST_MODEL
# unless they are at the defaults: ~\miniforge3\envs\pipex\python.exe and
# ~\.keras\models\StarDist2D\2D_versatile_fluo\2D_versatile_fluo_extracted.
param(
    [string[]]$Root = @(Split-Path $PSScriptRoot -Parent),
    [string]$Runs = (Join-Path $PSScriptRoot "runs"),
    [int]$Port = 8765,
    [string]$PublicName = "",
    [string]$Users = "",
    [string]$QcEnv = $(if ($env:PHENOQC_ENV) { $env:PHENOQC_ENV } else { Join-Path $HOME ".venvs\phenocycler-qc" })
)
$ErrorActionPreference = "Stop"
$Py = Join-Path $QcEnv "Scripts\python.exe"
if (-not (Test-Path $Py)) { throw "QC environment not found at $QcEnv. Run setup.ps1 first." }
& $Py -c "import numpy, fastapi, snakemake, tifffile" 2>$null
if ($LASTEXITCODE) { throw "QC environment is incomplete. Run setup.ps1 to repair it." }

$env:PYTHONPATH = (Join-Path $PSScriptRoot "src") + $(if ($env:PYTHONPATH) { ";" + $env:PYTHONPATH } else { "" })
$env:MPLCONFIGDIR = Join-Path $env:TEMP "phenocycler-qc-mpl"
$env:OPENBLAS_NUM_THREADS = "2"
$Url = if ($PublicName) { "http://${PublicName}:$Port" } else { "http://127.0.0.1:$Port" }
Write-Host "PhenoQC: $Url  (input roots: $($Root -join ', '), runs: $Runs). Ctrl+C stops the website."
$Extra = @()
foreach ($r in $Root) { $Extra += @("--root", $r) }
if ($PublicName) { $Extra += @("--public-name", $PublicName) }
if ($Users) { $Extra += @("--users", $Users) }
& $Py -m phenocycler_qc.cli serve --port $Port --runs $Runs @Extra
