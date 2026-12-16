# Windows counterpart of setup.sh: build the PhenoQC Python environment from requirements.lock.txt.
# Usage:  powershell -ExecutionPolicy Bypass -File setup.ps1 [-QcEnv D:\path\to\venv]
param([string]$QcEnv = $(if ($env:PHENOQC_ENV) { $env:PHENOQC_ENV } else { Join-Path $HOME ".venvs\phenocycler-qc" }))
$ErrorActionPreference = "Stop"
$AppRoot = $PSScriptRoot

& py -3.12 -c "import sys; assert sys.version_info[:2] == (3, 12)"
if ($LASTEXITCODE) { throw "Python 3.12 is required (py -3.12). Install it from python.org." }
if (-not (Test-Path (Join-Path $QcEnv "Scripts\python.exe"))) { & py -3.12 -m venv $QcEnv }
$Py = Join-Path $QcEnv "Scripts\python.exe"
& $Py -m pip install --upgrade pip
& $Py -m pip install -r (Join-Path $AppRoot "requirements.lock.txt")
if ($LASTEXITCODE) { throw "Package installation failed." }
& $Py -c "import sys, numpy, fastapi, snakemake, tifffile, psutil; print('PhenoQC environment ready:', sys.argv[1])" $QcEnv
