# One-shot setup for a new Windows machine (R + RStudio + conda + git already installed).
#
# From the repository root, in PowerShell:
#   powershell -ExecutionPolicy Bypass -File setup\setup_windows.ps1
#
# What it does:
#   1. creates the conda env "lgbm-acisc" from environment.yml (exact builds of
#      the reference machine; your existing envs are not touched)
#   2. writes .Renviron with RETICULATE_PYTHON pointing at that env
#   3. installs the R packages pinned in renv.lock into a project library (renv)
#   4. runs the arrival check (setup\check_reference.R, about 5 minutes)
# Re-running is safe: finished steps are detected and skipped.

param(
  [string]$EnvName = "lgbm-acisc",
  [switch]$SkipCheck
)
$ErrorActionPreference = "Stop"
$Repo = Split-Path -Parent $PSScriptRoot
Set-Location $Repo
function Step($msg) { Write-Host "`n=== $msg ===" -ForegroundColor Cyan }

# ---------------------------------------------------------------- 1. conda
Step "1/4 Python environment ($EnvName)"
$conda = (Get-Command conda.exe -ErrorAction SilentlyContinue).Source
if (-not $conda) {
  foreach ($c in @("$env:USERPROFILE\anaconda3\Scripts\conda.exe", "$env:USERPROFILE\miniconda3\Scripts\conda.exe",
                   "C:\ProgramData\anaconda3\Scripts\conda.exe", "C:\ProgramData\miniconda3\Scripts\conda.exe",
                   "$env:LOCALAPPDATA\anaconda3\Scripts\conda.exe", "$env:LOCALAPPDATA\miniconda3\Scripts\conda.exe")) {
    if (Test-Path $c) { $conda = $c; break }
  }
}
if (-not $conda) { throw "conda.exe not found. Open 'Anaconda Prompt' and run: where conda   - then re-run with conda on PATH." }
Write-Host "conda: $conda"

function Find-EnvPath {
  $list = & $conda env list --json | ConvertFrom-Json
  $list.envs | Where-Object { (Split-Path $_ -Leaf) -eq $EnvName } | Select-Object -First 1
}
$envPath = Find-EnvPath
if (-not $envPath) {
  # environment.yml carries the reference machine's name and prefix; drop both.
  $tmp = Join-Path $env:TEMP "lgbm-acisc-environment.yml"
  Get-Content environment.yml | Where-Object { $_ -notmatch '^(name|prefix):' } | Set-Content $tmp -Encoding utf8
  & $conda env create -n $EnvName -f $tmp
  if ($LASTEXITCODE -ne 0) {
    throw ("conda env create failed. If the message mentions Terms of Service for the 'defaults' channel, " +
           "accept them yourself (conda tos accept ...) or ask whoever administers this machine, then re-run.")
  }
  $envPath = Find-EnvPath
} else { Write-Host "env exists: $envPath (delete it with 'conda env remove -n $EnvName' to rebuild)" }
$python = Join-Path $envPath "python.exe"
& $python -c "import lightgbm, xgboost, numpy, optuna; print('lightgbm', lightgbm.__version__, '| xgboost', xgboost.__version__, '| numpy', numpy.__version__, '| optuna', optuna.__version__)"
if ($LASTEXITCODE -ne 0) { throw "Python packages do not import in $envPath" }

# ---------------------------------------------------------------- 2. .Renviron
Step "2/4 .Renviron"
$pyFwd = $python -replace '\\', '/'
@(
  "RETICULATE_PYTHON=$pyFwd",
  "LGBPP_CONDAENV=$EnvName"
) | Set-Content (Join-Path $Repo ".Renviron") -Encoding ascii
Write-Host "RETICULATE_PYTHON=$pyFwd"
$env:RETICULATE_PYTHON = $pyFwd

# ---------------------------------------------------------------- 3. R packages
Step "3/4 R packages (renv)"
$rscript = $null
try {
  $rhome = (Get-ItemProperty "HKLM:\SOFTWARE\R-core\R" -ErrorAction Stop).InstallPath
  $rscript = Join-Path $rhome "bin\Rscript.exe"
} catch {
  $cand = Get-ChildItem "C:\Program Files\R" -Directory -ErrorAction SilentlyContinue | Sort-Object Name -Descending | Select-Object -First 1
  if ($cand) { $rscript = Join-Path $cand.FullName "bin\Rscript.exe" }
}
if (-not $rscript -or -not (Test-Path $rscript)) { throw "Rscript.exe not found. Is R installed under C:\Program Files\R ?" }
Write-Host "Rscript: $rscript"
$rver = & $rscript -e "cat(as.character(getRversion()))"
if ($rver -ne "4.5.1") { Write-Warning "R $rver here, reference machine has R 4.5.1. Installing R 4.5.1 gives the closest match." }
if (-not (Test-Path "C:\rtools45") -and -not (Test-Path "C:\rtools44")) {
  Write-Warning "Rtools not found. Only needed if a package has no Windows binary and must be compiled; install Rtools45 if step 3 fails with a compiler error."
}
& $rscript setup\setup.R
if ($LASTEXITCODE -ne 0) { throw "R package setup failed (see messages above)." }

# ---------------------------------------------------------------- 4. arrival check
if ($SkipCheck) { Write-Host "`nSkipped the arrival check."; exit 0 }
Step "4/4 Arrival check (about 5 minutes)"
& $rscript setup\check_reference.R
Write-Host "`nReport: results\r1_check\check_report.txt"
Write-Host "Next: open lightgbmpp-acisc.Rproj in RStudio and use run_r1.R." -ForegroundColor Green
