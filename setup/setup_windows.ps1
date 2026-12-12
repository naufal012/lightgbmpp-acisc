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
  [string]$RHome = "",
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
  # conda < 23.10 defaults to the classic solver, which can search for conflicts
  # for half an hour; libmamba ships with it and fails fast with a reason.
  if (-not $env:CONDA_SOLVER) { $env:CONDA_SOLVER = "libmamba" }
  & $conda env create -n $EnvName -f $tmp
  if ($LASTEXITCODE -ne 0) {
    # Older conda reports no Windows version, so qtbase (needs __win >= 10.0.17763)
    # is uninstallable. Qt only serves matplotlib's plot windows, which the code
    # never uses: retry without the GUI packages; the computing stack is unchanged.
    Write-Warning "conda env create failed; retrying without the Qt/matplotlib GUI packages."
    Get-Content $tmp | Where-Object { $_ -notmatch '^\s+- (matplotlib|pyqt|pyqt6-sip|qt[a-z]*)=' } | Set-Content "$tmp.noqt" -Encoding utf8
    & $conda env create -n $EnvName -f "$tmp.noqt"
  }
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
# Every R the machine knows about: system and per-user registry (a non-admin
# install registers under HKCU), plus the usual folders. R 4.5.1 wins if present
# (the reference version), else the newest. Override with -RHome.
$rscript = $null
if ($RHome) { $rscript = Join-Path $RHome "bin\Rscript.exe" } else {
  $homes = @()
  foreach ($hive in "HKLM:\SOFTWARE\R-core\R", "HKCU:\SOFTWARE\R-core\R") {
    Get-ChildItem $hive -ErrorAction SilentlyContinue | ForEach-Object {
      $p = (Get-ItemProperty $_.PSPath -ErrorAction SilentlyContinue).InstallPath; if ($p) { $homes += $p } }
  }
  foreach ($dir in "C:\Program Files\R", "$env:LOCALAPPDATA\Programs\R", "$env:USERPROFILE\Documents\R") {
    Get-ChildItem $dir -Directory -Filter "R-*" -ErrorAction SilentlyContinue | ForEach-Object { $homes += $_.FullName }
  }
  $homes = $homes | Where-Object { Test-Path (Join-Path $_ "bin\Rscript.exe") } | Select-Object -Unique
  $pick = $homes | Where-Object { (Split-Path $_ -Leaf) -eq "R-4.5.1" } | Select-Object -First 1
  if (-not $pick) { $pick = $homes | Sort-Object { [version]((Split-Path $_ -Leaf) -replace '^R-', '') } -Descending | Select-Object -First 1 }
  if ($pick) { $rscript = Join-Path $pick "bin\Rscript.exe" }
}
if (-not $rscript -or -not (Test-Path $rscript)) { throw "Rscript.exe not found. Install R 4.5.1, or pass -RHome <R folder>." }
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
