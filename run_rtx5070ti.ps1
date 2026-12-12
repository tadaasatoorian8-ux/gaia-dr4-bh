<#
 Pre-staged launch script: Windows 11 + RTX 5070 Ti (Blackwell sm_120, PyTorch cu128), Ryzen 7 9800X3D (8c/16t), 32 GB RAM.
 UNTESTED ON WINDOWS (written and linted on a Linux box with no PowerShell and no GPU) - run once with -DryRun first.

   .\run_rtx5070ti.ps1 -Data data -GaiaUser YOURID                      # env, CUDA gate, manifest, resumable fetch; STOPS before the hunt
   .\run_rtx5070ti.ps1 -Data data -GaiaUser YOURID -Bench               # + benchmark --cpu-workers 1 / 8 / 12 / 16
   .\run_rtx5070ti.ps1 -Data data -GaiaUser YOURID -RedTeamSignedOff    # ... then run_hunt.py + vetting.py (or create signoff\RED_TEAM_SIGNOFF.txt)
 Secrets: the Gaia archive password is read from $env:GAIA_PASS (never from the command line or this file).
#>
param(
  [string]$Data = "data", [string]$GaiaUser = "", [int]$CpuWorkers = 0, [int]$BatchSize = 256, [int]$FetchWorkers = 4, [int]$NBoot = 1000,
  [switch]$Bench, [switch]$SkipFetch, [switch]$RedTeamSignedOff, [switch]$DryRun
)
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
Set-Location -LiteralPath $PSScriptRoot

# one thread per BLAS/OpenMP pool in every python process (CPU workers also pin this themselves): no oversubscription of the 8 cores
$env:OMP_NUM_THREADS = '1'; $env:MKL_NUM_THREADS = '1'; $env:OPENBLAS_NUM_THREADS = '1'; $env:NUMEXPR_NUM_THREADS = '1'
$env:PYTHONUNBUFFERED = '1'; $env:PYTHONHASHSEED = '0'

New-Item -ItemType Directory -Force -Path logs, $Data, signoff | Out-Null
$stamp = Get-Date -Format 'yyyyMMdd_HHmmss'
Start-Transcript -Path "logs\run_$stamp.log" | Out-Null
$py = Join-Path $PSScriptRoot '.venv\Scripts\python.exe'

function Step([string]$m) { Write-Host ([Environment]::NewLine + ("=== [{0}] {1}" -f (Get-Date -Format 'HH:mm:ss'), $m)) -ForegroundColor Cyan }
# Native exit codes do NOT trigger $ErrorActionPreference='Stop': check them explicitly. stderr is merged so PowerShell 5.1 does not turn it into an exception.
function Run-Native([string]$exe, [string[]]$argv) {
  Write-Host "> $exe $($argv -join ' ')"
  if ($DryRun) { return }
  $old = $ErrorActionPreference; $ErrorActionPreference = 'Continue'
  try { & $exe @argv 2>&1 | ForEach-Object { "$_" } | Write-Host; $code = $LASTEXITCODE } finally { $ErrorActionPreference = $old }
  if ($code -ne 0) { throw "FAILED (exit $code): $exe $($argv -join ' ')" }
}
function Native-Ok([string]$exe, [string[]]$argv) {
  $old = $ErrorActionPreference; $ErrorActionPreference = 'Continue'
  try { & $exe @argv *> $null; return ($LASTEXITCODE -eq 0) } finally { $ErrorActionPreference = $old }
}

try {
  Step 'Platform checks'
  $os = Get-CimInstance Win32_OperatingSystem; $cpu = Get-CimInstance Win32_Processor | Select-Object -First 1
  Write-Host ("OS: {0} build {1} | CPU: {2} | cores {3} / threads {4} | RAM GB: {5}" -f $os.Caption, $os.BuildNumber, $cpu.Name, $cpu.NumberOfCores, $cpu.NumberOfLogicalProcessors, [math]::Round($os.TotalVisibleMemorySize / 1MB, 1))
  if ([int]$os.BuildNumber -lt 22000) { throw 'Windows 11 (build >= 22000) required' }
  Run-Native 'nvidia-smi' @()
  Run-Native 'nvidia-smi' @('--query-gpu=name,driver_version,compute_cap,memory.total', '--format=csv')
  if (-not $DryRun) {
    $drv = [version]((& nvidia-smi --query-gpu=driver_version --format=csv,noheader | Select-Object -First 1).Trim())
    if ($drv.Major -lt 570) { throw "NVIDIA driver $drv is older than 570 (Blackwell needs >= 570)" }
  }

  Step 'Python environment (.venv, PyTorch cu128)'
  if (-not (Test-Path $py)) { Run-Native 'py' @('-3.12', '-m', 'venv', '.venv') }
  if (-not $DryRun) {
    if (-not (Native-Ok $py @('-c', "import torch,sys; sys.exit(0 if (torch.version.cuda or '').startswith('12.8') else 1)"))) {
      Run-Native $py @('-m', 'pip', 'install', 'torch', '--index-url', 'https://download.pytorch.org/whl/cu128')
    }
  }
  Run-Native $py @('-m', 'pip', 'install', '-r', 'requirements.txt')
  Run-Native $py @('-c', "import torch,sys;print('python',sys.version.split()[0],'| torch',torch.__version__,'| cuda build',torch.version.cuda,'| cuda available',torch.cuda.is_available())")
  if (-not $DryRun) { & $py -m pip freeze | Tee-Object -FilePath "logs\pip_freeze_$stamp.txt" | Write-Host }

  Step 'GATE 1: CUDA sm_120 + mixed RV/no-RV float32/float64 Cholesky smoke test (zero NaN, CPU parity)'
  Run-Native $py @('-c', "import torch,sys; a=torch.cuda.get_arch_list(); print(torch.cuda.get_device_name(0), torch.cuda.get_device_capability(0), a); sys.exit(0 if ('sm_120' in a and torch.cuda.get_device_capability(0)==(12,0)) else 1)")
  Run-Native $py @('test_mixed_batch_f32.py', '--device', 'cuda', '--require-cuda', '--require-arch', 'sm_120')
  Run-Native $py @('test_mixed_batch_f32.py', '--device', 'cpu')
  Run-Native $py @('gpu_fit.py', 'samples\GaiaBH1_EPOCH_ASTROMETRY.csv', 'samples\GaiaBH1_EPOCH_PARAMETERS_RVS_SINGLE.csv', '--device', 'cuda')   # BH1: expect P ~185.4 d

  Step 'Manifest: raw-sample checksums (verify) + pinned environment snapshot'
  Run-Native $py @('make_manifest.py', 'samples', '--verify')
  Run-Native $py @('make_manifest.py', 'samples')

  if (-not $SkipFetch) {
    Step 'Resumable fetch (Ctrl+C and rerun any time)'
    $fa = @('fetch_targets.py', '--out', $Data, '--workers', "$FetchWorkers")
    if ($GaiaUser) { if (-not $env:GAIA_PASS) { throw 'set $env:GAIA_PASS first (never pass the password on the command line)' }; $fa += @('--gaia-user', $GaiaUser) }
    Run-Native $py $fa
    Run-Native $py @('make_manifest.py', $Data)
  }

  $workers = if ($CpuWorkers -gt 0) { $CpuWorkers } else { 8 }
  if ($Bench) {
    Step 'Benchmark --cpu-workers 1 / 8 / 12 / 16 (same stars; results must be identical across counts)'
    Run-Native $py @('bench_workers.py', '--data', $Data, '--n', '48', '--workers', '1', '8', '12', '16', '--device', 'cuda')
    Write-Host 'Pick the fastest row with identical-to-first=True and rerun with -CpuWorkers N.'
  }

  $signed = $RedTeamSignedOff -or (Test-Path signoff\RED_TEAM_SIGNOFF.txt)
  if (-not $signed) { Step 'STOP: no Red-Teamer sign-off (use -RedTeamSignedOff or create signoff\RED_TEAM_SIGNOFF.txt). Gates, manifest and fetch are done.'; return }

  Step "Hunt: run_hunt.py (GPU float32 coarse scan, float64 top-k + Powell on $workers CPU workers)"
  Run-Native $py @('run_hunt.py', '--data', $Data, '--device', 'cuda', '--batch-size', "$BatchSize", '--cpu-workers', "$workers")
  Step 'Vetting'
  Run-Native $py @('vetting.py', '--data', $Data, '--n-boot', "$NBoot", '--device', 'cuda')
  Run-Native $py @('make_manifest.py', $Data)
  if (-not $DryRun) { Get-FileHash "$Data\results.csv", "$Data\vetted.csv" -Algorithm SHA256 | Format-Table -AutoSize | Out-String | Write-Host }
  Step 'DONE. Do NOT contact anyone externally before the independent blind rerun (docs\blind_rerun_protocol.md).'
}
finally { Stop-Transcript | Out-Null }
