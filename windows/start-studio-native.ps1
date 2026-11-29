[CmdletBinding()]
param(
    [int]$Port = 8080,
    [switch]$NoBrowser
)

$ErrorActionPreference = "Stop"
$projectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$stateDir = Join-Path $projectRoot "studio-data"
$pidFile = Join-Path $stateDir "studio-windows.pid"
$stdoutLog = Join-Path $stateDir "studio-windows.log"
$stderrLog = Join-Path $stateDir "studio-windows-error.log"
$url = "http://127.0.0.1:$Port"

New-Item -ItemType Directory -Path $stateDir -Force | Out-Null

function Test-StudioHealth {
    try {
        $health = Invoke-RestMethod -Uri "$url/api/health" -TimeoutSec 1
        return $health.status -eq "ok"
    } catch {
        return $false
    }
}

if (Test-StudioHealth) {
    Write-Host "AntraDrishti Studio is already running at $url" -ForegroundColor Green
    if (-not $NoBrowser) { Start-Process $url }
    exit 0
}

if (Test-Path $pidFile) {
    $savedPid = (Get-Content -LiteralPath $pidFile -Raw).Trim()
    if ($savedPid -match '^\d+$') {
        Stop-Process -Id ([int]$savedPid) -Force -ErrorAction SilentlyContinue
    }
    Remove-Item -LiteralPath $pidFile -Force -ErrorAction SilentlyContinue
}

$python = Get-Command python.exe -ErrorAction SilentlyContinue
if (-not $python) {
    $python = Get-Command python -ErrorAction SilentlyContinue
}
if (-not $python) {
    throw "Python was not found on Windows PATH. Install Python or add python.exe to PATH."
}

Write-Host "Starting the AntraDrishti web server directly on Windows..."
$server = Start-Process -FilePath $python.Source -ArgumentList @(
    "studio/server.py", "--host", "127.0.0.1", "--port", "$Port"
) -WorkingDirectory $projectRoot -WindowStyle Hidden -PassThru `
  -RedirectStandardOutput $stdoutLog -RedirectStandardError $stderrLog

Set-Content -LiteralPath $pidFile -Value $server.Id -Encoding ascii

$ready = $false
for ($attempt = 0; $attempt -lt 80; $attempt++) {
    if (Test-StudioHealth) {
        $ready = $true
        break
    }
    $server.Refresh()
    if ($server.HasExited) { break }
    Start-Sleep -Milliseconds 250
}

if (-not $ready) {
    Remove-Item -LiteralPath $pidFile -Force -ErrorAction SilentlyContinue
    $errorTail = if (Test-Path $stderrLog) {
        (Get-Content -LiteralPath $stderrLog -Tail 40) -join [Environment]::NewLine
    } else { "No server error log was written." }
    throw "AntraDrishti Studio did not start on Windows.`n$errorTail"
}

Write-Host "AntraDrishti Studio is ready: $url (Windows PID $($server.Id))" -ForegroundColor Green
Write-Host "The web interface runs on Windows; Nextflow analyses continue to run in Ubuntu/WSL."
Write-Host "Server log: $stdoutLog"
if (-not $NoBrowser) { Start-Process $url }

