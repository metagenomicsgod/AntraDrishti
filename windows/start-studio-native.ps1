[CmdletBinding()]
param(
    [int]$Port = 8080,
    [switch]$NoBrowser
)

$ErrorActionPreference = "Stop"
. (Join-Path $PSScriptRoot "studio-window.ps1")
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

function Stop-UbuntuHostedStudio {
    # A Studio started inside Ubuntu (studio/start-linux.sh) also answers on localhost:$Port through
    # WSL port forwarding, but it dies whenever WSL shuts Ubuntu down for being idle. Replace it with
    # the Windows-hosted server, which does not depend on Ubuntu staying awake.
    try { $health = Invoke-RestMethod -Uri "$url/api/health" -TimeoutSec 2 } catch { return }
    if ("$($health.root)" -notmatch '^/') { return }
    Write-Host "Replacing the Ubuntu-hosted Studio (it stops whenever WSL goes idle) with the Windows-hosted one..."
    & wsl.exe -- bash -lc "cd '$($health.root)' && ./studio/start-linux.sh --stop" | Out-Host
    for ($attempt = 0; $attempt -lt 20 -and (Test-StudioHealth); $attempt++) { Start-Sleep -Milliseconds 250 }
}

Stop-UbuntuHostedStudio
if (Test-StudioHealth) {
    Write-Host "AntraDrishti Studio is already running at $url" -ForegroundColor Green
    if (-not $NoBrowser) { Open-StudioWindow $url }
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

# First run from a fresh GitHub download: fetch the SILVA classifier and the
# public Target Species reference (checksum verified) so the user needs no
# separate setup step.  Set ANTRADRISHTI_AUTO_INSTALL_REFERENCES=0 to skip.
$requiredReferences = @(
    "references\silva_classifier.qza",
    "references\ion_target_species\Microbiome_health_panel_reference.fasta",
    "references\ion_target_species\target_reference_metadata.tsv"
)
$missingReferences = @($requiredReferences | Where-Object {
    $item = Get-Item -LiteralPath (Join-Path $projectRoot $_) -ErrorAction SilentlyContinue
    -not $item -or $item.Length -eq 0
})
if ($missingReferences.Count -gt 0) {
    if ($env:ANTRADRISHTI_AUTO_INSTALL_REFERENCES -eq "0") {
        Write-Warning "Reference files are missing and automatic installation is disabled: $($missingReferences -join ', ')"
    } else {
        Write-Host "First run: downloading the SILVA classifier (~220 MB) and Target Species reference (~85 MB)."
        Write-Host "This happens once; files are checksum verified before use."
        & $python.Source (Join-Path $projectRoot "bin\setup_references.py")
        if ($LASTEXITCODE -ne 0) {
            Write-Warning "References could not be installed automatically. Studio will open, but analyses need network access or manually installed references."
        }
    }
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
if (-not $NoBrowser) { Open-StudioWindow $url }

