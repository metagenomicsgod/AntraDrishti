[CmdletBinding()]
param(
    [int]$Port = 8080,
    [switch]$Stop
)

# What the "AntraDrishti Studio" desktop icon runs (hidden, no console window):
# starts the Studio server if it is not already running, then opens Studio in its own
# app window (Edge or Chrome app mode; the default browser otherwise).
# -Stop shuts the server down again (the "Stop AntraDrishti Studio" icon).
$ErrorActionPreference = "Stop"
$projectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$url = "http://127.0.0.1:$Port/"
$pidFile = Join-Path $projectRoot "studio-data\studio-windows.pid"
Add-Type -AssemblyName PresentationFramework

function Test-Studio {
    try { return (Invoke-RestMethod -Uri "$($url)api/health" -TimeoutSec 2).status -eq "ok" } catch { return $false }
}

if ($Stop) {
    if (Test-Path $pidFile) {
        $savedPid = (Get-Content -LiteralPath $pidFile -Raw).Trim()
        if ($savedPid -match '^\d+$') { Stop-Process -Id ([int]$savedPid) -Force -ErrorAction SilentlyContinue }
        Remove-Item -LiteralPath $pidFile -Force -ErrorAction SilentlyContinue
    }
    [System.Windows.MessageBox]::Show("AntraDrishti Studio has been stopped.", "AntraDrishti Studio") | Out-Null
    exit 0
}

if (-not (Test-Studio)) {
    try {
        & (Join-Path $PSScriptRoot "start-studio-native.ps1") -Port $Port -NoBrowser | Out-Null
    } catch {
        $log = Join-Path $projectRoot "studio-data\studio-windows-error.log"
        [System.Windows.MessageBox]::Show(
            "AntraDrishti Studio could not start.`n`n$($_.Exception.Message)`n`nServer log: $log",
            "AntraDrishti Studio", "OK", "Error") | Out-Null
        exit 1
    }
}

. (Join-Path $PSScriptRoot "studio-window.ps1")
Open-StudioWindow $url
