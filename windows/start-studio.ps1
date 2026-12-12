[CmdletBinding()]
param(
    [string]$Distribution = "Ubuntu",
    [int]$Port = 8080,
    [switch]$NoBrowser
)

$ErrorActionPreference = "Stop"
. (Join-Path $PSScriptRoot "studio-window.ps1")
$projectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
if ($projectRoot -match '^([A-Za-z]):\\(.*)$') {
    $linuxProject = "/mnt/$($Matches[1].ToLower())/$($Matches[2].Replace('\', '/'))"
} else {
    throw "AntraDrishti Studio expects the project on a Windows drive: $projectRoot"
}

Write-Host "Starting AntraDrishti Studio from $Distribution"
$url = "http://localhost:$Port"
$linuxCommand = "cd '$linuxProject' && chmod +x studio/start-linux.sh && ANTRADRISHTI_STUDIO_PORT=$Port exec ./studio/start-linux.sh"
$studio = Start-Process -FilePath "wsl.exe" -ArgumentList @(
    "-d", $Distribution, "--", "bash", "-lc", $linuxCommand
) -NoNewWindow -PassThru

$ready = $false
for ($attempt = 0; $attempt -lt 60; $attempt++) {
    try {
        $health = Invoke-RestMethod -Uri "$url/api/health" -TimeoutSec 1
        if ($health.status -eq "ok") {
            $ready = $true
            break
        }
    } catch {
        Start-Sleep -Milliseconds 250
    }
}
if (-not $ready) {
    throw "AntraDrishti Studio did not become ready on $url. Review the messages above."
}

Write-Host "AntraDrishti Studio is ready: $url" -ForegroundColor Green
Write-Host "Studio is running inside Ubuntu. WSL stops Ubuntu when no Windows window uses it, which also stops Studio;" -ForegroundColor Yellow
Write-Host "for everyday use start START_ANTRADRISHTI_STUDIO.cmd instead (Studio runs on Windows and stays up)." -ForegroundColor Yellow
Write-Host ('Restart: wsl -d {0} -- bash -lc "cd ''{1}'' && ./studio/start-linux.sh --restart"' -f $Distribution, $linuxProject)
Write-Host ('Stop:    wsl -d {0} -- bash -lc "cd ''{1}'' && ./studio/start-linux.sh --stop"' -f $Distribution, $linuxProject)
if (-not $NoBrowser) {
    Open-StudioWindow $url
}
