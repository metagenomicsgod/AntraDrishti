# Run after restarting Windows, from Windows PowerShell as Administrator.
$ErrorActionPreference = 'Stop'

$identity = [Security.Principal.WindowsIdentity]::GetCurrent()
$principal = [Security.Principal.WindowsPrincipal]::new($identity)
if (-not $principal.IsInRole([Security.Principal.WindowsBuiltInRole]::Administrator)) {
    throw 'Administrator privileges are required. Right-click PowerShell and choose Run as administrator.'
}

wsl.exe --update
if ($LASTEXITCODE -ne 0) {
    Write-Host 'Normal WSL update failed; retrying with --web-download.' -ForegroundColor Yellow
    wsl.exe --update --web-download
    if ($LASTEXITCODE -ne 0) { throw "WSL update failed: exit $LASTEXITCODE" }
}

wsl.exe --set-default-version 2
if ($LASTEXITCODE -ne 0) { throw "Could not set WSL2 as default: exit $LASTEXITCODE" }

wsl.exe --install -d Ubuntu-24.04
if ($LASTEXITCODE -notin 0, 3010) {
    Write-Host 'Normal Ubuntu installation failed; retrying with --web-download.' -ForegroundColor Yellow
    wsl.exe --install -d Ubuntu-24.04 --web-download
    if ($LASTEXITCODE -notin 0, 3010) { throw "Ubuntu installation failed: exit $LASTEXITCODE" }
}

Write-Host ''
Write-Host 'Ubuntu installation requested.' -ForegroundColor Green
Write-Host 'Open Ubuntu from the Start menu and create the Linux username/password when prompted.'
Write-Host 'Then verify with: wsl.exe --list --verbose'
