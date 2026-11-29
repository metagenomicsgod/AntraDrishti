# Run this script from Windows PowerShell as Administrator.
# It deliberately does not restart the computer automatically.
$ErrorActionPreference = 'Stop'

$identity = [Security.Principal.WindowsIdentity]::GetCurrent()
$principal = [Security.Principal.WindowsPrincipal]::new($identity)
if (-not $principal.IsInRole([Security.Principal.WindowsBuiltInRole]::Administrator)) {
    throw 'Administrator privileges are required. Right-click PowerShell and choose Run as administrator.'
}

dism.exe /online /enable-feature /featurename:Microsoft-Windows-Subsystem-Linux /all /norestart
if ($LASTEXITCODE -notin 0, 3010) { throw "Failed to enable WSL feature: exit $LASTEXITCODE" }

dism.exe /online /enable-feature /featurename:VirtualMachinePlatform /all /norestart
if ($LASTEXITCODE -notin 0, 3010) { throw "Failed to enable Virtual Machine Platform: exit $LASTEXITCODE" }

bcdedit.exe /set hypervisorlaunchtype auto
if ($LASTEXITCODE -ne 0) { throw "Failed to enable hypervisor launch: exit $LASTEXITCODE" }

Write-Host ''
Write-Host 'Windows features are enabled.' -ForegroundColor Green
Write-Host 'Restart Windows, then run windows\install-ubuntu-wsl.ps1 as Administrator.'
Write-Host 'If WSL2 still reports that virtualization is disabled, enable Intel VT-x/VT-d or AMD SVM in BIOS/UEFI.'
