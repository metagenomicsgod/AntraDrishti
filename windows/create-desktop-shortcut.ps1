[CmdletBinding()]
param([switch]$AllUsers)

# Puts "AntraDrishti Studio" and "Stop AntraDrishti Studio" icons on the desktop.
# Double-clicking the first starts Studio (if needed) and opens it in its own window;
# nothing runs in the background until then.
#   This user:  powershell -ExecutionPolicy Bypass -File windows\create-desktop-shortcut.ps1
#   All users:  same, with -AllUsers, from an administrator PowerShell (Public desktop).
#               Each user still needs Ubuntu/WSL set up to run analyses.
$ErrorActionPreference = "Stop"
$windowsDir = $PSScriptRoot
$projectRoot = (Resolve-Path (Join-Path $windowsDir "..")).Path
$icon = Join-Path $windowsDir "antradrishti.ico"
if (-not (Test-Path $icon)) { & (Join-Path $windowsDir "make-studio-icon.ps1") | Out-Null }
$desktop = if ($AllUsers) { [Environment]::GetFolderPath("CommonDesktopDirectory") } else { [Environment]::GetFolderPath("Desktop") }
$shell = New-Object -ComObject WScript.Shell
$launcher = Join-Path $windowsDir "open-studio.ps1"

function New-StudioShortcut([string]$name, [string]$extra, [string]$description) {
    $link = $shell.CreateShortcut((Join-Path $desktop "$name.lnk"))
    # conhost --headless: PowerShell runs with no console window at all.
    $link.TargetPath = Join-Path $env:SystemRoot "System32\conhost.exe"
    $link.Arguments = "--headless powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File `"$launcher`" $extra".TrimEnd()
    $link.WorkingDirectory = $projectRoot
    $link.IconLocation = "$icon,0"
    $link.Description = $description
    $link.Save()
    Write-Host "Created $(Join-Path $desktop "$name.lnk")"
}

New-StudioShortcut "AntraDrishti Studio" "" "Start AntraDrishti Studio and open it"
New-StudioShortcut "Stop AntraDrishti Studio" "-Stop" "Stop the AntraDrishti Studio server"
