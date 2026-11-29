param(
    [string]$ProjectRoot = (Split-Path -Parent $PSScriptRoot),
    [Parameter(Mandatory = $true)]
    [string]$ParamsFile,
    [string]$Distribution = "Ubuntu",
    [string]$Config = "config/wsl-stable.config",
    [string]$Profile = "conda",
    [string]$LogFile = "protected-nextflow.log"
)

$ErrorActionPreference = "Stop"

if (-not ("AntraDrishtiPowerGuard" -as [type])) {
Add-Type @"
using System;
using System.Runtime.InteropServices;

public static class AntraDrishtiPowerGuard {
    [DllImport("kernel32.dll", SetLastError = true)]
    public static extern uint SetThreadExecutionState(uint esFlags);
}
"@
}

$ES_CONTINUOUS       = [Convert]::ToUInt32("80000000", 16)
$ES_SYSTEM_REQUIRED  = [Convert]::ToUInt32("00000001", 16)
$ES_DISPLAY_REQUIRED = [Convert]::ToUInt32("00000002", 16)
$guardFlags = $ES_CONTINUOUS -bor $ES_SYSTEM_REQUIRED -bor $ES_DISPLAY_REQUIRED

function Convert-ToWslPath([string]$Path) {
    $absolute = [IO.Path]::GetFullPath($Path)
    $pathMatch = [regex]::Match($absolute, '^([A-Za-z]):\\(.*)$')
    if (-not $pathMatch.Success) {
        throw "Unsupported Windows path for WSL conversion: $absolute"
    }
    $drive = $pathMatch.Groups[1].Value.ToLowerInvariant()
    $relative = $pathMatch.Groups[2].Value -replace '\\', '/'
    return "/mnt/$drive/$relative"
}

$ProjectRoot = (Resolve-Path -LiteralPath $ProjectRoot).Path
$projectLinux = Convert-ToWslPath $ProjectRoot
$paramsAbsolute = if ([IO.Path]::IsPathRooted($ParamsFile)) {
    $ParamsFile
} else {
    Join-Path $ProjectRoot $ParamsFile
}
$paramsAbsolute = (Resolve-Path -LiteralPath $paramsAbsolute).Path
$paramsLinux = Convert-ToWslPath $paramsAbsolute

# Log paths without a directory are placed in the directory containing params.json.
$logAbsolute = if ([IO.Path]::IsPathRooted($LogFile)) {
    $LogFile
} elseif ([IO.Path]::GetDirectoryName($LogFile)) {
    Join-Path $ProjectRoot $LogFile
} else {
    Join-Path (Split-Path -Parent $paramsAbsolute) $LogFile
}
$logParent = Split-Path -Parent $logAbsolute
New-Item -ItemType Directory -Force -Path $logParent | Out-Null
$logAbsolute = [IO.Path]::GetFullPath($logAbsolute)
$logLinux = Convert-ToWslPath $logAbsolute
$statusAbsolute = "$logAbsolute.exitcode"
$statusLinux = Convert-ToWslPath $statusAbsolute
$pidAbsolute = "$logAbsolute.pid"
$pidLinux = Convert-ToWslPath $pidAbsolute
$runnerLinux = "$projectLinux/windows/nextflow-detached-runner.sh"

function Test-WslProcess([int]$ProcessId) {
    & wsl.exe -d $Distribution -- bash -lc "kill -0 $ProcessId 2>/dev/null" | Out-Null
    return ($LASTEXITCODE -eq 0)
}

try {
    $result = [AntraDrishtiPowerGuard]::SetThreadExecutionState($guardFlags)
    if ($result -eq 0) {
        throw "Windows rejected the no-sleep execution-state request."
    }

    Write-Host "AntraDrishti protected analysis mode is active." -ForegroundColor Green
    Write-Host "Windows sleep and display idle-off are inhibited while this window remains open."
    Write-Host "WSL distribution: $Distribution"
    Write-Host "Log: $logAbsolute"

    $nextflowPid = 0
    $wslClient = $null
    if ((Test-Path -LiteralPath $pidAbsolute) -and -not (Test-Path -LiteralPath $statusAbsolute)) {
        $savedPid = (Get-Content -LiteralPath $pidAbsolute -ErrorAction SilentlyContinue | Select-Object -First 1)
        if ($savedPid -match '^\d+$' -and (Test-WslProcess ([int]$savedPid))) {
            $nextflowPid = [int]$savedPid
            Write-Host "Reattached to existing detached WSL run, PID $nextflowPid."
        }
    }

    if ($nextflowPid -eq 0) {
        Remove-Item -LiteralPath $statusAbsolute -Force -ErrorAction SilentlyContinue
        Remove-Item -LiteralPath $pidAbsolute -Force -ErrorAction SilentlyContinue
        $starterLinux = "$projectLinux/windows/start-nextflow-attached.sh"
        $wslArguments = @(
            "-d", $Distribution, "--", "bash", $starterLinux,
            $runnerLinux, $projectLinux, $paramsLinux, $Config, $Profile,
            $statusLinux, $logLinux, $pidLinux
        )
        $wslClient = Start-Process -FilePath "wsl.exe" `
            -ArgumentList $wslArguments `
            -WindowStyle Hidden `
            -PassThru

        $pidDeadline = (Get-Date).AddSeconds(30)
        while ((-not (Test-Path -LiteralPath $pidAbsolute)) -and ((Get-Date) -lt $pidDeadline)) {
            $wslClient.Refresh()
            if ($wslClient.HasExited) {
                throw "Hidden WSL client exited with status $($wslClient.ExitCode) before returning its Linux PID. Review $logAbsolute"
            }
            Start-Sleep -Milliseconds 250
        }
        $pidLine = Get-Content -LiteralPath $pidAbsolute -ErrorAction SilentlyContinue |
            Where-Object { $_ -match '^\d+$' } |
            Select-Object -Last 1
        if (-not $pidLine) {
            throw "Hidden WSL runner did not return a Linux PID. Review $logAbsolute"
        }
        $nextflowPid = [int]$pidLine
        Write-Host "Hidden attached WSL runner started with Linux PID $nextflowPid and Windows PID $($wslClient.Id)." -ForegroundColor Green
    }

    Write-Host "The workflow has no interactive PTY, while its hidden wsl.exe client keeps Ubuntu alive."
    Write-Host "Keep this PowerShell window open for the Windows no-sleep guard."
    Write-Host "Monitor from Ubuntu: tail -f '$logLinux'"

    $missingChecks = 0
    while (-not (Test-Path -LiteralPath $statusAbsolute)) {
        [void][AntraDrishtiPowerGuard]::SetThreadExecutionState($guardFlags)
        if ($null -ne $wslClient) {
            $wslClient.Refresh()
            if ($wslClient.HasExited) {
                $missingChecks += 1
                if ($missingChecks -ge 3) {
                    throw "Hidden WSL client exited with status $($wslClient.ExitCode) without a valid workflow status. Review $logAbsolute"
                }
                Start-Sleep -Seconds 2
                continue
            }
        }
        if (Test-WslProcess $nextflowPid) {
            $missingChecks = 0
        } else {
            $missingChecks += 1
            if ($missingChecks -ge 3) {
                throw "Detached WSL runner PID $nextflowPid disappeared without writing an exit status. Review $logAbsolute"
            }
        }
        Start-Sleep -Seconds 10
    }

    $exitText = (Get-Content -LiteralPath $statusAbsolute | Select-Object -First 1).Trim()
    if ($exitText -notmatch '^\d+$') {
        throw "Invalid detached-run exit status '$exitText'. Review $logAbsolute"
    }
    $exitCode = [int]$exitText
    if ($null -ne $wslClient) {
        [void]$wslClient.WaitForExit(10000)
    }
    if ($exitCode -ne 0) {
        throw "Nextflow exited with status $exitCode. Review $logAbsolute"
    }
    Write-Host "AntraDrishti Nextflow analysis completed successfully." -ForegroundColor Green
}
finally {
    [void][AntraDrishtiPowerGuard]::SetThreadExecutionState($ES_CONTINUOUS)
    Write-Host "AntraDrishti protected analysis mode released."
}
