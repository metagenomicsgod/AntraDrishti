# Shared by the Windows launchers (dot-source it): opens Studio in its own app window, with no
# tabs or address bar and with the AntraDrishti logo on the taskbar (Edge or Chrome app mode;
# the default browser if neither is installed).
function Open-StudioWindow([string]$Url) {
    $browsers = @(
        "${env:ProgramFiles(x86)}\Microsoft\Edge\Application\msedge.exe",
        "$env:ProgramFiles\Microsoft\Edge\Application\msedge.exe",
        "$env:ProgramFiles\Google\Chrome\Application\chrome.exe",
        "${env:ProgramFiles(x86)}\Google\Chrome\Application\chrome.exe",
        "$env:LOCALAPPDATA\Google\Chrome\Application\chrome.exe"
    )
    $browser = $browsers | Where-Object { $_ -and (Test-Path $_) } | Select-Object -First 1
    if ($browser) {
        Start-Process -FilePath $browser -ArgumentList "--app=$($Url.TrimEnd('/'))/", "--window-size=1440,960"
    } else {
        Start-Process $Url
    }
}
