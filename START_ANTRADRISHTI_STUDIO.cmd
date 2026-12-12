@echo off
setlocal
cd /d "%~dp0"
title AntraDrishti Studio Launcher

echo Starting AntraDrishti Studio directly on Windows...
powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File "%~dp0windows\start-studio-native.ps1"

if errorlevel 1 (
    echo.
    echo AntraDrishti Studio did not start.
    echo Copy the complete error shown above and send it for diagnosis.
    echo.
    pause
    exit /b 1
)

echo.
echo AntraDrishti Studio is ready at http://localhost:8080

rem First launch: put the AntraDrishti Studio icon on the desktop for everyday use
rem (double-click it to start Studio and open it in its own window, no terminal).
powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -Command ^
  "if (-not (Test-Path (Join-Path ([Environment]::GetFolderPath('Desktop')) 'AntraDrishti Studio.lnk'))) { & '%~dp0windows\create-desktop-shortcut.ps1' }"
timeout /t 3 /nobreak >nul
endlocal
