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
timeout /t 3 /nobreak >nul
endlocal
