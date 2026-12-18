@echo off
setlocal
cd /d "%~dp0"
where py >nul 2>nul
if errorlevel 1 (
    where python >nul 2>nul
    if errorlevel 1 (
        echo Python not found. Install Python 3.10 or newer from python.org first.
        pause
        exit /b 1
    )
    python -m venv .venv
) else (
    py -3 -m venv .venv
)
if errorlevel 1 goto failure
".venv\Scripts\python.exe" -m pip install -r requirements.txt
if errorlevel 1 goto failure
echo Installation complete. Double-click run_windows.bat to start.
pause
exit /b 0
:failure
echo Installation failed. See the error above.
pause
exit /b 1
