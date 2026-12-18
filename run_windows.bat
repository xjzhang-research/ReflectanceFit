@echo off
setlocal
cd /d "%~dp0"
set "PY=.venv\Scripts\python.exe"
if not exist "%PY%" set "PY=python"
"%PY%" -c "import tkinter,numpy,scipy,pandas,matplotlib,openpyxl,yaml"
if errorlevel 1 (
    echo First run: double-click install_windows.bat to install dependencies.
    pause
    exit /b 1
)
"%PY%" app.py
if errorlevel 1 (
    echo Application failed. See the error above.
    pause
)
