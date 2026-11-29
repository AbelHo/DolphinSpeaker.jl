@echo off
rem Windows: double-click this file to start the Calibration Assistant.
setlocal
set "HERE=%~dp0"
for %%I in ("%HERE%..\..") do set "REPO=%%~fI"
set "PYTHON=%REPO%\.venv\Scripts\python.exe"
set "PYTHONW=%REPO%\.venv\Scripts\pythonw.exe"
if not exist "%PYTHON%" (
    start "" "%HERE%venv_missing.html"
    exit /b 1
)
"%PYTHON%" -I -X utf8 "%REPO%\tools\calibrate_rig_app.py" --help >nul 2>&1
if errorlevel 1 (
    start "" "%HERE%start_failed.html"
    exit /b 1
)
start "" /D "%REPO%" "%PYTHONW%" -I -X utf8 "%REPO%\tools\calibrate_rig_app.py" %*
exit /b 0
