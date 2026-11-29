@echo off
rem Windows: double-click once to put a "Calibration Assistant" icon on the desktop.
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0make_windows_shortcut.ps1"
pause
