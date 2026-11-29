# Puts a "Calibration Assistant" shortcut on the Windows desktop.
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$repo = (Resolve-Path (Join-Path $here "..\..")).Path
$desktop = [Environment]::GetFolderPath("Desktop")
$shell = New-Object -ComObject WScript.Shell
$link = $shell.CreateShortcut((Join-Path $desktop "Calibration Assistant.lnk"))
$link.TargetPath = Join-Path $here "Calibration Assistant.bat"
$link.WorkingDirectory = $repo
$link.WindowStyle = 7
$link.Description = "Calibrate a camera with a hydrophone or microphone array"
$link.Save()
Write-Host "Done: 'Calibration Assistant' is on your desktop."
