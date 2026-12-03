@echo off
cd /d "%~dp0.."
if exist ".venv\Scripts\python.exe" (
    ".venv\Scripts\python.exe" "script\gps_cno_live.py"
) else (
    py -3 "script\gps_cno_live.py"
)
if errorlevel 1 pause
