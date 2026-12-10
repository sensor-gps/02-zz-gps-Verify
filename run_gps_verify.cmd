@echo off
setlocal
cd /d "%~dp0"
set "PYTHON_EXE=%LOCALAPPDATA%ProgramsPythonPython312python.exe"
if not exist "%PYTHON_EXE%" set "PYTHON_EXE=python"
"%PYTHON_EXE%" -c "import numpy, matplotlib" >nul 2>&1
if errorlevel 1 (
  echo 正在为当前 Python 安装项目依赖……
  "%PYTHON_EXE%" -m pip install -r requirements.txt
  if errorlevel 1 (
    echo 依赖安装失败，请检查 Python 和网络设置。
    pause
    exit /b 1
  )
)
"%PYTHON_EXE%" gps_delay_analyzer.py
if errorlevel 1 pause
endlocal
