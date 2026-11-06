@echo off
rem Run once on each new PC. The venv lives outside Google Drive so it is not synced.
set VENV=%USERPROFILE%\.venvs\crc_microbiome
python -m venv "%VENV%" || goto :error
"%VENV%\Scripts\python.exe" -m pip install -q -r "%~dp0requirements.txt" || goto :error
echo.
echo Setup complete. Example:  run.bat crc_cross_cohort.py
goto :eof
:error
echo Setup failed. Please check that Python 3.12 is installed.
exit /b 1
