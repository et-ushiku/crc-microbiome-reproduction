@echo off
rem Usage:  run.bat crc_microbiome.py   /   run.bat crc_cross_cohort.py
cd /d "%~dp0"
"%USERPROFILE%\.venvs\crc_microbiome\Scripts\python.exe" %*
