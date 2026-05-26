@echo off
REM ============================================================
REM  Launch PetroPy from this folder using its OWN isolated
REM  conda environment ("petropy"), so it never shares or
REM  clashes with dependencies from any other project.
REM ============================================================

REM Run from the folder this .bat lives in (so the local
REM petropy package and main.py are found).
cd /d "%~dp0"

set "PETROPY_PY=C:\Users\dougc\anaconda3\envs\petropy\python.exe"

if not exist "%PETROPY_PY%" (
    echo.
    echo ERROR: The isolated "petropy" environment was not found at:
    echo   %PETROPY_PY%
    echo.
    echo Create it first, then re-run this file.
    echo.
    pause
    exit /b 1
)

echo Launching PetroPy with isolated environment...
echo.
"%PETROPY_PY%" main.py

echo.
echo PetroPy has closed. Review any messages above.
pause
