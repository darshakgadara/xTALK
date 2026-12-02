@echo off
REM ============================================================
REM  xTalk launcher
REM  Place this .bat next to app.py and pipeline.py
REM ============================================================

cd /d "%~dp0"

REM --- 1. Find a REAL Python interpreter (no admin rights needed) ---
REM  Every candidate is actually executed before it is accepted. This skips
REM  the Microsoft Store "App execution alias" stub in
REM  %LOCALAPPDATA%\Microsoft\WindowsApps\python.exe, which "where python"
REM  finds even when no Python is installed, and which only prints
REM  "Python was not found; run without arguments to install...".
set "PYEXE="
set "PYTEST=import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)"

REM  1a. "python" on PATH (same first choice as before)
where python >nul 2>nul
if errorlevel 1 goto :try_py
python -c "%PYTEST%" >nul 2>nul
if errorlevel 1 goto :try_py
set "PYEXE=python"
goto :have_python

:try_py
REM  1b. The Python launcher "py" (installed by python.org installers)
where py >nul 2>nul
if errorlevel 1 goto :search
py -3 -c "%PYTEST%" >nul 2>nul
if errorlevel 1 goto :search
set "PYEXE=py -3"
goto :have_python

:search
REM  1c. Python installed but missing from PATH: look in the usual places
call :trypath "%LOCALAPPDATA%\Python\bin\python.exe"
for /d %%D in ("%LOCALAPPDATA%\Python\pythoncore-3*") do call :trypath "%%~D\python.exe"
for /d %%D in ("%LOCALAPPDATA%\Programs\Python\Python3*") do call :trypath "%%~D\python.exe"
for /d %%D in ("%ProgramFiles%\Python3*") do call :trypath "%%~D\python.exe"
call :trypath "%USERPROFILE%\anaconda3\python.exe"
call :trypath "%USERPROFILE%\miniconda3\python.exe"
call :trypath "%LOCALAPPDATA%\anaconda3\python.exe"
call :trypath "%LOCALAPPDATA%\miniconda3\python.exe"
if defined PYEXE goto :have_python

echo.
echo  [ERROR] No working Python 3.9+ found.
echo.
echo  "python" on this PC is only the Microsoft Store shortcut, not a real
echo  Python. Python was probably removed, or dropped off PATH, by an update.
echo.
echo  Fix (no admin rights needed) - either:
echo    A. Install Python from https://www.python.org/downloads/
echo       and TICK "Add python.exe to PATH" on the first screen
echo    B. Microsoft Store - search "Python 3.12" and click Install
echo.
echo  Then double-click this file again.
echo.
pause
exit /b 1

:have_python
echo Using Python: %PYEXE%
%PYEXE% -c "import sys; print('  ' + sys.executable + '  (Python ' + sys.version.split()[0] + ')')"

REM --- 2. Install dependencies into the USER profile (no admin needed) ---
REM  openpyxl writes the .xlsx output workbooks; without it the pipeline
REM  silently falls back to plain CSV files.
echo Checking dependencies (one-time setup)...
%PYEXE% -m pip install --user --quiet --upgrade pip
%PYEXE% -m pip install --user --quiet streamlit pandas pyarrow numpy openpyxl
if %errorlevel% neq 0 (
    echo  [ERROR] Failed to install dependencies.
    echo  Try manually:  %PYEXE% -m pip install --user streamlit pandas pyarrow numpy openpyxl
    pause
    exit /b 1
)

REM --- 3. Launch ---
echo.
echo ============================================================
echo  Starting xTalk...
echo  Browser will open at http://localhost:8501
echo  Close this window to stop the app.
echo ============================================================
echo.
%PYEXE% -m streamlit run app.py

pause
exit /b 0

REM ------------------------------------------------------------
REM  :trypath "<full path to python.exe>"
REM  Accepts the interpreter only if it exists AND actually runs.
REM ------------------------------------------------------------
:trypath
if defined PYEXE goto :eof
if not exist "%~1" goto :eof
"%~1" -c "%PYTEST%" >nul 2>nul
if errorlevel 1 goto :eof
set PYEXE="%~1"
goto :eof
