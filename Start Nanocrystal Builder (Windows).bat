@echo off
rem Starts Nanocrystal Builder on Windows. Double-click this file.
cd /d "%~dp0"
where pyw >nul 2>nul
if %errorlevel%==0 (
    start "" pyw -3 "Nanocrystal Builder.pyw"
    exit /b
)
where pythonw >nul 2>nul
if %errorlevel%==0 (
    start "" pythonw "Nanocrystal Builder.pyw"
    exit /b
)
where python >nul 2>nul
if %errorlevel%==0 (
    python "Nanocrystal Builder.pyw"
    exit /b
)
echo.
echo Python was not found on this computer.
echo Install Python 3.9 or newer from https://www.python.org/downloads/
echo and tick "Add python.exe to PATH" during installation. Then double-click this file again.
echo.
pause
