@echo off
rem BarcodeID v1.0 for Windows: double-click to start. Uses only the Python inside this package (app\python),
rem installs nothing and needs no network. app\windows\launch_barcodeid.py opens BarcodeID in its own window;
rem this file only starts it, then closes.
setlocal
if exist "%~dp0app\python\pythonw.exe" (
    start "" "%~dp0app\python\pythonw.exe" "%~dp0app\windows\launch_barcodeid.py"
    exit /b 0
)
powershell -NoProfile -WindowStyle Hidden -Command "Add-Type -AssemblyName PresentationFramework; [void][System.Windows.MessageBox]::Show('BarcodeID.bat runs only inside the BarcodeID Windows package: download BarcodeID-v1.0-windows-x64.zip from the Releases page of the BarcodeID repository, unzip it and double-click BarcodeID.bat in the unzipped folder.', 'BarcodeID', 'OK', 'Error')"
exit /b 1
