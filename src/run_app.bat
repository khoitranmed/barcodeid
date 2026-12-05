@echo off
title BarcodeID · Fungal Barcode Identification

:: Check Python
python --version >nul 2>&1
if errorlevel 1 (
    echo [ERROR] Python not found. Please install Python 3.10 or later.
    pause
    exit /b 1
)
python -c "import sys; sys.exit(sys.version_info < (3, 10))"
if errorlevel 1 (
    echo [ERROR] The web interface needs Python 3.10 or later; the command line alone runs on Python 3.9 or later.
    pause
    exit /b 1
)

:: Install dependencies (first run only) -- pinned versions from requirements.txt,
:: not loose names: streamlit is pinned to the release the interface is checked on.
echo [INFO] Checking dependencies...
pip install -q -r requirements.txt

:: Launch app
echo.
echo [BarcodeID] Starting web interface...
echo [BarcodeID] Open http://localhost:8501 in your browser
echo [BarcodeID] Press Ctrl+C to stop
echo.

streamlit run app.py --server.port 8501 --server.headless false --browser.gatherUsageStats false

pause
