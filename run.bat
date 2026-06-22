@echo off

setlocal

cd /d "%~dp0"

title FHP pipeline

echo
echo "============================================================"
echo " FHP-III lattice gas pipeline"
echo "============================================================"
echo " Сервер: http://127.0.0.1:8765/"
echo " Остановить: Ctrl+C"
echo "============================================================"
echo

where python 1>nul 2>nul
if not errorlevel 1 (
    python "src\run_pipeline.py"
    goto :done
)

where py 1>nul 2>nul
if not errorlevel 1 (
    py -3 "src\run_pipeline.py"
    goto :done
)

echo Python not found in PATH.
echo Install Python 3.10+ from https://www.python.org/downloads/
echo and run this file again.
echo.

:done
echo.
echo Сервер выключился...
pause >nul
endlocal
