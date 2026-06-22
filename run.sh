#!/usr/bin/env bash

cd "$(dirname "$(readlink -f "$0" 2>/dev/null || echo "$0")")" || exit 1

echo
echo "============================================================"
echo " FHP-III lattice gas pipeline"
echo "============================================================"
echo " Сервер: http://127.0.0.1:8765/"
echo " Остановить: Ctrl+C"
echo "============================================================"
echo

if command -v python3 >/dev/null 2>&1; then
    python3 src/run_pipeline.py
elif command -v python >/dev/null 2>&1; then
    python  src/run_pipeline.py
else
    echo "Python не найден. Установите Python 3.10+ и попробуйте снова."
    exit 1
fi
