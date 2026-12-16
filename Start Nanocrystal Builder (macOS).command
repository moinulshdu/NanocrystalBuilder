#!/bin/sh
# Starts Nanocrystal Builder. macOS: double-click this file.
cd "$(dirname "$0")" || exit 1
for PY in python3 python; do
    if command -v "$PY" >/dev/null 2>&1 && "$PY" -c "import sys, tkinter; sys.exit(sys.version_info < (3, 9))" >/dev/null 2>&1; then
        exec "$PY" "Nanocrystal Builder.pyw"
    fi
done
echo
echo "Python 3.9 or newer with tkinter was not found."
echo "macOS and Windows: install Python from https://www.python.org/downloads/"
echo "Linux: install the packages python3 and python3-tk."
echo
printf "Press Enter to close this window. "
read _
