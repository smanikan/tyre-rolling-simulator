@echo off
title Tyre model - recompute all cases
cd /d "%~dp0"
set PY=python
where py >nul 2>nul && set PY=py -3
echo This recomputes every case from model\settings.json (several hours, about 6 GB RAM). Close the window to cancel.
pause
%PY% -m pip install -r requirements.txt
%PY% model\run_all.py
pause
