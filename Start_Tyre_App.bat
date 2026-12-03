@echo off
title Tyre rolling simulator
cd /d "%~dp0"
where py >nul 2>nul && (py -3 serve.py & goto end)
where python >nul 2>nul && (python serve.py & goto end)
echo Python 3 was not found. Install it from https://www.python.org/downloads/ ^(tick "Add python.exe to PATH"^) and run this file again.
pause
:end
