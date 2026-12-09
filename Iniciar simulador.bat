@echo off
rem Arranca el simulador. La primera vez abre un asistente que instala Julia y los paquetes.
start "" powershell.exe -NoProfile -ExecutionPolicy Bypass -WindowStyle Hidden -File "%~dp0instalador\lanzador.ps1"
