@echo off
rem Abre siempre el asistente de instalacion (reparar paquetes, anadir la validacion FEM, ver el registro).
start "" powershell.exe -NoProfile -ExecutionPolicy Bypass -WindowStyle Hidden -File "%~dp0lanzador.ps1" -Configurar
