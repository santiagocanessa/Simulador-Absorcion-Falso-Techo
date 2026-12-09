@echo off
rem Lanza la GUI con Julia 1.11, 1 hilo interactivo para la ventana y el GC marcando en un solo hilo.
cd /d "%~dp0"
julia +1.11 -t auto,1 --gcthreads=1 --project main_gui.jl
if errorlevel 1 pause
