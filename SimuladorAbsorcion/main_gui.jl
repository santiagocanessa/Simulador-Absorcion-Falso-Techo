# main_gui.jl: arranca la interfaz gráfica del simulador (CImGui + ImPlot).
# Carga main.jl y las páginas de gui/. Usa Julia 1.11 con el entorno de esta carpeta.
# Nota: con Julia 1.12 los ajustes largos acababan en un fallo del recolector de memoria.

using CImGui
using ImPlot
using Printf
using Dates
using Serialization
using JSON3
using Logging

CImGui.set_backend(:GlfwOpenGL3)
import ModernGL, GLFW

# Carpeta de la app; las páginas de gui/ la usan en vez de @__DIR__
const APP_DIR = @__DIR__
const GUI_DIR = joinpath(APP_DIR, "gui")

include(joinpath(APP_DIR, "main.jl"))

include(joinpath(GUI_DIR, "nucleo.jl"))
include(joinpath(GUI_DIR, "calculo.jl"))
include(joinpath(GUI_DIR, "ajuste_fem.jl"))
include(joinpath(GUI_DIR, "montecarlo.jl"))
include(joinpath(GUI_DIR, "materiales.jl"))                # catálogo de materiales, aulas y fichas
include(joinpath(GUI_DIR, "imagen.jl"))                   # análisis de la foto de la placa
include(joinpath(APP_DIR, "src", "absorcion_imgui.jl"))    # página "Modelo de absorción"

main()
