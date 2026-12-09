# main.jl: menú de terminal del simulador; la GUI (main_gui.jl) lo incluye para reutilizar sus funciones.
# Carga los módulos pesados (GLMakie, optimizador) solo cuando hacen falta.

const ROOT = @__DIR__
const SRC  = joinpath(ROOT, "src")

include(joinpath(SRC, "AbsorcionCore.jl"))
using .AbsorcionCore
using Printf

# Carga perezosa de un módulo; solo cuenta como cargado si el include terminó sin error
const CARGADOS = Set{String}()
function cargar(file::String, modname::Symbol)
    if !(file in CARGADOS)
        println("  (cargando $file ...)")
        Base.include(Main, joinpath(SRC, file))
        push!(CARGADOS, file)
    end
    return Base.invokelatest(getfield, Main, modname)
end
# Acceso y llamada en el mundo más reciente (Julia >= 1.12 es estricto con esto)
acceso(M::Module, nombre::Symbol) = Base.invokelatest(getfield, M, nombre)
llamar(f, args...; kw...) = Base.invokelatest(f, args...; kw...)
llamar(M::Module, nombre::Symbol, args...; kw...) =
    Base.invokelatest(acceso(M, nombre), args...; kw...)

ask(txt, def = "") = (print(txt); s = strip(readline()); isempty(s) ? def : String(s))

# Estado de la sesión
const HISTORIA = Pair{String, Any}[]
const PARAMS   = Ref(default_params())

# Utilidades
function aplicar_cambios(p, txt)
    for tok in split(txt)
        if !occursin('=', tok)
            println("  ignorado: $tok"); continue
        end
        k, v = split(tok, '='; limit = 2)
        key = Symbol(k)
        if !haskey(p, key)
            println("  clave desconocida: $k"); continue
        end
        val = key in (:incidence, :react)               ? Symbol(v) :
              key in (:sim_mode, :dp_mode, :dp_geom)    ? String(v) :
                                                          parse(Float64, v)
        p = merge(p, NamedTuple{(key,)}((val,)))
    end
    return p
end

function imprimir_bandas(res)
    println("\n  ", res.title)
    println("  ", rpad("fc (Hz)", 10), "α")
    for (f, a) in zip(res.fb, res.ab)
        @printf("  %-10s %.3f\n", f, a)
    end
end

function dibujar(fig_fun, args...)
    P = cargar("AbsorcionPlots.jl", :AbsorcionPlots)
    fig = llamar(P, fig_fun, args...)
    llamar(P, :mostrar, fig)
end

# Opciones
function op_gui()
    G = cargar("AbsorcionGUI.jl", :AbsorcionGUI)
    println("  Interfaz abierta. Cierra la ventana para volver al menú.")
    llamar(G, :lanzar)
end

function op_calculo()
    println("\n  Parámetros actuales (cambia con clave=valor, ej: h=20 incidence=normal d_air=600):")
    println("  ", join(["$k=$v" for (k, v) in pairs(PARAMS[])
                        if k in (:h, :sigma, :phi, :alpha, :lambda, :lamp, :k0p, :d_air, :incidence, :react)], "  "))
    println("  (escribe 'claves' para ver todas, 'reset' para volver a los valores por defecto)")
    txt = ask("  cambios> ")
    if txt == "claves"
        println("  ", join(keys(PARAMS[]), ", ")); txt = ask("  cambios> ")
    elseif txt == "reset"
        PARAMS[] = default_params(); txt = ""
    end
    PARAMS[] = aplicar_cambios(PARAMS[], txt)
    t = @elapsed res = compute_alpha(PARAMS[]; verbose = false)
    @printf("  Calculado en %.2f s\n", t)
    imprimir_bandas(res)
    nombre = ask("  Nombre para guardarlo en la sesión (Enter = no guardar): ")
    isempty(nombre) || push!(HISTORIA, nombre => res)
    lowercase(ask("  ¿Dibujar? (s/N): ")) == "s" && dibujar(:plot_resultado, res)
end

function op_comparar()
    if length(HISTORIA) < 2
        println("  Necesitas al menos 2 resultados guardados (opción 2 con nombre)."); return
    end
    for (i, (n, _)) in enumerate(HISTORIA); println("  $i) $n"); end
    sel = ask("  Cuáles comparar (ej: 1 3 4, Enter = todos): ")
    idx = isempty(sel) ? collect(eachindex(HISTORIA)) : parse.(Int, split(sel))
    dibujar(:plot_compare, HISTORIA[idx])
end

function op_optimizador()
    A = cargar("Ajuste.jl", :Ajuste)
    nt = Threads.nthreads()
    nt == 1 && println("  ⚠ Solo 1 hilo. Para paralelizar sal y lanza:  julia -t auto main.jl")
    planes = acceso(A, :PLANES)
    println("\n  Planes disponibles: ", join(string.(planes), ", "))
    println("  (:diag y :todo son los más largos; :todo no incluye :semillas)")
    s = ask("  Plan [diag]: ", "diag")
    plan = Symbol(s)
    plan in planes || (println("  Plan desconocido."); return)
    llamar(A, :lanzar, plan)
    println("\n  Terminado. Usa la opción 5 para dibujar los resultados.")
end

function op_dibujar_ajuste()
    dir = joinpath(ROOT, "fit_results")
    files = isdir(dir) ? sort(filter(endswith("_octavas.csv"), readdir(dir))) : String[]
    if isempty(files)
        println("  No hay resultados en $dir (lanza antes el optimizador)."); return
    end
    for (i, f) in enumerate(files); println("  $i) $f"); end
    i = parse(Int, ask("  Número: ", "1"))
    dibujar(:plot_fit_case, joinpath(dir, files[i]))
end

# Scripts de src/scripts/: cada uno se incluye en su propio módulo (comparten nombres)
# con la raíz como carpeta de trabajo. tipo :main tiene main() que lee N de ARGS;
# tipo :script se ejecuta al incluirlo.
const SCRIPTS = [
    (nombre = "Residuo del techo, aula 016 (MC) → Resultados/MonteCarloTecho/ [lo lee el optimizador]",
     file = "scripts/mc_residuo_016.jl", tipo = :main, n = 10_000),
    (nombre = "MC del modelo acoplado JCAL + cavidad (ajuste en MC_AJUSTE) → Resultados/MonteCarloAcoplado/",
     file = "scripts/mc_acoplado.jl", tipo = :main, n = 2_000),
    (nombre = "Residuo 2 aulas + comparación con el modelo (necesita el anterior) → Resultados/MonteCarloResiduoTecho/",
     file = "scripts/mc_residuo_dos_aulas.jl", tipo = :main, n = 100_000),
    (nombre = "Espectro del aire y A total vs A materiales (Plots)",
     file = "scripts/aire_espectro.jl", tipo = :script, n = 0),
    (nombre = "Techo: residuo Eyring vs Sabine, aula 016 (Plots)",
     file = "scripts/techo_eyring_sabine.jl", tipo = :script, n = 0),
]

function correr_script(sc)
    ruta = joinpath(SRC, sc.file)
    if !isfile(ruta)
        println("  ✗ Falta el archivo: ", ruta)
        println("    Crea la carpeta src/scripts/ y copia ahí los scripts con el nombre indicado.")
        return
    end
    m = Module(:ScriptRun)
    cd(ROOT) do
        println("  (incluyendo $(sc.file) ...)")
        Base.include(m, joinpath(SRC, sc.file))
        if sc.tipo == :main
            N = parse(Int, ask("  N de muestras [$(sc.n)]: ", string(sc.n)))
            viejos = copy(ARGS)
            empty!(ARGS); push!(ARGS, string(N))
            try
                llamar(m, :main)
            finally
                empty!(ARGS); append!(ARGS, viejos)
            end
        end
    end
    println("\n  Listo. Resultados en ", joinpath(ROOT, "mc_results"), " (o la raíz del proyecto para las figuras de Plots).")
end

function op_scripts()
    println("\n  Flujo recomendado: 1 → 2 → 3 (comparación)  y luego el optimizador (opción 4 del menú principal).")
    for (i, sc) in enumerate(SCRIPTS); println("  $i) ", sc.nombre); end
    s = ask("  Número (Enter = volver): ")
    isempty(s) && return
    i = parse(Int, s)
    1 <= i <= length(SCRIPTS) || (println("  Opción no válida."); return)
    t = @elapsed correr_script(SCRIPTS[i])
    @printf("  [tiempo: %.1f s]\n", t)
end

# Menú principal
function menu_principal()
    while true
        println("\n", "="^60, "\n  SIMULADOR DE ABSORCIÓN — Biot-JCAL\n", "="^60)
        println("  1) Interfaz interactiva (GUI)")
        println("  2) Cálculo rápido por terminal (y dibujar si quieres)")
        println("  3) Comparar resultados guardados en la sesión")
        println("  4) Optimizador / ajuste conjunto")
        println("  5) Dibujar resultados de un ajuste (fit_results/)")
        println("  6) Datos y Monte Carlo (residuo del techo, aire, incertidumbre del modelo)")
        println("  q) Salir")
        op = lowercase(ask("  > "))
        try
            op == "1" ? op_gui() :
            op == "2" ? op_calculo() :
            op == "3" ? op_comparar() :
            op == "4" ? op_optimizador() :
            op == "5" ? op_dibujar_ajuste() :
            op == "6" ? op_scripts() :
            op in ("q", "salir", "exit") ? break :
            println("  Opción no válida.")
        catch e
            e isa InterruptException && rethrow()
            @error "Ha fallado la opción" exception = (e, catch_backtrace())
        end
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    menu_principal()
end
