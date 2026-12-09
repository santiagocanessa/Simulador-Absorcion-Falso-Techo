# lanzar_plan.jl: ejecuta un plan del optimizador en un proceso aparte y lo relanza si Julia se cae.
# El supervisor lanza un trabajador (--trabajo) y, si muere por un fallo nativo, lo relanza con
# REANUDAR=1 (los casos terminados se leen de <carpeta del plan>/_reanudar/). Un error normal no se reintenta.
# Variables: LANZAR_REINTENTOS (8 por defecto); las del plan (GE_*, CJ_*...) se heredan.

const APP = dirname(@__DIR__)

function trabajador(plan::Symbol)
    cd(APP)
    include(joinpath(APP, "main.jl"))
    A = Base.invokelatest(cargar, "Ajuste.jl", :Ajuste)
    Base.invokelatest(getfield(A, :lanzar), plan)
    return nothing
end

const LOGF = Ref{IO}(devnull)

function supervisor(plan::String, hilos::Int)
    mkpath(joinpath(APP, "Logs"))
    ruta = joinpath(APP, "Logs", Libc.strftime("%Y-%m-%d_%H-%M-%S", time()) * "_plan_" * plan * ".txt")
    LOGF[] = open(ruta, "a")
    println("[lanzar_plan] salida también en ", ruta)
    maxr = parse(Int, get(ENV, "LANZAR_REINTENTOS", "8"))
    exe  = Base.julia_cmd()
    for intento in 0:maxr
        env = copy(ENV)
        env["REANUDAR"] = intento == 0 ? get(ENV, "REANUDAR", "0") : "1"
        cmd = Cmd(`$exe --threads=$hilos --gcthreads=1 --project=$APP $(@__FILE__) --trabajo $plan`;
                  dir = APP, env = env)
        intento > 0 && println("\n[lanzar_plan] RELANZANDO (intento ", intento, " de ", maxr,
                               ") — se reanuda donde se quedó\n")
        flush(stdout)
        caida = false                                   # el texto indica un fallo nativo
        pp = Pipe()
        p  = run(pipeline(cmd; stdout = pp, stderr = pp); wait = false)
        close(pp.in)
        for ln in eachline(pp)
            try println(ln); flush(stdout) catch end      # la GUI puede haberse cerrado
            println(LOGF[], ln); flush(LOGF[])
            occursin(r"EXCEPTION_[A-Z_]+|signal \(\d+\)|Please submit a bug report", ln) && (caida = true)
        end
        wait(p)
        code = p.exitcode
        code == 0 && (println("[lanzar_plan] plan «", plan, "» terminado"); return 0)
        # En Windows un fallo nativo también sale con código 1: se distingue por el texto
        if !caida
            println("[lanzar_plan] el trabajador terminó con un error de Julia (código ", code, "): no se reintenta")
            return 1
        end
        println("[lanzar_plan] el trabajador murió (código ", code, ", señal ", p.termsignal,
                "): fallo nativo, probablemente el del recolector de memoria")
        flush(stdout)
    end
    println("[lanzar_plan] demasiados reintentos; se abandona")
    return 2
end

if !isempty(ARGS) && ARGS[1] == "--trabajo"
    trabajador(Symbol(ARGS[2]))
elseif !isempty(ARGS)
    hilos = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : Sys.CPU_THREADS
    exit(supervisor(ARGS[1], hilos))
else
    println("uso: julia +1.11 --project src/lanzar_plan.jl <plan> [hilos]")
end
