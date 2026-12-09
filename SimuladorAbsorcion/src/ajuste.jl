# ajuste.jl: módulo Ajuste, envoltorio del optimizador (fit_joint_v12.jl) con planes predefinidos y planes JSON.
# Lee: Resultados/Optimizador/planes/*.json y los residuos de Resultados/MonteCarloTecho/<carpeta>/.
# Escribe: Resultados/Optimizador/ajustes/fit_results_<plan>/ y Resultados/Fit/fit-<caso>-<fecha>/
# _cargar_fit lee el script como texto y quita sus líneas de ejecución suelta: no cambiar su forma en fit_joint_v12.jl.
# También lanza el FEM (Julia 1.10) sobre una carpeta de ajuste.

module Ajuste

using JSON3
import Dates

const S    = parentmodule(@__MODULE__).AbsorcionCore
const ROOT = dirname(@__DIR__)                          # raíz del proyecto

# Carpetas
const OPT_ROOT   = joinpath(ROOT, "Resultados", "Optimizador")
const PLANES_DIR = joinpath(OPT_ROOT, "planes")         # un .json por plan
const RES_DIR    = joinpath(OPT_ROOT, "ajustes")        # fit_results_<plan>/
const FIT_DIR    = joinpath(ROOT, "Resultados", "Fit")  # fit-<caso>-<fecha>/ (una por caso)
const MC_ROOT    = Ref(get(ENV, "MC_ROOT", joinpath(ROOT, "Resultados", "MonteCarloTecho")))

# Residuos Monte Carlo: una subcarpeta por residuo con residuo_techo_resumen.csv (o cualquier *resumen*.csv)
function _csv_residuo(dir::AbstractString)
    isdir(dir) || return nothing
    p = joinpath(dir, "residuo_techo_resumen.csv")
    isfile(p) && return p
    c = sort(filter(f -> endswith(lowercase(f), ".csv") && occursin("resumen", lowercase(f)), readdir(dir)))
    return isempty(c) ? nothing : joinpath(dir, first(c))
end

function residuos_disponibles()
    isdir(MC_ROOT[]) || return String[]
    return sort([d for d in readdir(MC_ROOT[])
                 if isdir(joinpath(MC_ROOT[], d)) && _csv_residuo(joinpath(MC_ROOT[], d)) !== nothing])
end

# Valores por defecto del código: la primera carpeta de residuos que haya
let r = residuos_disponibles()
    haskey(ENV, "MC_CSV") || isempty(r) || (ENV["MC_CSV"] = _csv_residuo(joinpath(MC_ROOT[], first(r))))
end

function _cargar_fit(path::AbstractString)
    isfile(path) || error("No encuentro $path. Copia fit_joint_v12.jl dentro de src/.")
    isdefined(parentmodule(@__MODULE__), :AbsorcionCore) ||
        error("AbsorcionCore no está cargado: cárgalo (AbsorcionCore.jl, que incluye cavidad_acoplada.jl) antes que Ajuste.jl.")
    src = read(path, String)
    src = replace(src, r"^const MAIN_SCRIPT[^\n]*$"m => "")
    src = replace(src, r"^include\(joinpath\(@__DIR__, MAIN_SCRIPT\)\)[^\n]*$"m => "")
    src = replace(src, r"^const S\s*=\s*(simuladorAbsorcion|AbsorcionCore)[^\n]*$"m => "")
    src = replace(src, r"^results = run_all\(RUN\)[^\n]*$"m => "")
	src = replace(src, r"^RUN == :autotest && include[^\n]*$"m => "")
    src = replace(src, r"^const OUT_DIR[^\n]*$"m =>
                       "OUT_DIR = joinpath(ROOT, \"fit_results_\" * String(RUN))")
    include_string(@__MODULE__, src, path)
end

_cargar_fit(joinpath(@__DIR__, "fit_joint_v12.jl"))
include(joinpath(@__DIR__, "autotest_fit.jl"))   # define autotest() dentro de Ajuste

# Planes predefinidos (en código)
const PLANES = [:autotest, :casobueno,:acoplado500, :geofija, :acoplado, :ancho, :pelicula, :ficha, :conjunto, :geometria, :soloaula, :ident, :diag, :semillas, :f2grid, :f2free, :pesos, :pk,
                :sets, :plenumaula, :angulos, :relajado, :tol, :perfil, :todo, :todo2]
const PLANES_FEM = [:acoplado, :ancho, :pelicula, :conjunto, :geometria, :f2grid, :f2free, :perfil, :plenumaula, :soloaula, :ident]

const GEOMS_ACOPLADO = [
    (0.895, 0.498, 0.60, 0.30),
    (0.760, 0.497, 0.35, 0.30),
    (0.741, 0.500, 0.35, 0.30),
    (0.800, 0.450, 0.35, 0.30),
]
_geom_txt(gs) = join([join(string.(g), ",") for g in gs], ";")

# Planes JSON

# Lectura de residuos desde MonteCarloTecho/<carpeta>/...resumen.csv
const COLS_RES = Dict("eyring" => 2, "sabine" => 3, "media" => 4)

function leer_residuo(carpeta::AbstractString; modo::Symbol = :ic90, columna::AbstractString = "eyring")
    p = _csv_residuo(joinpath(MC_ROOT[], carpeta))
    p === nothing && error("No hay CSV de residuo en $(joinpath(MC_ROOT[], carpeta))")
    haskey(COLS_RES, columna) || error("columna de residuo desconocida: $columna (eyring|sabine|media)")
    M = readdlm(p, ',', skipstart = 1)
    fcs = Int.(round.(Float64.(M[:, 1])))
    ix = [findfirst(==(fc), fcs) for fc in OCT_FC]
    any(isnothing, ix) && error("$p no tiene todas las octavas $(OCT_FC)")
    res = Float64.(M[ix, COLS_RES[columna]])
    tol = modo == :sigma ? Float64.(M[ix, 5]) : Float64.((M[ix, 7] .- M[ix, 6]) ./ 2)
    return (res, tol)
end

# Parámetros por nombre
const PNAME = Dict(string(PSPACE[i][1]) => i for i in 1:NP)
pidx(n) = haskey(PNAME, String(n)) ? PNAME[String(n)] :
          error("Parámetro desconocido: '$n' (válidos: ", join(sort(collect(keys(PNAME))), ", "), ")")

# Rangos base seleccionables
const BASES = Dict{String, Dict{Int, Tuple{Float64, Float64}}}(
    "phys" => PHYS_BOUNDS, "relax" => RELAX_BOUNDS, "libre" => LIBRE_BOUNDS, "ancho" => ANCHO,
    "cajaA" => CAJA_A, "cajaB" => CAJA_B, "cajaC" => CAJA_C, "cajaD" => CAJA_D,
    "fv_libre" => FV_FREE_BOUNDS, "f2fv" => F2FV_BOUNDS, "perf" => PERF_BOUNDS,
    "pspace" => Dict{Int, Tuple{Float64, Float64}}())

# Caso por defecto (todo lo que un caso puede tener)
const CASO_DEF = Dict{String, Any}(
    "nombre" => "caso",
    "libres" => String[],                       # nombres de parámetros libres
    "fijos"  => Dict{String, Any}(),            # nombre => valor (SI)
    "rangos" => Dict{String, Any}(),            # nombre => [lo, hi]
    "rangos_base" => "phys",
    "conjuntos" => ["ficha", "aula"],
    "arranques" => NSTARTS, "semilla" => 1,
    "acoplado" => false, "reaccion" => "cavity_local", "perfil" => "curve", "curva_p" => 2.0,
    "rho_mode" => "acoplada", "espesor_fibra_mm" => H_SAMPLE * 1e3,
    "pelicula" => "serie",                      # serie (estanca) | paralelo (permeable, Rf en paralelo con i w ms)
    "aula_sobre_ficha" => false,                # true: Rf y ms del aula se suman a la cara de fábrica (Rf_fab, ms_fab)
    "cara" => "pelicula",                       # pelicula (Rf, ms) | areas (placa fisurada: tau_f, b_f, m_f, t_f, k_tau, k_b, dm)
    "ficha" => Dict{String, Any}(
        "plenum_mm" => 400.0, "borde" => 0.0, "tol" => 0.20, "envolvente" => true,
        "peso_conjunto" => 0.25, "pesos_banda" => ones(6),
        "objetivos" => Dict{String, Any}(string(k) => collect(v) for (k, v) in TARGETS)),
    "aula" => Dict{String, Any}(
        "residuo" => Dict{String, Any}("carpeta" => "", "modo_tol" => "ic90", "columna" => "eyring"),
        "desplazamiento" => 0.0, "escala_tol" => 1.0, "pesos_banda" => collect(W_AULA),
        "pico_reg" => 0.3, "pico_ventana_hz" => [500.0, 630.0],
        "thmax" => Dict{String, Any}("small" => 53.0, "large" => 68.0)),
    "barrido" => Dict{String, Any}())

caso_defecto() = deepcopy(CASO_DEF)

# Fusión recursiva (b manda sobre a). Estas claves se reemplazan enteras, no se fusionan.
const REEMPLAZAR = ("objetivos", "barrido")
function fusionar(a::AbstractDict, b::AbstractDict)
    r = Dict{String, Any}(string(k) => deepcopy(v) for (k, v) in a)
    for (k, v) in b
        k = string(k)
        r[k] = (v isa AbstractDict && get(r, k, nothing) isa AbstractDict && !(k in REEMPLAZAR)) ?
               fusionar(r[k], v) : deepcopy(v)
    end
    return r
end
caso_completo(caso, g = Dict{String, Any}()) = fusionar(fusionar(CASO_DEF, g), caso)

# Rutas con puntos: "fijos.f2", "ficha.plenum_mm", "aula.pico_ventana_hz.1"
function _setpath!(d, path::AbstractString, v)
    ks = split(path, '.')
    for k in ks[1:end-1]
        d = d isa AbstractVector ? d[parse(Int, k)] : get!(d, String(k), Dict{String, Any}())
    end
    d isa AbstractVector ? (d[parse(Int, ks[end])] = v) : (d[String(ks[end])] = v)
    return d
end

# Barrido = producto cartesiano de listas de valores sobre rutas del caso
function expandir_barrido(c::Dict)
    b = c["barrido"]
    isempty(b) && return [("", c)]
    ks = collect(keys(b))
    vs = [b[k] isa AbstractVector ? collect(b[k]) : error("barrido.$k debe ser una lista") for k in ks]
    out = Tuple{String, Dict{String, Any}}[]
    for combo in Iterators.product(vs...)
        cc = deepcopy(c); cc["barrido"] = Dict{String, Any}()
        suf = ""
        for (k, v) in zip(ks, combo)
            _setpath!(cc, k, v)
            suf *= " " * String(last(split(k, '.'))) * "=" * string(v)
        end
        f = cc["fijos"]
        haskey(f, "f2") && haskey(f, "fv") && f["f2"] + f["fv"] > 0.95 && continue
        haskey(f, "d2") && haskey(f, "dA") && f["d2"] > f["dA"] && continue
        push!(out, (suf, cc))
    end
    isempty(out) && error("El barrido no genera ningún caso válido")
    return out
end

# Diccionario de caso -> tupla cfg que entiende run_config
function caso_a_cfg(c::Dict, suf::AbstractString = "")
    libres = Int[pidx(n) for n in c["libres"]]
    fijos  = Dict{Int, Float64}(pidx(k) => Float64(v) for (k, v) in c["fijos"])
    base = get(BASES, String(c["rangos_base"]), nothing)
    base === nothing && error("rangos_base desconocido: ", c["rangos_base"], " (", join(sort(collect(keys(BASES))), ", "), ")")
    bounds = Dict{Int, Tuple{Float64, Float64}}(base)
    for (k, v) in c["rangos"]
        i = pidx(k); lo, hi = Float64(v[1]), Float64(v[2])
        lo < hi || error("Rango de $k: mín ≥ máx")
        PSPACE[i][4] && lo <= 0 && error("Rango de $k: es logarítmico, el mínimo debe ser > 0")
        bounds[i] = (lo, hi)
    end
    sets = Symbol[Symbol(s) for s in c["conjuntos"]]
    isempty(sets) && error("Hace falta al menos un conjunto (ficha y/o aula)")
    all(s -> s in (:ficha, :aula), sets) || error("conjuntos: solo 'ficha' y/o 'aula'")

    fi, au = c["ficha"], c["aula"]
    objetivos = Dict{String, Vector{Float64}}(String(k) => Float64.(v) for (k, v) in fi["objetivos"])
    (:ficha in sets) && isempty(objetivos) && error("Conjunto ficha activo pero no hay curvas de ficha")
    wa = Float64.(au["pesos_banda"]); wf = Float64.(fi["pesos_banda"])
    (length(wa) == 6 && length(wf) == 6) || error("Los pesos por banda son 6 valores")
    (:aula in sets) && sum(wa) <= 0 && error("Pesos del aula: la suma debe ser > 0")
    (:ficha in sets) && sum(wf) <= 0 && error("Pesos de la ficha: la suma debe ser > 0")

    r = au["residuo"]
    residuo = if haskey(r, "valores") && r["valores"] !== nothing
        (Float64.(r["valores"]), Float64.(get(r, "tol", fill(0.05, 6))))
    elseif !isempty(String(get(r, "carpeta", "")))
        leer_residuo(String(r["carpeta"]); modo = Symbol(r["modo_tol"]), columna = String(r["columna"]))
    else
        nothing
    end

    coupled = Bool(c["acoplado"])
    if coupled
        for i in (IDA, ID2, IF2, IFV, 10)
            i in libres && !haskey(fijos, i) &&
                error("Aula acoplada: '", PSPACE[i][1], "' debe ir fijo")
        end
        c["perfil"] == "curve" || error("Aula acoplada: solo perfil 'curve'")
    end
    th = au["thmax"]; pk = au["pico_ventana_hz"]
    return mkcfg(string(get(c, "nombre", "caso"), suf);
                 free = libres, fixed = fijos, d = fi["plenum_mm"] / 1e3, edge = Float64(fi["borde"]),
                 rho = Symbol(c["rho_mode"]), sets = sets, nstarts = round(Int, c["arranques"]),
                 react = Symbol(c["reaccion"]), profile = Symbol(c["perfil"]), bounds = bounds,
                 shift = Float64(au["desplazamiento"]), waula = wa, wficha = wf,
                 seed = round(Int, c["semilla"]), tolsc = Float64(au["escala_tol"]),
                 wset = Float64(fi["peso_conjunto"]), pkreg = Float64(au["pico_reg"]),
                 curvep = Float64(c["curva_p"]), coupled = coupled,
                 residuo = residuo,
                 ficha_obj = isempty(objetivos) ? nothing : objetivos,
                 tolficha = Float64(fi["tol"]), envelope = Bool(fi["envolvente"]),
                 rooms = [(:small, Float64(th["small"])), (:large, Float64(th["large"]))],
                 pkwin = (Float64(pk[1]), Float64(pk[2])),
                 h = Float64(c["espesor_fibra_mm"]) / 1e3,
                 film = Symbol(get(c, "pelicula", "serie")),
                 sobre_ficha = Bool(get(c, "aula_sobre_ficha", false)),
                 cara = Symbol(get(c, "cara", "pelicula")))
end

function plan_a_cfgs(plan::AbstractDict)
    g = get(plan, "global", Dict{String, Any}())
    cfgs = Any[]; vistos = Set{String}()
    for caso in plan["casos"]
        for (suf, c) in expandir_barrido(caso_completo(caso, g))
            cfg = caso_a_cfg(c, suf)
            cfg.name in vistos && error("Nombre de caso repetido: ", cfg.name)
            push!(vistos, cfg.name); push!(cfgs, cfg)
        end
    end
    isempty(cfgs) && error("El plan no tiene casos")
    return cfgs
end

validar_plan(plan::AbstractDict) = [c.name for c in plan_a_cfgs(plan)]

# E/S de planes
_plain(x::JSON3.Object) = Dict{String, Any}(string(k) => _plain(v) for (k, v) in x)
_plain(x::JSON3.Array)  = Any[_plain(v) for v in x]
_plain(x) = x

leer_json(path) = _plain(JSON3.read(read(path, String)))
_json_path(nombre) = joinpath(PLANES_DIR, String(nombre) * ".json")
planes_guardados() = isdir(PLANES_DIR) ?
    sort([splitext(f)[1] for f in readdir(PLANES_DIR) if endswith(f, ".json")]) : String[]
leer_plan(nombre) = leer_json(_json_path(nombre))

function guardar_json(path, plan)
    mkpath(dirname(path))
    open(path, "w") do io
        JSON3.pretty(io, plan)
    end
end
function guardar_plan(nombre::AbstractString, plan::AbstractDict)
    occursin(r"^[A-Za-z0-9_\-]+$", nombre) ||
        error("Nombre de plan inválido (solo letras, números, _ y -)")
    Symbol(nombre) in PLANES && error("'$nombre' es un plan predefinido; usa otro nombre")
    guardar_json(_json_path(nombre), plan)
    return _json_path(nombre)
end
borrar_plan(nombre) = (p = _json_path(nombre); isfile(p) && rm(p))

lista_planes() = vcat(String.(PLANES), planes_guardados())

# Carpetas de resultados
_carpeta(plan::Symbol, sufijo::AbstractString = "") =
    joinpath(RES_DIR, "fit_results_" * String(plan) * sufijo)

# Copia cada caso a Resultados/Fit/fit-<caso>-<fecha>/; _layer.csv es la capa exacta (rho, K, h, Rf, ms) que lee el FEM
function guardar_fit(summary, dir::AbstractString, plan::Symbol)
    stamp = Dates.format(Dates.now(), "yyyy-mm-dd_HHMMSS")
    carpetas = String[]
    indice = Vector{Any}[]
    for (n, m) in summary
        out = joinpath(FIT_DIR, "fit-" * m.slug * "-" * stamp)
        mkpath(out)
        for suf in ("_ficha_octavas.csv", "_octavas.csv", "_tercios.csv", "_layer.csv", "_zs.csv")
            f = joinpath(dir, m.slug * suf)
            isfile(f) && cp(f, joinpath(out, m.slug * suf); force = true)
        end
        pn = collect(keys(m.par))
        write_csv(joinpath(out, "parametros.csv"),
                  vcat(["caso", "plan", "perdida", "arranques_eq", "arranques"], string.(pn)),
                  [vcat(Any[n, string(plan), m.loss, m.ngood, m.nruns], Any[m.par[q] for q in pn])])
        bn = collect(keys(m.bands[1]))
        write_csv(joinpath(out, "bandas.csv"), string.(bn), [Any[b[q] for q in bn] for b in m.bands])
        isempty(m.disp) || write_csv(joinpath(out, "dispersion.csv"),
            ["parametro", "min", "max", "rango_lo", "rango_hi", "spread_rel", "poco_identificable"],
            [Any[q.param, q.vmin, q.vmax, q.lo, q.hi, q.spread, q.flag] for q in m.disp])
        isfile(joinpath(dir, "plan.json")) && cp(joinpath(dir, "plan.json"), joinpath(out, "plan.json"); force = true)
        push!(carpetas, out)
        push!(indice, Any[m.slug, out, n])
    end
    # índice para que el FEM copie sus resultados a la carpeta Fit de cada caso
    write_csv(joinpath(dir, "fit_carpetas.csv"), ["slug", "carpeta", "caso"], indice)
    println("\nFit guardado en $(FIT_DIR) (", length(carpetas), " carpetas fit-<caso>-", stamp, ")")
    return carpetas
end

# Copia los resultados FEM de cada caso a su carpeta Fit: <Fit>/fem/ y <Fit>/fem/octavas/
function _filtrar_csv(src, dst, caso)
    isfile(src) || return
    ls = readlines(src)
    isempty(ls) && return
    key = "\"" * caso * "\","
    open(dst, "w") do io
        println(io, ls[1])
        for l in ls[2:end]
            startswith(l, key) && println(io, l)
        end
    end
end

function copiar_fem_a_fit(dir::AbstractString)
    idx = joinpath(dir, "fit_carpetas.csv")
    isfile(idx) || return 0
    M, _ = readdlm(idx, ','; header = true)
    n = 0
    for r in 1:size(M, 1)
        slug, dest, caso = String(M[r, 1]), String(M[r, 2]), String(M[r, 3])
        src = joinpath(dir, "fem", slug)
        (isdir(src) && isdir(dest)) || continue
        fdest = joinpath(dest, "fem")
        cp(src, fdest; force = true)
        for nm in ("fem_resumen.csv", "fem_delta.csv")
            _filtrar_csv(joinpath(dir, "fem", nm), joinpath(fdest, nm), caso)
        end
        oct = joinpath(dir, "fem", "octavas")
        if isdir(oct)
            mkpath(joinpath(fdest, "octavas"))
            for suf in ("_octavas.png", "_octavas.pdf", "_curvas.png", "_curvas.pdf",
                        "_validacion.png", "_validacion.pdf", "_tabla.tex")
                f = joinpath(oct, slug * suf)
                isfile(f) && cp(f, joinpath(fdest, "octavas", slug * suf); force = true)
            end
        end
        n += 1
    end
    n > 0 && println("  FEM copiado a Resultados/Fit para $n casos")
    return n
end

# Lanzar
function lanzar(plan::Symbol = :f2grid; dir::AbstractString = _carpeta(plan),
                geoms = GEOMS_ACOPLADO)
    global OUT_DIR = dir
    plan == :autotest && return autotest(; dir = dir)
    summary = nothing
    if plan in PLANES
        if plan == :acoplado && isempty(get(ENV, "GEOM", ""))
            summary = withenv("GEOM" => _geom_txt(geoms)) do
                run_all(plan)
            end
        else
            summary = run_all(plan)
        end
    else
        isfile(_json_path(plan)) || error("Plan desconocido: $plan")
        p = leer_plan(plan)
        PLAN_CFGS[plan] = () -> plan_a_cfgs(p)
        PLAN_CFGS[plan]()                           # valida antes de crear carpetas
        mkpath(dir)
        guardar_json(joinpath(dir, "plan.json"), p) # copia del plan usado
        summary = run_all(plan)
    end
    try
        guardar_fit(summary, dir, plan)
    catch e
        @warn "No se pudo guardar en Resultados/Fit" exception = e
    end
    return summary
end

# El FEM necesita fem_entrada.csv y, por cada caso, su capa (_layer.csv)
function fem_listo(dir::AbstractString)
    isdir(dir) && isfile(joinpath(dir, "fem_entrada.csv")) &&
        any(f -> endswith(f, "_layer.csv"), readdir(dir))
end
fem_listo(plan::Symbol) = fem_listo(_carpeta(plan))

# Julia 1.10 para el FEM
_existe(p) = try isfile(p) catch; false end
_ls(d)     = try readdir(d) catch; String[] end

const FEM_JULIA_CHANNEL  = get(ENV, "FEM_JULIA_CHANNEL", "1.10")
const FEM_SCRIPT         = joinpath(ROOT, "src", "modos", "fem.jl")
const FEM_OCTAVAS_SCRIPT = joinpath(ROOT, "src", "modos", "fem_octavas.jl")

function _fem_julia()
    exe_name = Sys.iswindows() ? "julia.exe" : "julia"
    ch = FEM_JULIA_CHANNEL
    ex = get(ENV, "FEM_JULIA_EXE", "")
    !isempty(ex) && _existe(ex) && return Cmd([ex])
    base = joinpath(homedir(), ".julia", "juliaup")
    for d in reverse(sort(filter(n -> startswith(n, "julia-$ch"), _ls(base))))
        p = joinpath(base, d, "bin", exe_name)
        _existe(p) && return Cmd([p])
    end
    if Sys.iswindows()
        la = get(ENV, "LOCALAPPDATA", "")
        base = joinpath(la, "Programs")
        for d in reverse(sort(filter(n -> startswith(n, "Julia-$ch"), _ls(base))))
            p = joinpath(base, d, "bin", exe_name)
            _existe(p) && return Cmd([p])
        end
        @warn "No encuentro julia $ch en disco; intento `cmd /c julia +$ch`."
        return Cmd(["cmd", "/c", "julia", "+$ch"])
    end
    error("No encuentro Julia $ch. Define ENV[\"FEM_JULIA_EXE\"] con la ruta a julia.")
end

function _fem_project()
    d = dirname(FEM_SCRIPT)
    return isfile(joinpath(d, "Project.toml")) ? d : ROOT
end

function _correr(cmd::Cmd)
    println("  ", cmd)
    proc = open(pipeline(cmd; stderr = stdout), "r")
    for l in eachline(proc)
        println(l)
    end
    wait(proc)
    return proc.exitcode == 0
end

# Saber si la carpeta se ajustó con cavidad acoplada (plan.json si existe; si no, por el nombre)
function _plan_acoplado(dir::AbstractString)
    f = joinpath(dir, "plan.json")
    isfile(f) && return any(c -> c.coupled, plan_a_cfgs(leer_json(f)))
    return occursin(r"acoplado|ancho|casobueno", basename(dir))
end

# FEM
function lanzar_fem_dir(dir::AbstractString; top::Integer = 3, rank::AbstractString = "suma",
                        bandas::AbstractString = "250,500", todas::Bool = false,
                        fmax::Real = 2900, hilos::Integer = Threads.nthreads(),
                        extra::Vector{String} = String[])
    isfile(FEM_SCRIPT) || error("No encuentro $FEM_SCRIPT")
    fem_listo(dir) || error("$dir no tiene fem_entrada.csv / *_layer.csv. " *
                            "Ejecuta antes el optimizador (si la carpeta es antigua tiene *_zs.csv: " *
                            "reajusta, porque el FEM ahora lee la capa ρ-K).")
    extra = copy(extra)
    if _plan_acoplado(dir)
        if !("--mirror" in extra)
            push!(extra, "--mirror"); println("  (plan acoplado: añado --mirror)")
        end
        if !("--rad" in extra)
            push!(extra, "--rad", "floquet"); println("  (plan acoplado: añado --rad floquet)")
        end
    end
    args = String["--fit", String(dir), "--top", string(top), "--rank", String(rank),
                  "--bandas", String(bandas)]
    todas && push!(args, "--todas", "--fmax", string(fmax))
    append!(args, extra)
    julia = _fem_julia()
    proj  = _fem_project()
    cmd = Cmd(`$julia --project=$proj -t $hilos $FEM_SCRIPT $args`;
              dir = dirname(FEM_SCRIPT), ignorestatus = true)
    println("FEM (Julia $FEM_JULIA_CHANNEL, proyecto $proj):")
    ok = _correr(cmd)
    println(ok ? "FEM terminado correctamente." : "FEM terminó con error.")
    if ok
        try
            copiar_fem_a_fit(dir)
        catch e
            @warn "No se pudo copiar el FEM a Resultados/Fit" exception = e
        end
    end
    return ok
end

lanzar_fem(plan::Symbol = :f2grid; kw...) = lanzar_fem_dir(_carpeta(plan); kw...)

function lanzar_octavas(dir::AbstractString)
    isfile(FEM_OCTAVAS_SCRIPT) || error("No encuentro $FEM_OCTAVAS_SCRIPT")
    julia = _fem_julia()
    proj  = _fem_project()
    cmd = Cmd(`$julia --project=$proj $FEM_OCTAVAS_SCRIPT $(String(dir))`;
              dir = dirname(FEM_OCTAVAS_SCRIPT), ignorestatus = true)
    println("Gráficas por octavas:")
    ok = _correr(cmd)
    println(ok ? "Gráficas terminadas." : "fem_octavas.jl terminó con error.")
    if ok
        try
            copiar_fem_a_fit(dir)
        catch e
            @warn "No se pudo copiar el FEM a Resultados/Fit" exception = e
        end
    end
    return ok
end

# Ciclo ajuste -> FEM -> corrección -> reajuste
function _error_rel(dir::AbstractString, bandas::AbstractString)
    path = joinpath(dir, "fem", "fem_resumen.csv")
    isfile(path) || return NaN
    M, hdr = readdlm(path, ','; header = true)
    ix = Dict(strip(string(h)) => i for (i, h) in enumerate(vec(hdr)))
    bs = [parse(Int, strip(s)) for s in split(bandas, ',')]
    peor = Dict{String,Float64}()
    for r in 1:size(M, 1)
        Int(M[r, ix["banda_parcial"]]) == 1 && continue
        Int(M[r, ix["fc_Hz"]]) in bs || continue
        c = String(M[r, ix["caso"]])
        e = abs(Float64(M[r, ix["err_fem"]])) / Float64(M[r, ix["residuo"]])
        peor[c] = max(get(peor, c, 0.0), e)
    end
    isempty(peor) && return NaN
    for (c, e) in sort(collect(peor); by = last)
        @printf("    %-44s error relativo máx. = %.1f %%\n", first(c, 44), 100e)
    end
    return minimum(values(peor))
end

function lanzar_ciclo(plan::Symbol = :f2grid; top::Integer = 3, vueltas::Integer = 3,
                      rank::AbstractString = "suma", bandas::AbstractString = "250,500,1000",
                      hilos::Integer = Threads.nthreads(),
                      tol::Real = 0.12, amort::Real = 1.0,
                      extra::Vector{String} = String[])
    set_fem_delta!("")
    CASE_ONLY[] = String[]
    dir = _carpeta(plan)
    resumen = lanzar(plan; dir = dir)
    for v in 0:vueltas-1
        println("\n", "="^70, "\nCICLO ", v + 1, "/", vueltas, ": FEM en ", basename(dir))
        ok = lanzar_fem_dir(dir; top = (v == 0 ? top : 0), rank = rank,
                            bandas = bandas, hilos = hilos, extra = extra)
        ok || (println("El FEM falló; se detiene el ciclo."); break)

        e = _error_rel(dir, bandas)
        println("  Mejor caso: error relativo máx. del FEM vs residuo = ",
                round(100e, digits = 1), " %  (objetivo < ", round(100tol, digits = 1), " %)")
        (isfinite(e) && e < tol) && (println("Objetivo alcanzado."); break)
        v == vueltas - 1 && break

        n = set_fem_delta!(joinpath(dir, "fem", "fem_delta.csv"); amort = amort)
        n == 0 && (println("Sin corrección disponible; fin del ciclo."); break)
        CASE_ONLY[] = collect(keys(FEM_DELTA_TABLE))
        dir = _carpeta(plan, "_fem" * string(v + 1))
        println("\nReajustando $n casos con el objetivo corregido (−delta FEM) → ", basename(dir))
        resumen = lanzar(plan; dir = dir)
    end
    set_fem_delta!("")
    CASE_ONLY[] = String[]
    return resumen
end

function lanzar_y_fem(plan::Symbol = :f2grid; top::Integer = 3,
                      hilos::Integer = Threads.nthreads())
    resumen = lanzar(plan)
    ok = lanzar_fem(plan; top = top, hilos = hilos)
    return resumen, ok
end

end
