# mc_acoplado.jl: Monte Carlo del modelo acoplado (JCAL + cavidad 2D) alrededor de un caso del optimizador.
# Modos: mc (N muestras), check (caso fijo; debe coincidir con los ea_* del optimizador), barrido (de dA), ajustes (lista carpetas).
# Lee: el JSON de la GUI, parametros_ajustes.csv/resumen_ajustes.csv de la carpeta de ajuste y el residuo de
# Resultados/MonteCarloTecho/<carpeta>/. Escribe: Resultados/MonteCarloAcoplado/<carpeta>/ (clave "salida" del JSON).
# Variables (sin JSON): MC_AJUSTE, MC_CASO (vacío = primera fila, la de menor pérdida, no el caso final),
# MC_AJUSTES_DIR, MC_RESIDUO_DIR, MC_CONV, MC_RES, MC_FORMULA, FIT_RULE.

using Distributions, QuasiMonteCarlo, Statistics, StatsBase, Random
using DelimitedFiles, Printf, JSON3

# Parámetros desde la GUI: primer argumento que acabe en .json
const PARAMS = let a = filter(s -> endswith(lowercase(s), ".json"), ARGS)
    d = Dict{String, Any}()
    if !isempty(a)
        for (k, v) in JSON3.read(read(first(a), String))
            d[string(k)] = v isa JSON3.Array ? collect(v) : v
        end
    end
    d
end
par(k, def) = haskey(PARAMS, k) ? PARAMS[k] : def

# Prefijo de los archivos de salida
const PRE = String(par("nombre", ""))
ruta(dir, fn) = joinpath(dir, isempty(PRE) ? fn : PRE * "_" * fn)

# Carpeta del modelo: la que contiene AbsorcionCore.jl, cavidad_acoplada.jl y double_porosity.jl
const DIR_MODELO = let cands = String[]
    md = String(par("modelo_dir", ""))
    isempty(md) || push!(cands, md)
    haskey(ENV, "MC_MODELO_DIR") && push!(cands, ENV["MC_MODELO_DIR"])
    append!(cands, [@__DIR__, normpath(joinpath(@__DIR__, "..")),
                    normpath(joinpath(@__DIR__, "..", "..")),
                    normpath(joinpath(@__DIR__, "..", "modelo"))])
    i = findfirst(d -> all(isfile(joinpath(d, f)) for f in
                  ("AbsorcionCore.jl", "cavidad_acoplada.jl", "double_porosity.jl")), cands)
    i === nothing && error("No encuentro AbsorcionCore.jl / cavidad_acoplada.jl / double_porosity.jl. " *
                           "Buscado en: " * join(cands, " | ") * ". Indica «Carpeta del modelo» en la GUI.")
    abspath(cands[i])       # include() resolvería una ruta relativa desde src/scripts
end
include(joinpath(DIR_MODELO, "AbsorcionCore.jl"))
using .AbsorcionCore
# Usar el CavAc que ya carga AbsorcionCore: con otro include habría dos CavAc y la caché no reconocería sus Layer
const CavAc = AbsorcionCore.CavAc

# Bandas y rejilla
# 125-200 Hz se evalúan para ver los graves (ahí el modelo no vale: campo no difuso); el pico se busca en 250-2000 Hz
const BANDS3     = [125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600, 2000,
                    2500, 3150, 4000]                       # tercios de octava
const BANDS_OCT  = [125, 250, 500, 1000, 2000, 4000]        # octavas (octava = media de sus 3 tercios)
const PK_WINDOW  = (500.0, 630.0)                           # ventana del pico del T30

# Residuo del aula: se lee del Monte Carlo del residuo (nominal_<fórmula>, p05, p95)
const RAIZ_APP = normpath(joinpath(@__DIR__, "..", ".."))
primera_existente(cands...) = (i = findfirst(isdir, collect(cands)); i === nothing ? last(cands) : cands[i])
const RESIDUO_DIR_DEF = get(ENV, "MC_RESIDUO_DIR", primera_existente(
    raw"C:\Users\marti\OneDrive\Escritorio\SimuladorAbsorcion\SimuladorAbsorcionFalsoTecho\PruebasMenuGrafico\Resultados\MonteCarloTecho\MonteCarloTecho_2026-11-16_20-13-08",
    joinpath(RAIZ_APP, "Resultados", "MonteCarloTecho", "MonteCarloTecho_2026-11-16_20-29-07")))

function carpeta_residuo_reciente(def)
    haskey(ENV, "MC_RESIDUO_DIR") && return def
    root = dirname(def)
    isdir(root) || return def
    subs = sort(filter(d -> isdir(joinpath(root, d)) && startswith(d, "MonteCarloTecho_"), readdir(root)); rev = true)
    return isempty(subs) ? def : joinpath(root, first(subs))
end

const RESIDUO_DIR  = String(par("residuo_dir", carpeta_residuo_reciente(RESIDUO_DIR_DEF)))
const RESIDUO_BASE = String(par("residuo_base", get(ENV, "MC_RESIDUO_BASE", "mc_residuo_016_residuo_techo")))
const FORMULA_RESIDUO = lowercase(String(par("formula_residuo", get(ENV, "MC_FORMULA", "eyring"))))

# Valores de reserva (los antiguos) si no se encuentran los CSV
const RESIDUO_OCT_FALLBACK = [0.257, 0.316, 0.499, 0.397, 0.312, 0.279]
const TOL_OCT_FALLBACK     = [0.154, 0.065, 0.064, 0.070, 0.078, 0.082]

function buscar_archivo(dir, nombre)
    isdir(dir) || return nothing
    objetivo = lowercase(nombre * ".csv")
    for (root, _, files) in walkdir(dir)
        for fn in sort(files)
            lowercase(fn) == objetivo && return joinpath(root, fn)
        end
    end
    return nothing
end

function leer_residuo(path, fcs)
    M, hdr = readdlm(path, ','; header = true)
    cols = lowercase.(strip.(string.(vec(hdr))))
    function ic(n...)
        for x in n
            i = findfirst(==(x), cols)
            i === nothing || return i
        end
        error("falta la columna '$(first(n))' en $path (hay: $(join(cols, ", ")))")
    end
    ifc  = ic("fc_hz")
    inom = ic("nominal_" * FORMULA_RESIDUO, "nominal_eyring", "nominal")
    i05, i95 = ic("p05"), ic("p95")
    nom = Float64[]; q05 = Float64[]; q95 = Float64[]
    for fc in fcs
        r = findfirst(i -> abs(Float64(M[i, ifc]) - fc) < 0.5, axes(M, 1))
        r === nothing && error("la banda $fc Hz no está en $path")
        push!(nom, Float64(M[r, inom])); push!(q05, Float64(M[r, i05])); push!(q95, Float64(M[r, i95]))
    end
    println("  residuo leído de «", cols[inom], "» en ", basename(path))
    return (nom = nom, q05 = q05, q95 = q95, col = cols[inom])
end

# Nombre de la fórmula escrito en la columna formula
function formula_de(path)
    path === nothing && return "desconocida"
    M, hdr = readdlm(path, ','; header = true)
    cols = lowercase.(strip.(string.(vec(hdr))))
    i = findfirst(==("formula"), cols)
    return i === nothing ? "desconocida" : String(strip(string(M[1, i])))
end

function cargar_residuo()
    fo = buscar_archivo(RESIDUO_DIR, RESIDUO_BASE * "_resumen")
    ft = buscar_archivo(RESIDUO_DIR, RESIDUO_BASE * "_tercios")
    oct = nothing; terc = nothing; formula = "reserva"
    if fo !== nothing
        oct = leer_residuo(fo, BANDS_OCT)
        formula = startswith(oct.col, "nominal_") ? oct.col[length("nominal_")+1:end] : formula_de(fo)
    else
        @warn "No encuentro $(RESIDUO_BASE)_resumen.csv en $RESIDUO_DIR; uso valores de reserva en octavas"
        oct = (nom = RESIDUO_OCT_FALLBACK, q05 = RESIDUO_OCT_FALLBACK .- TOL_OCT_FALLBACK,
               q95 = RESIDUO_OCT_FALLBACK .+ TOL_OCT_FALLBACK, col = "reserva")
    end
    if ft !== nothing
        terc = leer_residuo(ft, BANDS3)
    else
        @warn "No encuentro $(RESIDUO_BASE)_tercios.csv en $RESIDUO_DIR; sin residuo por tercios"
        n = fill(NaN, length(BANDS3))
        terc = (nom = n, q05 = n, q95 = n, col = "ninguna")
    end
    return (oct = oct, terc = terc, fuente_oct = fo, fuente_terc = ft, formula = formula)
end

const RES_AULA    = cargar_residuo()
const FORMULA_USADA = RES_AULA.formula
const RESIDUO_OCT = RES_AULA.oct.nom
const RESIDUO_Q05 = RES_AULA.oct.q05
const RESIDUO_Q95 = RES_AULA.oct.q95
const RESIDUO_3   = RES_AULA.terc.nom
const RESIDUO_3_Q05 = RES_AULA.terc.q05
const RESIDUO_3_Q95 = RES_AULA.terc.q95

# Rejilla logarítmica (convención :fino)
const PTS_OCT = 24
const F_MC = let f = 100.0 .* 2.0 .^ ((0:(PTS_OCT * 6)) ./ PTS_OCT)
    f[f .<= 5700.0]
end

# Parámetros fijos
const AIR       = AbsorcionCore.air_properties(21.5, 93700.0)    # aula 016 (Valladolid), medida
const LP        = 0.4        # semiperiodo de celda [m] (LP_CELDA del optimizador)
const CURVE_P   = 2.0        # exponente del perfil curvo
const TH0       = 45.0       # ángulos por defecto (solo objetivo ponderado)
const SIG_TH    = 16.0
const TH_MIN    = 30.0
const TH_MAXS   = (53.0,)    # el optimizador solo usa el aula pequeña (DEFAULT_ROOMS)
const RHO_S       = 2500.0   # densidad del esqueleto: rho1 = (1 - phi) rho_s, como rho_mode = :acoplada
const RHO_PINTURA = 1400.0   # kg/m^3: la repintura dm engrosa la piel en dm/rho

# Resolución modal y cuadratura: las mismas que el optimizador
const FIT_RULE = Symbol(get(ENV, "FIT_RULE", "gauss"))
FIT_RULE in (:gauss, :trapecio) || error("FIT_RULE debe ser gauss o trapecio")
const CC_FAST  = (M = parse(Int, get(ENV, "CC_FAST_M", "32")),
                  N = parse(Int, get(ENV, "CC_FAST_N", "24")), nc = 24)
const CC_FULL  = (M = parse(Int, get(ENV, "CC_FULL_M", "52")),
                  N = parse(Int, get(ENV, "CC_FULL_N", "36")), nc = 48)
const RES_SETS = (fast = CC_FAST, full = CC_FULL)
const QUAD_FAST = (rule = FIT_RULE, pnpan = parse(Int, get(ENV, "FIT_PNPAN", "12")),
                   wnpan = parse(Int, get(ENV, "FIT_WNPAN", "8")), order = 4, dthp = 2.0, dth = 2.0)
const QUAD_FULL = (rule = FIT_RULE, pnpan = parse(Int, get(ENV, "FULL_PNPAN", "22")),
                   wnpan = 8, order = 4, dthp = 1.0, dth = 1.0)
quad_de(res) = res == CC_FULL ? QUAD_FULL : QUAD_FAST

const CONV = Symbol(par("conv", get(ENV, "MC_CONV", "ajuste")))
const RES  = RES_SETS[Symbol(par("res", get(ENV, "MC_RES", "full")))]

# Incertidumbre de entrada
const REL_DEF = (h = 0.10, sigma = 0.60, phi = 0.032, alpha = 0.125, lambda = 0.30,
                 rL = 0.50, rK = 0.50, ms = 0.38,
                 tau = 0.08, b_cara = 0.08, m_cara = 0.08,
                 dA = 0.0, d2 = 0.0, fv = 0.0, f2 = 0.0,
                 th0 = 0.0, sig_th = 0.0, th_min = 0.0)

const VARY_ANGLES = par("vary_angles", false) === true    # compatibilidad con JSON antiguos

# u_<parámetro> del JSON
function rel_de(k::Symbol)
    s = "u_" * string(k)
    haskey(PARAMS, s) && return max(Float64(PARAMS[s]), 0.0)
    k in (:th0, :sig_th, :th_min) && return VARY_ANGLES ? 0.20 : 0.0
    return Float64(get(REL_DEF, k, 0.0))
end

const CENTRO = (h = 15e-3, sigma = 2500.0, phi = 0.92, alpha = 1.6, lambda = 36e-6,
                rL = 2.0, rK = 1.0, ms = 0.065, d2 = 0.50, dA = 0.90, fv = 0.10, f2 = 0.45)
const REF_RAPIDO = [0.351, 0.456, 0.418, 0.341, 0.285]
const REF_FEM = [0.3607, 0.4558, 0.4265]
const REF_BANDAS = [250, 500, 1000, 2000, 4000]          # bandas de REF_RAPIDO y REF_FEM
ref_rapido(fc) = (i = findfirst(==(fc), REF_BANDAS); i === nothing ? NaN : REF_RAPIDO[i])

const CENTRO_ACT = Ref{NamedTuple}(CENTRO)
const FIJOS      = Ref{NamedTuple}(NamedTuple())     # parámetros fijos extra (Rf, dloss, película, Ext...)

# Parámetros que no se muestrean
function base_fija()
    c = CENTRO_ACT[]
    get(FIJOS[], :tau, 0.0) > 0 && (c = Base.structdiff(c, (ms = 0.0,)))
    return merge(c, FIJOS[])
end

# Priors Uniform(c(1 - u), c(1 + u)) con u = rel_de(parámetro)
function priors_desde(c, fijos = NamedTuple())
    pr = Pair{Symbol, Any}[]
    function add!(k, x; lo = -Inf, hi = Inf)
        r = rel_de(k)
        (r > 0 && x > 0) || return
        a = max(x * (1 - r), lo); b = min(x * (1 + r), hi)
        a < b && push!(pr, k => Uniform(a, b))
    end
    cara = get(fijos, :tau, 0.0) > 0
    add!(:h, c.h); add!(:sigma, c.sigma)
    add!(:phi, c.phi; hi = 0.99)
    add!(:alpha, c.alpha; lo = 1.0)                    # alpha_inf >= 1
    add!(:lambda, c.lambda); add!(:rL, c.rL); add!(:rK, c.rK)
    cara || add!(:ms, c.ms)
    for k in (:dA, :d2, :fv, :f2)
        add!(k, Float64(getfield(c, k)))
    end
    if cara
        add!(:tau, Float64(fijos.tau); lo = 0.05, hi = 0.95)
        add!(:b_cara, Float64(get(fijos, :b_cara, 20e-6)))
        add!(:m_cara, Float64(get(fijos, :m_cara, 0.05)))
    end
    for (k, d0) in ((:th0, TH0), (:sig_th, SIG_TH), (:th_min, TH_MIN))
        add!(k, Float64(get(fijos, k, d0)))
    end
    isempty(pr) && error("Todas las incertidumbres son 0: no hay nada que muestrear (revisa u_*).")
    return (; pr...)
end

priors_activos() = priors_desde(CENTRO_ACT[], FIJOS[])

function describir_priors(pr)
    println("\nParámetros inciertos (Uniform), unidades SI:")
    @printf("  %-8s %-13s %-13s %-13s %s\n", "param", "mínimo", "centro", "máximo", "± %")
    for k in keys(pr)
        d = pr[k]
        @printf("  %-8s %-13.5g %-13.5g %-13.5g %.1f\n", string(k), minimum(d), mean(d), maximum(d),
                100 * (maximum(d) - minimum(d)) / (2 * mean(d)))
    end
    fijos = [string(k) for k in keys(base_fija()) if !(k in keys(pr))]
    println("  Fijos: ", join(fijos, ", "))
end

# Lectura de ajustes del optimizador
const AJUSTES_DIR_DEF = get(ENV, "MC_AJUSTES_DIR", primera_existente(
    raw"C:\Users\marti\OneDrive\Escritorio\SimuladorAbsorcion\SimuladorAbsorcionFalsoTecho\PruebasMenuGrafico\Resultados\Optimizador\ajustes",
    joinpath(RAIZ_APP, "Resultados", "Optimizador", "ajustes")))
const AJUSTES_DIR = String(par("ajustes_dir", AJUSTES_DIR_DEF))

# Nombres reconocidos (sin distinguir mayúsculas). Unidades SI salvo `wn` (mm).
const CLAVES = let ks = (:h, :sigma, :phi, :alpha, :lambda, :rL, :rK, :ms, :dA, :d2, :fv, :f2,
                         :Rf, :dloss, :film_par, :tau, :b_cara, :t_cara, :m_cara,
                         :Rc, :mc, :wn, :PA, :Re, :me, :frame,
                         :rho1, :young, :poisson, :eta_s, :th0, :sig_th, :th_min)
    Dict(lowercase(string(k)) => k for k in ks)
end

# Lee pares clave/valor ("clave,valor", "clave = valor", "clave": valor) o cabecera + fila de datos
function leer_pares(path)
    d = Dict{Symbol, Float64}()
    lines = filter(!isempty, strip.(readlines(path)))
    tok(l) = strip.(split(l, r"[,;=\t:]"))
    num(s) = tryparse(Float64, replace(replace(String(s), "\"" => ""), ' ' => ""))
    clave(s) = get(CLAVES, lowercase(strip(String(s), ['"', ' '])), nothing)
    for l in lines
        t = tok(l); length(t) >= 2 || continue
        k = clave(t[1]); k === nothing && continue
        v = nothing
        for s in t[2:end]
            v = num(s); v === nothing || break
        end
        v === nothing || (d[k] = v)
    end
    if isempty(d) && length(lines) >= 2
        h = tok(lines[1]); r = tok(lines[end])
        if length(h) == length(r)
            for (a, b) in zip(h, r)
                k = clave(a); v = num(b)
                (k !== nothing && v !== nothing) && (d[k] = v)
            end
        end
    end
    return d
end

function normalizar_unidades!(d)
    haskey(d, :h)      && d[:h] > 0.5      && (d[:h] *= 1e-3)        # mm -> m
    haskey(d, :lambda) && d[:lambda] > 1e-3 && (d[:lambda] *= 1e-6)  # um -> m
    haskey(d, :ms)     && d[:ms] > 1.0     && (d[:ms] *= 1e-3)       # g/m^2 -> kg/m^2
    for k in (:dA, :d2)
        haskey(d, k) && d[k] > 5.0 && (d[k] *= 1e-3)                 # mm -> m
    end
    return d
end

# Divide una línea CSV respetando comillas
function csv_campos(l)
    out = String[]; buf = IOBuffer(); q = false
    for c in l
        if c == '"';            q = !q
        elseif c == ',' && !q;  push!(out, String(take!(buf)))
        else;                   print(buf, c)
        end
    end
    push!(out, String(take!(buf)))
    return String.(strip.(out))
end

# Tabla de casos del optimizador
function leer_tabla_casos(path, caso)
    lines = filter(!isempty, strip.(readlines(path)))
    length(lines) >= 2 || return nothing
    h = lowercase.(csv_campos(lstrip(lines[1], '\ufeff')))
    ic = findfirst(==("caso"), h)
    ic === nothing && return nothing
    filas = filter(f -> length(f) == length(h), [csv_campos(l) for l in lines[2:end]])
    isempty(filas) && return nothing
    r = isempty(caso) ? 1 :
        (i = findfirst(f -> lowercase(f[ic]) == lowercase(caso), filas);
         i !== nothing ? i :
         tryparse(Int, caso) !== nothing ? clamp(parse(Int, caso), 1, length(filas)) :
         findfirst(f -> occursin(lowercase(caso), lowercase(f[ic])), filas))
    r === nothing && error("el caso «$caso» no está en $path")
    return Dict(zip(h, filas[r]))
end

function caso_a_dict(t)
    function num(k)
        s = get(t, k, nothing); s === nothing && return nothing
        v = tryparse(Float64, s)
        return (v === nothing || !isfinite(v)) ? nothing : v
    end
    d = Dict{Symbol, Float64}()
    put!(k, v, f = 1.0) = v === nothing || (d[k] = v * f)
    sg, lam, lamp, k0p = num("sigma"), num("lambda_um"), num("lambdap_um"), num("k0p_e10")
    put!(:sigma, sg); put!(:phi, num("phi")); put!(:alpha, num("alpha_inf"))
    put!(:lambda, lam, 1e-6)
    (lam !== nothing && lamp !== nothing) && (d[:rL] = lamp / lam)
    (k0p !== nothing && sg !== nothing)   && (d[:rK] = k0p * 1e-10 * sg / AIR.eta)
    put!(:young, num("e_mpa"), 1e6)
    put!(:h, num("h_mm"), 1e-3)                       # espesor del ajuste (plan :ficha lo varía)
    # rho1 no se importa: se recalcula como (1 - phi) rho_s en capa_losa (rho_mode = :acoplada)

    if haskey(t, "cara")
        if lowercase(t["cara"]) == "areas"
            kt = something(num("k_tau"), 1.0)
            kb = something(num("k_b"), 1.0)
            dm = something(num("dm_g"), 0.0) * 1e-3                  # kg/m^2
            tf = something(num("t_f_mm"), 2.0) * 1e-3                # m
            tau_f, bf, mf = num("tau_f"), num("b_f_um"), num("m_f_g")
            tau_f !== nothing && (d[:tau]    = tau_f * kt)                 # fracción abierta tras repintar
            bf !== nothing && (d[:b_cara] = bf * 1e-6 * kb)          # anchura de rendija tras repintar
            d[:t_cara] = tf + dm / RHO_PINTURA
            mf !== nothing && (d[:m_cara] = mf * 1e-3 + dm)          # piel + masa añadida
        else
            put!(:Rf, num("rf")); put!(:ms, num("ms_g"), 1e-3)       # Rf y ms ya son los del aula
        end
    end
    # topología de la película y marco de la losa, tal como se ajustaron
    haskey(t, "film")  && (d[:film_par] = lowercase(t["film"])  == "paralelo" ? 1.0 : 0.0)
    haskey(t, "frame") && (d[:frame]    = lowercase(t["frame"]) == "biot"     ? 1.0 : 0.0)
    # objetivo angular del ajuste: paris (campo difuso 0-78 grados) | ponderada
    haskey(t, "objetivo") && (d[:obj_paris] = lowercase(t["objetivo"]) == "paris" ? 1.0 : 0.0)
    (num("acoplado") == 0) &&
        @warn "El ajuste usó columnas independientes; este MC es de cavidad acoplada y no será comparable"

    put!(:th0, num("th0")); put!(:sig_th, num("sth")); put!(:th_min, num("thmin"))
    put!(:thmax_small, num("thmax_small")); put!(:thmax_large, num("thmax_large"))
    put!(:dA, num("da_mm"), 1e-3); put!(:d2, num("d2_mm"), 1e-3)
    put!(:fv, num("fv")); put!(:f2, num("f2")); put!(:dloss, num("dloss"))
    put!(:curve_p, num("curve_p")); put!(:Lp, num("lp_m"))
    for (col, k) in (("rc", :Rc), ("mc", :mc), ("pa", :PA), ("re", :Re), ("me", :me))
        v = num(col); (v !== nothing && v != 0) && (d[k] = v)
    end
    # wn: el optimizador lo guarda en m; el MC lo espera en mm (se multiplica por 1e-3 al construir Ext)
    let v = num("wn"); (v !== nothing && v != 0) && (d[:wn] = v * 1e3); end
    return d
end

# ea_* del optimizador (modelo - objetivo) por tercio central, para contrastar en check
const REF_OPT = Ref(Dict{Int, Float64}())

function cargar_ajuste(carpeta; caso = "", archivos = nothing)
    isdir(carpeta) || error("no existe la carpeta de ajuste: $carpeta")
    d = Dict{Symbol, Float64}(); fuente = Dict{Symbol, String}()
    REF_OPT[] = Dict{Int, Float64}()
    for fn in (archivos === nothing ? sort(readdir(carpeta)) : String.(archivos))
        ext = lowercase(splitext(fn)[2])
        ext in (".csv", ".txt", ".json", ".dat", ".toml") || continue
        path = joinpath(carpeta, fn)
        t = ext == ".csv" ? leer_tabla_casos(path, caso) : nothing
        if t !== nothing
            println("  caso «", t["caso"], "» en ", fn)
            for (k, v) in caso_a_dict(t)
                d[k] = v; fuente[k] = fn
            end
            for (k, sv) in t
                startswith(k, "ea_") || continue
                b = tryparse(Int, k[4:end]); v = tryparse(Float64, sv)
                (b !== nothing && v !== nothing) && (REF_OPT[][b] = v)
            end
        else
            for (k, v) in normalizar_unidades!(leer_pares(path))
                d[k] = v; fuente[k] = fn
            end
        end
    end
    return d, fuente
end

nt(d::Dict) = (ks = collect(keys(d)); NamedTuple{Tuple(ks)}(Tuple(d[k] for k in ks)))

function ultima_carpeta()
    isdir(AJUSTES_DIR) || error("no existe AJUSTES_DIR: $AJUSTES_DIR")
    cs = filter(isdir, joinpath.(AJUSTES_DIR, readdir(AJUSTES_DIR)))
    isempty(cs) && error("AJUSTES_DIR no tiene carpetas")
    return cs[argmax(mtime.(cs))]
end

function aplicar_ajuste!(carpeta)
    estandar = filter(f -> isfile(joinpath(carpeta, f)), ["resumen_ajustes.csv", "parametros_ajustes.csv"])
    ficheros = haskey(PARAMS, "ajuste_csvs") && !isempty(PARAMS["ajuste_csvs"]) ?
               String.(PARAMS["ajuste_csvs"]) : (isempty(estandar) ? nothing : estandar)
    d, fuente = cargar_ajuste(carpeta; caso = String(par("caso", get(ENV, "MC_CASO", ""))),
                              archivos = ficheros)
    hmm = Float64(par("h_mm", 0.0))
    hmm > 0 && (d[:h] = hmm * 1e-3; fuente[:h] = "GUI")
    isempty(d) && error("no he reconocido ningún parámetro en $carpeta (ejecuta `ajustes` para ver los archivos)")
    kc = keys(CENTRO)
    cen = Dict(k => d[k] for k in kc if haskey(d, k))
    ext = Dict(k => v for (k, v) in d if !(k in kc))
    CENTRO_ACT[] = merge(CENTRO, nt(cen))
    FIJOS[]      = nt(ext)
    println("Ajuste cargado de: ", carpeta)
    for k in sort(collect(keys(d)))
        @printf("  %-9s = %-12.6g (%s)\n", string(k), d[k], fuente[k])
    end
    faltan = [k for k in kc if !haskey(d, k)]
    isempty(faltan) || println("  (sin valor en el ajuste, se usa el de CENTRO: ", join(faltan, ", "), ")")
    return nothing
end

# Extras fijos que manda la GUI (0 = no se aplica; lo que no sea 0 pisa el valor del ajuste)
const EXTRAS_GUI = (:Rf, :dloss, :film_par, :tau, :b_cara, :t_cara, :m_cara,
                    :Rc, :mc, :wn, :PA, :Re, :me, :frame)
function aplicar_extras_gui!()
    d = Dict{Symbol, Float64}()
    for k in EXTRAS_GUI
        v = get(PARAMS, string(k), nothing)
        v === nothing && continue
        x = Float64(v); x != 0 && (d[k] = x)
    end
    isempty(d) && return
    FIJOS[] = merge(FIJOS[], nt(d))
    println("Extras de la GUI: ", join(["$k = $v" for (k, v) in d], ", "))
end

function listar_ajustes()
    println("AJUSTES_DIR = ", AJUSTES_DIR)
    isdir(AJUSTES_DIR) || (println("  ¡no existe!"); return)
    for c in sort(readdir(AJUSTES_DIR))
        p = joinpath(AJUSTES_DIR, c); isdir(p) || continue
        println("\n[", c, "]")
        for fn in sort(readdir(p))
            ff = joinpath(p, fn)
            isfile(ff) || continue
            n = lowercase(splitext(fn)[2]) in (".csv", ".txt", ".json", ".dat", ".toml") ?
                length(leer_pares(ff)) : 0
            @printf("   %-45s %d parámetros reconocidos\n", fn, n)
        end
    end
end

# Losa, capa de fluido equivalente
gp(p, k, def) = Float64(get(p, k, def))

function film_de(p, air)
    tau = gp(p, :tau, 0.0)
    if tau > 0
        return AbsorcionCore.cara_areas(tau, gp(p, :b_cara, 0.0), gp(p, :t_cara, 0.0),
                                        gp(p, :m_cara, 0.0), air)
    end
    return gp(p, :film_par, 0.0) != 0 ? :paralelo : :serie
end

function capa_losa(f, p, air)
    lamp = p.rL * p.lambda
    k0p  = p.rK * air.eta / p.sigma
    rho1 = (1 - p.phi) * RHO_S          # como rho_mode = :acoplada del optimizador (sigue a la phi muestreada)
    bulk = AbsorcionCore.biot_bulk_waves(f, p.sigma, p.phi, p.alpha, p.lambda, lamp, k0p,
                rho1, gp(p, :young, 20e6), gp(p, :poisson, 0.15),
                gp(p, :eta_s, 0.05), air)
    frame = gp(p, :frame, 0.0) != 0 ? :biot : :rigido
    return AbsorcionCore.slab_layers(bulk, p.h, gp(p, :Rf, 0.0), gp(p, :ms, 0.0);
                                     frame, film = film_de(p, air))
end

# Simulación

# Ángulos máximos: si el caso trae thmax_small/thmax_large finitos se usan solo esos
function th_maxs_de(p)
    v = Float64[x for x in (gp(p, :thmax_small, NaN), gp(p, :thmax_large, NaN)) if isfinite(x)]
    return isempty(v) ? collect(Float64, TH_MAXS) : v
end

function bandas_log(f, alfa, fcs, ratio)
    _, a = AbsorcionCore.band_means(f, alfa, fcs, ratio)
    length(a) == length(fcs) || error("alguna banda sin muestras: amplía F_MC")
    return a
end

# Rejilla del optimizador: 3 nodos por tercio en +-1/9 de octava
const THIRDS_FIT = [100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000,
                    1250, 1600, 2000, 2500, 3150, 4000, 5000]
const F_GRID = sort(vec([fc * 2.0^s for fc in THIRDS_FIT, s in (-1/9, 0.0, 1/9)]))
const THIRD_IDX = [findall(x -> fc * 2.0^(-1/6) <= x < fc * 2.0^(1/6), F_GRID)
                   for fc in THIRDS_FIT]
third_means_fit(alfa) = [mean(alfa[ix]) for ix in THIRD_IDX]
const IDX3 = [findfirst(==(fc), THIRDS_FIT) for fc in BANDS3]
const OCT_THIRDS_FIT = [(i - 1):(i + 1) for i in
                        [findfirst(==(fc), THIRDS_FIT) for fc in BANDS_OCT]]

# p0 = solo los parámetros que cambian respecto al caso; el resto sale de base_fija()
function simulate_bands(p0 = NamedTuple(); conv = CONV, res = RES, air = AIR)
    p = merge(base_fija(), p0)
    f = conv == :ajuste ? F_GRID : F_MC
    th0   = gp(p, :th0, TH0)
    sth   = gp(p, :sig_th, SIG_TH)
    thmin = min(gp(p, :th_min, TH_MIN), th0 - 2.0)
    thm   = th_maxs_de(p)
    q     = quad_de(res)
    paris = gp(p, :obj_paris, 0.0) != 0

    # Nodos angulares con la misma cuadratura que alpha_paris_f y alpha_weighted_f
    thetas = Float64[]
    if paris
        push!(thetas, 0.0)
        append!(thetas, CavAc.paris_nodes_for(78.0; dth = q.dthp, rule = q.rule,
                                              npan = q.pnpan, order = q.order))
    else
        for tm in thm
            append!(thetas, CavAc.weighted_nodes(thmin, tm; dth = q.dth, rule = q.rule,
                                                 npan = q.wnpan, order = q.order))
        end
    end
    thetas = sort(unique(thetas))

    lay = capa_losa(f, p, air)
    g   = CavAc.Geom(; Lp = gp(p, :Lp, LP), dA = p.dA, d2 = p.d2, fv = p.fv, f2 = p.f2,
                     curvep = gp(p, :curve_p, CURVE_P), form = :fit)
    ext = CavAc.Ext(Rc = max(gp(p, :Rc, 0.0), 0.0), mc = max(gp(p, :mc, 0.0), 0.0),
                    wn = max(gp(p, :wn, 0.0), 0.0) * 1e-3,
                    PA = max(gp(p, :PA, 0.0), 0.0), Re = max(gp(p, :Re, 0.0), 0.0),
                    me = max(gp(p, :me, 0.0), 0.0))
    cc = CavAc.build_cache(g, f, thetas; rho0 = air.rho0, c0 = air.c0,
                           M = res.M, N = res.N, nc = res.nc,
                           delta = max(gp(p, :dloss, 0.0), 0.0), ext = ext)
    alfa = paris ?
        CavAc.alpha_paris_f(cc, lay; thmax = 78.0, dth = q.dthp, rule = q.rule,
                            npan = q.pnpan, order = q.order) :
        sum(CavAc.alpha_weighted_f(cc, lay, thmin, tm, th0, sth; dth = q.dth, rule = q.rule,
                                   npan = q.wnpan, order = q.order) for tm in thm) / length(thm)

    if conv == :ajuste
        t  = third_means_fit(alfa)
        a3 = t[IDX3]
        ao = [mean(t[r]) for r in OCT_THIRDS_FIT]
    else
        a3 = bandas_log(f, alfa, BANDS3,    2^(1/6))
        ao = bandas_log(f, alfa, BANDS_OCT, sqrt(2))
    end
    ii = findall(fc -> 250 <= fc <= 2000, BANDS3)
    pk = Float64(BANDS3[ii[argmax(a3[ii])]])
    return a3, ao, pk
end

function run_mc(N; seed = 1)
    Random.seed!(seed)
    pr = priors_activos()
    names = keys(pr); D = length(pr)
    u = QuasiMonteCarlo.sample(N, zeros(D), ones(D), LatinHypercubeSample())
    X = Float64[Float64(quantile(pr[j], u[j, i])) for j in 1:D, i in 1:N]
    A3 = fill(NaN, N, length(BANDS3))
    AO = fill(NaN, N, length(BANDS_OCT))
    PK = fill(NaN, N)
    errs = Vector{Any}(nothing, N)
    done = Threads.Atomic{Int}(0)
    t0 = time()
    Threads.@threads for i in 1:N
        p = NamedTuple{names}(Tuple(X[:, i]))
        try
            a3, ao, pk = simulate_bands(p)
            A3[i, :] = a3; AO[i, :] = ao; PK[i] = pk
        catch e
            errs[i] = e
        end
        d = Threads.atomic_add!(done, 1) + 1
        d % 200 == 0 && @printf("  %d/%d  (%.1f min)\n", d, N, (time() - t0)/60)
    end
    nerr = count(!isnothing, errs)
    nerr > 0 && @warn "$nerr muestras con error; primer error:" first(filter(!isnothing, errs))
    ok = [!(any(isnan, A3[i, :]) || any(isnan, AO[i, :]) || isnan(PK[i])) for i in 1:N]
    ndrop = N - count(ok)
    ndrop > 0 && @warn "$ndrop muestras descartadas (NaN o error numérico)"
    return X[:, ok], A3[ok, :], AO[ok, :], PK[ok], collect(names)
end

# Estadísticos
function summarize(X, A)
    mu   = vec(mean(A, dims = 1))
    sd  = vec(std(A, dims = 1))
    q05 = [quantile(A[:, b], 0.05) for b in axes(A, 2)]
    q95 = [quantile(A[:, b], 0.95) for b in axes(A, 2)]
    rho   = [corspearman(X[j, :], A[:, b]) for j in axes(X, 1), b in axes(A, 2)]
    return (; mu, sd, q05, q95, rho)
end

function convergence(A, b; step = max(1, div(size(A, 1), 20)))
    ns = step:step:size(A, 1)
    return collect(ns), [mean(A[1:n, b]) for n in ns], [std(A[1:n, b]) for n in ns]
end

# Salidas
function write_summary(path, bands, S)
    open(path, "w") do io
        println(io, "fc_Hz,media,desv,p05,p95")
        for b in eachindex(bands)
            @printf(io, "%d,%.5f,%.5f,%.5f,%.5f\n", bands[b], S.mu[b], S.sd[b], S.q05[b], S.q95[b])
        end
    end
end

function write_spearman(path, bands, names, S)
    open(path, "w") do io
        println(io, "parametro," * join(bands, ","))
        for (j, n) in enumerate(names)
            println(io, string(n), ",", join(round.(S.rho[j, :], digits = 4), ","))
        end
    end
end

function export_csv(dir, S3, SO, SPK, names, A3, AO, PK, X)
    mkpath(dir)
    write_summary(ruta(dir, "bandas_tercios_resumen.csv"), BANDS3, S3)
    write_summary(ruta(dir, "bandas_octavas_resumen.csv"), BANDS_OCT, SO)
    write_spearman(ruta(dir, "spearman_tercios.csv"), BANDS3, names, S3)
    write_spearman(ruta(dir, "spearman_octavas.csv"), BANDS_OCT, names, SO)
    open(ruta(dir, "spearman_pico.csv"), "w") do io
        println(io, "parametro,rho_con_frecuencia_del_pico")
        for (j, n) in enumerate(names)
            @printf(io, "%s,%.4f\n", string(n), SPK.rho[j, 1])
        end
    end
    writedlm(ruta(dir, "muestras_alpha_tercios.csv"), A3, ',')
    writedlm(ruta(dir, "muestras_alpha_octavas.csv"), AO, ',')
    writedlm(ruta(dir, "muestras_pico_Hz.csv"), PK, ',')
    open(ruta(dir, "muestras_parametros.csv"), "w") do io
        println(io, join(string.(names), ","))
        writedlm(io, X', ',')
    end
    # incertidumbres usadas (trazabilidad)
    open(ruta(dir, "incertidumbres_usadas.csv"), "w") do io
        pr = priors_activos()
        println(io, "parametro,minimo,centro,maximo")
        for k in keys(pr)
            d = pr[k]
            @printf(io, "%s,%.8g,%.8g,%.8g\n", string(k), minimum(d), mean(d), maximum(d))
        end
    end
    # residuo usado en la comparación (trazabilidad)
    open(ruta(dir, "residuo_usado.csv"), "w") do io
        println(io, "escala,fc_Hz,nominal,p05,p95,formula")
        for b in eachindex(BANDS_OCT)
            @printf(io, "octava,%d,%.5f,%.5f,%.5f,%s\n", BANDS_OCT[b], RESIDUO_OCT[b],
                    RESIDUO_Q05[b], RESIDUO_Q95[b], FORMULA_USADA)
        end
        for b in eachindex(BANDS3)
            @printf(io, "tercio,%d,%.5f,%.5f,%.5f,%s\n", BANDS3[b], RESIDUO_3[b],
                    RESIDUO_3_Q05[b], RESIDUO_3_Q95[b], FORMULA_USADA)
        end
    end
end

function make_figures(dir, S3, SO, names, A3, AO)
    @eval using CairoMakie
    Base.invokelatest(_plot, dir, S3, SO, names, A3, AO)
end

function _plot(dir, S3, SO, names, A3, AO)
    M = CairoMakie
    xt = ([250, 500, 1000, 2000, 4000], ["250", "500", "1k", "2k", "4k"])

    fig = M.Figure(size = (800, 480))
    ax = M.Axis(fig[1, 1], xlabel = "Frecuencia (Hz)", ylabel = "Coeficiente de absorción α",
                xscale = log10, title = "Monte Carlo (modelo acoplado): media y banda 5–95 %",
                xticks = xt)
    M.band!(ax, Float64.(BANDS3), S3.q05, S3.q95; color = (:steelblue, 0.3), label = "5–95 % (tercios)")
    M.lines!(ax, Float64.(BANDS3), S3.mu; color = :steelblue, linewidth = 2.5, label = "media (tercios)")
    M.rangebars!(ax, Float64.(BANDS_OCT), SO.q05, SO.q95; color = :black, whiskerwidth = 8)
    M.scatter!(ax, Float64.(BANDS_OCT), SO.mu; color = :black, marker = :rect, markersize = 9,
               label = "media y 5–95 % (octavas)")
    M.scatter!(ax, Float64.(BANDS_OCT), RESIDUO_OCT; color = :crimson, marker = :diamond,
               markersize = 14, label = "residuo aula ($FORMULA_USADA, octavas)")
    M.rangebars!(ax, Float64.(BANDS_OCT), RESIDUO_Q05, RESIDUO_Q95;
                 color = :crimson, whiskerwidth = 8)
    if !any(isnan, RESIDUO_3)
        M.lines!(ax, Float64.(BANDS3), RESIDUO_3; color = (:crimson, 0.6), linestyle = :dash,
                 linewidth = 1.8, label = "residuo aula ($FORMULA_USADA, tercios)")
    end
    M.ylims!(ax, 0, 1); M.axislegend(ax, position = :rt)
    M.save(ruta(dir, "alpha_banda_incertidumbre.png"), fig)

    fig2 = M.Figure(size = (900, 560))
    ax2 = M.Axis(fig2[1, 1], xlabel = "Banda de 1/3 de octava (Hz)", ylabel = "Parámetro",
                 title = "Correlación de Spearman con α",
                 xticks = (1:length(BANDS3), string.(BANDS3)),
                 yticks = (1:length(names), string.(names)))
    hm = M.heatmap!(ax2, 1:length(BANDS3), 1:length(names), S3.rho'; colormap = :balance, colorrange = (-1, 1))
    M.Colorbar(fig2[1, 2], hm)
    M.save(ruta(dir, "spearman_heatmap.png"), fig2)

    ibo = findfirst(==(500), BANDS_OCT)
    ib3 = findfirst(==(500), BANDS3)
    ns, cmo, cso = convergence(AO, ibo)
    _,  cm3, cs3 = convergence(A3, ib3)

    fig3 = M.Figure(size = (900, 420))
    a1 = M.Axis(fig3[1, 1], xlabel = "N", ylabel = "media α", title = "Convergencia de la media (500 Hz)")
    a2 = M.Axis(fig3[1, 2], xlabel = "N", ylabel = "desv. α", title = "Convergencia de la desviación (500 Hz)")
    M.lines!(a1, ns, cmo; linewidth = 2.5, label = "octava 500 (400+500+630)")
    M.lines!(a1, ns, cm3; linestyle = :dash, label = "tercio 500")
    M.hlines!(a1, [RESIDUO_OCT[ibo]]; color = :crimson, linewidth = 2, label = "residuo octava 500")
    M.hlines!(a1, [RESIDUO_Q05[ibo], RESIDUO_Q95[ibo]]; color = :crimson, linestyle = :dot)
    M.axislegend(a1, position = :rb)
    M.lines!(a2, ns, cso; linewidth = 2.5, label = "octava 500")
    M.lines!(a2, ns, cs3; linestyle = :dash, label = "tercio 500")
    M.axislegend(a2, position = :rt)
    M.save(ruta(dir, "convergencia_500Hz.png"), fig3)
end

# Comprobación del caso final
function barrido_dA()
    simulate_bands(NamedTuple(); conv = :ajuste, res = CC_FAST)
    for dA in 0.85:0.01:0.92
        a3, ao, pk = simulate_bands((dA = dA,); conv = :ajuste, res = CC_FAST)
        @printf("dA = %.2f  pico %4.0f Hz | α400 %.3f  α500 %.3f  α630 %.3f\n",
                dA, pk, (a3[findfirst(==(fc), BANDS3)] for fc in (400, 500, 630))...)
    end
end

function check_caso_final()
    simulate_bands(NamedTuple(); conv = :ajuste, res = CC_FAST)
    combos = [(:ajuste, :full), (:ajuste, :fast), (:fino, :full), (:fino, :fast)]
    resultados = NamedTuple[]
    for (conv, rname) in combos
        t0 = time()
        a3, ao, pk = simulate_bands(NamedTuple(); conv = conv, res = RES_SETS[rname])
        push!(resultados, (conv = conv, res = rname, a3 = a3, ao = ao, pk = pk, t = time() - t0))
    end

    p = base_fija()
    println("Caso final (punto fijo). Objetivo: ",
            gp(p, :obj_paris, 0.0) != 0 ? "PARIS (0–78°)" : "ponderada por ángulos",
            "   cuadratura: ", FIT_RULE, "\n")
    println("OCTAVAS (entre paréntesis, diferencia con la memoria ANTIGUA)")
    @printf("%-14s", "conv/res")
    for fc in BANDS_OCT; @printf("%16d", fc); end
    println("    t [s]")
    for r in resultados
        @printf("%-14s", string(r.conv, "/", r.res))
        for b in eachindex(BANDS_OCT)
            @printf("  %.3f (%+.3f)", r.ao[b], r.ao[b] - ref_rapido(BANDS_OCT[b]))
        end
        @printf("    %.1f\n", r.t)
    end
    @printf("%-14s", "memoria(antig)")
    for fc in BANDS_OCT; @printf("  %.3f         ", ref_rapido(fc)); end
    println()
    @printf("%-14s", "FEM(antig)")
    for fc in BANDS_OCT
        i = findfirst(==(fc), REF_BANDAS)
        (i !== nothing && i <= length(REF_FEM)) ? @printf("  %.3f         ", REF_FEM[i]) : @printf("%16s", "")
    end
    println()
    @printf("%-14s", "residuo aula")
    for b in eachindex(BANDS_OCT); @printf("  %.3f         ", RESIDUO_OCT[b]); end
    println("   ($FORMULA_USADA)")
    if !isempty(REF_OPT[])
        # ea_<fc> del optimizador = modelo - objetivo en el tercio central fc; se compara con a3, no con la octava
        @printf("%-14s", "modelo opt (3º)")
        for fc in BANDS_OCT
            i = findfirst(==(fc), BANDS3)
            @printf("  %.3f         ", RESIDUO_3[i] + get(REF_OPT[], fc, NaN))
        end
        println("   (comparar con a3 del tercio central, no con la octava)")
        @printf("%-14s", "MC ajuste/full")
        for fc in BANDS_OCT
            i = findfirst(==(fc), BANDS3)
            @printf("  %.3f         ", resultados[1].a3[i])
        end
        println()
    end

    println("\nTERCIOS")
    @printf("%6s", "fc")
    for r in resultados; @printf("%14s", string(r.conv, "/", r.res)); end
    @printf("%14s\n", "residuo")
    for (i, fc) in enumerate(BANDS3)
        @printf("%6d", fc)
        for r in resultados; @printf("%14.4f", r.a3[i]); end
        @printf("%14.4f", RESIDUO_3[i])
        println(PK_WINDOW[1] <= fc <= PK_WINDOW[2] ? "   <- ventana T30" : "")
    end

    ii = findall(fc -> 250 <= fc <= 2000, BANDS3)
    dentro = [i for i in ii if PK_WINDOW[1] <= BANDS3[i] <= PK_WINDOW[2]]
    fuera  = [i for i in ii if !(PK_WINDOW[1] <= BANDS3[i] <= PK_WINDOW[2])]
    println()
    for r in resultados
        @printf("Pico %-13s: %4.0f Hz | mejor en ventana %.4f, mejor fuera %.4f (margen %+.4f)\n",
                string(r.conv, "/", r.res), r.pk, maximum(r.a3[dentro]),
                maximum(r.a3[fuera]), maximum(r.a3[dentro]) - maximum(r.a3[fuera]))
    end
end

# Principal
function comando()
    c = get(PARAMS, "modo", nothing)
    c !== nothing && return String(c)
    a = filter(s -> !endswith(lowercase(s), ".json"), ARGS)
    return isempty(a) ? "mc" : a[1]
end

function main()
    cmd = comando()
    if cmd == "ajustes"
        listar_ajustes()
        return
    end

    sel = String(par("ajuste_dir", get(ENV, "MC_AJUSTE", "")))
    if !isempty(sel)
        carpeta = sel == "ultimo" ? ultima_carpeta() : (isabspath(sel) ? sel : joinpath(AJUSTES_DIR, sel))
        aplicar_ajuste!(carpeta)
    else
        println("Sin ajuste: se usa el CENTRO por defecto.")
    end
    aplicar_extras_gui!()
    println("Residuo octavas: ", something(RES_AULA.fuente_oct, "valores de reserva"))
    println("Residuo tercios: ", something(RES_AULA.fuente_terc, "no disponible"))
    println("Fórmula del residuo: ", FORMULA_USADA)

    if cmd == "check"
        check_caso_final(); return
    end
    if cmd == "barrido"
        barrido_dA(); return
    end
    N = something(tryparse(Int, cmd), round(Int, Float64(par("N", 2000))))

    pr = priors_activos()
    describir_priors(pr)
    paris = gp(base_fija(), :obj_paris, 0.0) != 0
    println("\nHilos: ", Threads.nthreads(), "  |  N = ", N,
            "  |  objetivo ", paris ? "PARIS (ángulos no intervienen)" :
                               (:th0 in keys(pr) ? "ponderada, ángulos variables" : "ponderada, ángulos fijos"))
    println("Convención: ", CONV, "  |  cavidad M=", RES.M, " N=", RES.N, " nc=", RES.nc,
            "  |  cuadratura ", FIT_RULE)

    p0 = NamedTuple{keys(pr)}(Tuple(mean(d) for d in values(pr)))
    simulate_bands(p0)
    t = @elapsed simulate_bands(p0)
    @printf("Tiempo por muestra: %.2f s  ->  estimado total: %.1f min\n",
            t, t * N / Threads.nthreads() / 60)

    X, A3, AO, PK, names = run_mc(N; seed = round(Int, Float64(par("seed", 1))))
    S3  = summarize(X, A3)
    SO  = summarize(X, AO)
    SPK = summarize(X, reshape(PK, :, 1))
    println("Muestras válidas: ", size(X, 2))

    println("\nTERCIOS | Banda (Hz) |  media  |  desv  |  p05   |  p95   | resid. | ¿dentro 5–95 %?")
    for b in eachindex(BANDS3)
        r = RESIDUO_3[b]
        dentro = isnan(r) ? "-" : (S3.q05[b] <= r <= S3.q95[b] ? "sí" : "NO")
        @printf("          %8d | %.4f | %.4f | %.4f | %.4f | %.3f  | %s\n",
                BANDS3[b], S3.mu[b], S3.sd[b], S3.q05[b], S3.q95[b], r, dentro)
    end

    println("\nOCTAVAS | Banda (Hz) |  media  |  desv  |  p05   |  p95   | residuo | ¿dentro 5–95 %?")
    for b in eachindex(BANDS_OCT)
        r = RESIDUO_OCT[b]
        dentro = SO.q05[b] <= r <= SO.q95[b] ? "sí" : "NO"
        @printf("          %8d | %.4f | %.4f | %.4f | %.4f | %.3f   | %s\n",
                BANDS_OCT[b], SO.mu[b], SO.sd[b], SO.q05[b], SO.q95[b], r, dentro)
    end

    println("\nParámetro dominante por banda de tercio (|Spearman| máximo):")
    for b in eachindex(BANDS3)
        j = argmax(abs.(S3.rho[:, b]))
        @printf("  %5d Hz -> %-7s (ρ = %+.2f)\n", BANDS3[b], names[j], S3.rho[j, b])
    end

    inwin = count(pk -> PK_WINDOW[1] <= pk <= PK_WINDOW[2], PK) / length(PK)
    @printf("\nPico del modelo (250–2000 Hz): %.0f %% de las muestras caen en %d–%d Hz\n",
            100 * inwin, round(Int, PK_WINDOW[1]), round(Int, PK_WINDOW[2]))
    if all(isnan, SPK.rho[:, 1])      # el pico cae siempre en la misma banda: no hay correlación
        @printf("  El pico cae en la misma banda en todas las muestras (%.0f Hz)\n", PK[1])
    else
        jpk = argmax(replace(abs.(SPK.rho[:, 1]), NaN => -1.0))
        @printf("  Parámetro que más mueve la posición del pico: %s (ρ = %+.2f)\n",
                names[jpk], SPK.rho[jpk, 1])
    end

    ibo = findfirst(==(500), BANDS_OCT)
    r   = RESIDUO_OCT[ibo]
    println("\nAlcance del residuo de la octava de 500 Hz (α = $(round(r, digits = 3))):")
    for fc in (400, 500, 630)
        i = findfirst(==(fc), BANDS3)
        @printf("  tercio %4d Hz: %5.1f %% de las muestras ≥ residuo (máx. %.3f)\n",
                fc, 100 * count(>=(r), A3[:, i]) / size(A3, 1), maximum(A3[:, i]))
    end
    @printf("  octava  500 Hz: %5.1f %% de las muestras ≥ residuo (máx. %.3f)\n",
            100 * count(>=(r), AO[:, ibo]) / size(AO, 1), maximum(AO[:, ibo]))

    dir = String(par("salida", "mc_results_acoplado"))
    export_csv(dir, S3, SO, SPK, names, A3, AO, PK, X)
    println("\nCSV en ", dir)
    if par("figuras", true) === true
        if Base.find_package("CairoMakie") === nothing
            println("CairoMakie no está instalado en este proyecto: Pkg.add(\"CairoMakie\") para las figuras.")
        else
            try
                make_figures(dir, S3, SO, names, A3, AO)
                println("Figuras en ", dir)
            catch e
                @warn "No se pudieron generar las figuras (los CSV ya están guardados)" exception = (e, catch_backtrace())
            end
        end
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
