# fit_joint_v12.jl: optimizador: ajuste conjunto de la ficha ISO 354 y del residuo del techo del aula (Nelder-Mead multiarranque en paralelo).
# Lo carga ajuste.jl (módulo Ajuste) quitando las líneas de ejecución suelta (MAIN_SCRIPT, include, const S, OUT_DIR, run_all): no cambiar su forma.
# Lee: los residuos de Resultados/MonteCarloTecho/ (MC_ROOT, MC_DIR). Escribe: fit_results_<plan>/ (OUT_DIR).
# Plan con RUN. Planes actuales: :ficha, :pelicula, :conjunto y :geometria; los demás son pruebas anteriores.
# Cada plan lee sus variables de entorno (CJ_*, GE_*, PL_*...), descritas junto a su definición.

const MAIN_SCRIPT = "AbsorcionCore.jl"

const RUN     = Symbol(get(ENV, "RUN", "f2grid"))
const NSTARTS = parse(Int, get(ENV, "NSTARTS", "12"))
const ITERS   = 1500
const TIME_LIMIT = parse(Float64, get(ENV, "TIME_LIMIT", "1800"))   # s por cada optimización de Nelder-Mead
const PROG_EVERY = parse(Float64, get(ENV, "PROG_EVERY", "30"))   # s entre líneas de progreso
const OUT_DIR = "fit_results_" * String(RUN) * get(ENV, "OUT_SUFFIX", "")

include(joinpath(@__DIR__, MAIN_SCRIPT))                  # módulo AbsorcionCore (incluye CavAc)
using Optim, Random, Statistics, DelimitedFiles, Printf
using StaticArrays
using Base.Threads
using LinearAlgebra
using Serialization
BLAS.set_num_threads(1)

const S     = AbsorcionCore
const CavAc = S.CavAc                                      # un solo módulo y un solo tipo Layer
CavAc.POOL_MAX[] = parse(Int, get(ENV, "POOL_MAX", "2"))   # cada caché pesa decenas de MB

# Cribado
const SCR_IT  = parse(Int,     get(ENV, "SCR_IT",  "0"))              # 0 = sin cribado
const SCR_NS  = parse(Int,     get(ENV, "SCR_NS",  string(nthreads()))) # arranques del cribado
const SCR_TOL = parse(Float64, get(ENV, "SCR_TOL", "0.25"))             # error relativo admitido
const SCR_REF = parse(Float64, get(ENV, "SCR_REF", "0"))                # > 0: referencia fija
const SCR_MAX = parse(Int, get(ENV, "SCR_MAX", "8"))            # > 0: tope de casos que pasan
const SCR_ACT     = Ref(SCR_IT)     # cribado activo (lo fija run_all)
const SCR_MAX_ACT = Ref(SCR_MAX)
const PLAN_CRIBADO = Dict{Symbol, Tuple{Int, Int}}()   # plan -> (iteraciones, tope de casos que pasan)

const air_properties  = S.air_properties
const biot_bulk_waves = S.biot_bulk_waves
const biot_porosity   = S.biot_porosity
const alpha_diffuse   = S.alpha_diffuse
const alpha_weighted  = S.alpha_weighted
const alpha_at_angle  = S.alpha_at_angle

const SV6 = SVector{6, Float64}

# Forma del perfil de plenum: :ramp | :discrete | :curve
# Marco de la losa en el aula acoplada: rigido (fluido equivalente) | biot (marco libre, E actúa)
const FRAME_MODE = Ref(Symbol(get(ENV, "FRAME", "rigido")))   # lo fija setup_case por caso
FRAME_MODE[] in (:rigido, :biot) || error("FRAME debe ser rigido o biot")
# Película de la cara del aula: serie (Rf + i w ms, estanca) | paralelo (Rf en paralelo con i w ms, permeable). Ver S.film_impedance
const FILM_MODE = Ref(Symbol(get(ENV, "FILM", "serie")))     # lo fija setup_case por caso
FILM_MODE[] in S.FILM_MODES || error("FILM debe ser serie o paralelo")
const PROFILE = Ref(:curve)
const CURVE_P = Ref(2.0)                  # exponente de la curva (2 = parabólica); por caso

# Aula con cavidad acoplada (los fija run_config, en serie, antes de la zona paralela)
const COUPLED    = Ref(false)
const OBJ        = Ref(:ponderada)       # objetivo del aula: :ponderada (ángulos) | :paris (campo difuso)
const CCACHE     = Ref{Any}(nothing)      # caché Y(f,theta) del caso (solo lectura al ajustar)
const CC_FAST = (M = parse(Int, get(ENV, "CC_FAST_M", "32")),
                 N = parse(Int, get(ENV, "CC_FAST_N", "24")), nc = 24)   # resolución usada dentro del ajuste
const CC_FULL = (M = parse(Int, get(ENV, "CC_FULL_M", "52")),
                 N = parse(Int, get(ENV, "CC_FULL_N", "36")), nc = 48)   # resolución del informe
const DTH_PARIS = 2.0      # paso angular de Paris (solo con FIT_RULE = trapecio)
const LP_CELDA = parse(Float64, get(ENV, "LP_CELDA", "0.4"))                # Lp [m] (celda completa 2Lp)
const CURVE_FORM = :fit                   # igual que cfg.curve_form de fem.jl

# Cuadratura angular del aula acoplada. :gauss = Gauss-Legendre compuesto (Paris: uniforme en u = sin^2(theta));
# :trapecio = antiguo (paso dthp en Paris, dth en la ponderada). Los nodos de la caché usan la misma tupla que el solver.
const FIT_RULE  = Symbol(get(ENV, "FIT_RULE", "gauss"))
FIT_RULE in (:gauss, :trapecio) || error("FIT_RULE debe ser gauss o trapecio")
const QUAD_FAST = (rule = FIT_RULE, pnpan = parse(Int, get(ENV, "FIT_PNPAN", "12")),
                   wnpan = parse(Int, get(ENV, "FIT_WNPAN", "8")), order = 4,
                   dthp = DTH_PARIS, dth = 2.0)
const QUAD_FULL = (rule = FIT_RULE, pnpan = parse(Int, get(ENV, "FULL_PNPAN", "22")),
                   wnpan = 8, order = 4, dthp = 1.0, dth = 1.0)
const QUAD      = Ref(QUAD_FAST)

qparis(cc, zs, q = QUAD[]) =
    CavAc.alpha_paris_f(cc, zs; thmax = 78.0, dth = q.dthp, rule = q.rule, npan = q.pnpan, order = q.order)
qweighted(cc, zs, thmin, thmax, th0, sth, q = QUAD[]) =
    CavAc.alpha_weighted_f(cc, zs, thmin, thmax, th0, sth; dth = q.dth, rule = q.rule,
                           npan = q.wnpan, order = q.order)

# Condiciones del aire
const AIR_AULA_T,  AIR_AULA_P  = 21.5, 93700.0      # aula 016 (Valladolid), medida
const AIR_FICHA_T, AIR_FICHA_P = 20.0, 101325.0     # ensayo ISO 354

# Configuración general
const DEFAULT_ROOMS = [(:small, 53.0)]
const ROOMS      = copy(DEFAULT_ROOMS)
const TOL_FICHA  = Ref(0.20)
const ENVELOPE   = Ref(true)
# Pesos por tercio: 100,125,160,200,250,315,400,500,630,800,1k,1.25k,1.6k,2k,2.5k,3.15k,4k,5k
const W_AULA = [0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5, 0.5, 0.5, 0.5]
const IDX_AULA   = findall(>(0), W_AULA)
const W_SET = Dict(:ficha => 0.25, :aula => 1.0)    # W_SET[:ficha] se fija por caso
const REG        = 1e-4
const RHOS_MAX   = 2800.0
const RHOS_REG   = 1e-3

# Dato del T30: máximo de absorción del aula entre estas frecuencias [Hz]
const PK_WINDOW  = [500.0, 630.0]
const PK_REG     = Ref(0.3)               # por caso
const PK_SCALE   = 0.05

# Ficha
const OCT_FC  = [125, 250, 500, 1000, 2000, 4000]
const TARGETS = Dict(:Tatra     => [0.40, 0.35, 0.50, 0.70, 0.70, 0.75],
                     :Thermatex => [0.45, 0.40, 0.50, 0.70, 0.80, 0.75])
const FICHA_T   = Ref(SV6(zeros(6)))
const FICHA_MIN = Ref(SV6(zeros(6)))
const FICHA_MAX = Ref(SV6(zeros(6)))
function set_ficha!(targets::AbstractDict)
    isempty(targets) && error("No hay curvas de ficha definidas")
    vs = [Float64.(v) for v in values(targets)]
    all(v -> length(v) == 6, vs) || error("Cada ficha necesita 6 valores (125…4k)")
    M = hcat(vs...)
    FICHA_T[]   = SV6(vec(mean(M, dims = 2)))
    FICHA_MIN[] = SV6(vec(minimum(M, dims = 2)))
    FICHA_MAX[] = SV6(vec(maximum(M, dims = 2)))
end
set_ficha!(TARGETS)

# Fijos
const H_SAMPLE = 15e-3
const RHO1     = 250.0
const RHO_S    = 2500.0
const POISSON  = 0.15
const ETA_S    = 0.05

# Rejilla de frecuencias
# 3 nodos por tercio en +-1/9 de octava: con la regla del punto medio cubren todo el tercio
const THIRDS = [100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000,
                1250, 1600, 2000, 2500, 3150, 4000, 5000]
const F_GRID = sort(vec([fc * 2.0^s for fc in THIRDS, s in (-1/9, 0.0, 1/9)]))

# Índices precalculados (F_GRID es fija)
const OCT_IDX   = [findall(x -> fc / sqrt(2) <= x < fc * sqrt(2), F_GRID) for fc in OCT_FC]
const THIRD_IDX = [findall(x -> fc * 2.0^(-1/6) <= x < fc * 2.0^(1/6), F_GRID) for fc in THIRDS]

octave_means(alpha) = SV6(ntuple(i -> mean(@view alpha[OCT_IDX[i]]), 6))
third_means(alpha)  = [mean(@view alpha[ix]) for ix in THIRD_IDX]
const ICT = [findfirst(==(fc), THIRDS) for fc in OCT_FC]
const OCT_THIRDS = [(i - 1):(i + 1) for i in ICT]     # 125 = 100,125,160 ... 4k = 3150,4k,5k
function aula_bands(alpha)
    return Vector{Float64}(third_means(alpha))
end

const IPK_IN  = findall(f -> PK_WINDOW[1] <= f <= PK_WINDOW[2], THIRDS)
const IPK_OUT = findall(f -> 250 <= f <= 2000 && !(PK_WINDOW[1] <= f <= PK_WINDOW[2]), THIRDS)

function set_pk_window!(lo, hi)
    lo < hi || error("Ventana del pico T30 inválida")
    PK_WINDOW[1] = lo; PK_WINDOW[2] = hi
    empty!(IPK_IN);  append!(IPK_IN,  findall(f -> lo <= f <= hi, THIRDS))
    empty!(IPK_OUT); append!(IPK_OUT, findall(f -> 250 <= f <= 2000 && !(lo <= f <= hi), THIRDS))
end

# Valle en 2 kHz: alfa(2k) por debajo de sus dos tercios vecinos (1.6k y 2.5k)
const VAL_REG  = Ref(0.0)                 # por caso (0 = no se exige el valle)
const VAL_MARG = 0.02                     # profundidad mínima exigida [alfa]
const IVAL     = findfirst(==(2000), THIRDS)
const IVAL_N   = [findfirst(==(1600), THIRDS), findfirst(==(2500), THIRDS)]
valley_depth(a3)  = minimum(a3[IVAL_N]) - a3[IVAL]      # > 0 = hay valle
valley_excess(a3) = max(0.0, VAL_MARG - valley_depth(a3))

# Datos del aula: residuo y tolerancias desde el Monte Carlo
# CSV: fc_Hz, nominal_eyring, nominal_sabine, media, desv, p05, p95
#   TOL_MODE = :ic90  -> tolerancia = semiancho del intervalo 5-95 %
#   TOL_MODE = :sigma -> tolerancia = desviación típica (más estricta)
const TOL_MODE = :ic90

# Carpeta raíz del Monte Carlo: Resultados/MonteCarloTecho. Se puede forzar con ENV["MC_ROOT"] o con ENV["MC_DIR"] (una carpeta concreta)
const MC_ROOT_FIT = get(ENV, "MC_ROOT",
                        joinpath(dirname(@__DIR__), "Resultados", "MonteCarloTecho"))

# Dónde buscar: MC_DIR, carpetas MonteCarloTecho_<fecha> (la más reciente primero), la raíz y rutas antiguas (mc/...)
function _dirs_mc()
    dirs = String[]
    md = get(ENV, "MC_DIR", "")
    isempty(md) || push!(dirs, md)
    if isdir(MC_ROOT_FIT)
        subs = sort(filter(d -> isdir(joinpath(MC_ROOT_FIT, d)), readdir(MC_ROOT_FIT)); rev = true)
        append!(dirs, joinpath.(MC_ROOT_FIT, subs))
        push!(dirs, MC_ROOT_FIT)            # por si los CSV están directamente en la raíz
    end
    append!(dirs, (joinpath(@__DIR__, "mc"), joinpath(@__DIR__, "mc_results_tercios"), "mc"))
    return dirs
end

# Candidatos a CSV de residuo: *.csv con "residuo" en el nombre, carpeta más reciente primero;
# dentro, primero _residuo_techo_tercios.csv, luego _residuo_techo_resumen.csv, luego los de "tercio" y el resto
function _prio_residuo(f)
    l = lowercase(basename(f))
    endswith(l, "residuo_techo_tercios.csv") ? 0 :
    endswith(l, "residuo_techo_resumen.csv") ? 1 :
    occursin("tercio", l) ? 2 : 3
end

function _candidatos_residuo()
    out = String[]
    for dir in _dirs_mc()
        isdir(dir) || continue
        found = String[]
        for (root, _, files) in walkdir(dir)
            for f in files
                l = lowercase(f)
                (endswith(l, ".csv") && occursin("residuo", l) && !endswith(l, "_todas.csv")) &&
                    push!(found, joinpath(root, f))
            end
        end
        sort!(found; by = f -> (_prio_residuo(f), f))
        append!(out, found)
    end
    return out
end

# Lee un CSV de residuo por nombre de columna (18 tercios o 6 octavas) y devuelve (residuo[18], tolerancia[18]).
# Nuevo: fc_Hz,nominal,media,desv,p05,p95,formula. Antiguo: fc_Hz,nominal_eyring,nominal_sabine,media,desv,p05,p95[,nominal_fk]
function leer_residuo_csv(f, mode)
    M, hdr = readdlm(f, ','; header = true)
    h = [lowercase(strip(string(x))) for x in vec(hdr)]
    n = size(M, 1)
    n in (6, 18) || error("$f debe tener 18 filas (tercios 100…5k) o 6 (octavas); tiene $n")
    function col(nombres...)
        for nm in nombres
            i = findfirst(==(nm), h)
            i === nothing || return i
        end
        error("$f: falta la columna «", join(nombres, "» o «"), "». Cabecera: ", join(h, ","))
    end
    ires = col("nominal", "nominal_eyring")
    isd  = col("desv")
    i05  = col("p05")
    i95  = col("p95")
    res = Float64.(M[:, ires])
    tol = mode == :sigma ? Float64.(M[:, isd]) : Float64.((M[:, i95] .- M[:, i05]) ./ 2)
    n == 18 && return res, tol
    return [res[k] for k in 1:6 for _ in 1:3], [tol[k] for k in 1:6 for _ in 1:3]
end

# Diagnóstico de la última búsqueda (qué archivos se probaron y por qué se descartaron)
const RES_DIAG = String[]

# Si no se encuentra el residuo por defecto se deja NaN y solo fallan los casos que lo necesiten
function load_residuo(mode)
    empty!(RES_DIAG)
    cands = _candidatos_residuo()
    if isempty(cands)
        push!(RES_DIAG, "ningún .csv con «residuo» en el nombre bajo $MC_ROOT_FIT")
        @warn "No hay CSV de residuo en $MC_ROOT_FIT. Elige la carpeta en el editor de planes."
        return nothing
    end
    for f in cands
        try
            r = leer_residuo_csv(f, mode)
            @info "Residuo por defecto del aula: $f"
            return r
        catch e
            push!(RES_DIAG, f * "  →  " * first(sprint(showerror, e), 200))
        end
    end
    @warn "Ningún CSV de residuo es válido" intentos = RES_DIAG
    return nothing
end

const _rd = load_residuo(TOL_MODE)
const RES_DEF_OK = _rd !== nothing
const RES_DEF  = RES_DEF_OK ? (Vector{Float64}(_rd[1]), Vector{Float64}(_rd[2])) :
                              (fill(NaN, 18), fill(NaN, 18))
const RESIDUO  = Ref{Vector{Float64}}(RES_DEF[1])
const TOL_AULA = Ref{Vector{Float64}}(RES_DEF[2])
const AULA = (fcs = Float64.(THIRDS),)

function set_residuo!(res, tol)
    if length(res) == 6 && length(tol) == 6
        r6, t6 = Float64.(res), Float64.(tol)
        RESIDUO[]  = [r6[k] for k in 1:6 for _ in 1:3]
        TOL_AULA[] = [t6[k] for k in 1:6 for _ in 1:3]
    elseif length(res) == 18 && length(tol) == 18
        RESIDUO[]  = Vector{Float64}(res)
        TOL_AULA[] = Vector{Float64}(tol)
    else
        error("Residuo y tolerancia: 18 valores (100…5k por tercios) o 6 octavas (compatibilidad)")
    end
end
set_residuo!(t::Tuple) = set_residuo!(t[1], t[2])

# Controles por caso (los fija run_config, siempre en serie, antes de la zona paralela)
const RES_SHIFT = Ref(0.0)                 # desplazamiento del residuo en unidades de TOL_AULA
const TOL_SCALE = Ref(1.0)                 # multiplicador global de la tolerancia del aula
const TOL_VEC   = Ref{Vector{Float64}}(ones(18))       # multiplicador de la tolerancia por tercio
const W_LOSS    = Ref{Vector{Float64}}(copy(W_AULA))   # pesos del aula (18 tercios)
const WF_LOSS   = Ref{SV6}(SV6(ones(6)))               # pesos de la ficha (6 octavas)
const DELTA_FEM = Ref{Vector{Float64}}(zeros(18))      # corrección del FEM por tercio (por caso)
aula_target_real() = RESIDUO[] .+ RES_SHIFT[] .* TOL_AULA[]
aula_target()   = aula_target_real() .- DELTA_FEM[]
aula_tol()         = TOL_AULA[] .* TOL_SCALE[] .* TOL_VEC[]

# Corrección FEM: lee fem/fem_delta.csv y desplaza el objetivo del aula en -delta
const FEM_DELTA_TABLE = Dict{String, Vector{Float64}}()
const CASE_ONLY = Ref(String[])            # si no está vacío, run_all solo corre esos casos

function set_fem_delta!(path::AbstractString; amort::Real = 1.0)
    empty!(FEM_DELTA_TABLE)
    isempty(path) && return 0
    isfile(path) || (@warn "No existe $path"; return 0)
    M, hdr = readdlm(path, ','; header = true)
    ix = Dict(strip(string(h)) => i for (i, h) in enumerate(vec(hdr)))
    col = haskey(ix, "delta_total") ? "delta_total" : "delta_fem"
    for r in 1:size(M, 1)
        Int(M[r, ix["parcial"]]) == 1 && continue
        name = String(M[r, ix["caso"]])
        k = findfirst(==(Int(M[r, ix["fc_Hz"]])), OCT_FC)
        k === nothing && continue
        v = get!(FEM_DELTA_TABLE, name, zeros(6))
        v[k] = amort * Float64(M[r, ix[col]])
    end
    return length(FEM_DELTA_TABLE)
end

# Espacio de parámetros
const PSPACE = [
    (:sigma, 5e3,  6e4,   true,  2e4),      #  1
    (:phi,   0.50, 0.96,  false, 0.92),     #  2
    (:alpha, 1.0,  1.6,   false, 1.2),      #  3
    (:cL,    0.6,  2.0,   true,  1.1),      #  4
    (:rL,    1.0,  3.0,   false, 2.0),      #  5
    (:rK,    1.0,  6.0,   false, 2.0),      #  6
    (:Rf,    0.0,  800.0, false, 0.0),      # 7  fijo en 0
    (:th0,   35.0, 60.0,  false, 45.0),     #  8
    (:sth,   8.0,  25.0,  false, 16.0),     #  9
    (:thmin, 10.0, 35.0,  false, 30.0),     # 10
    (:ms,    0.0,  0.30,  false, 0.09),     # 11  fijo en 90 g/m^2
    (:dA,    0.70, 0.90,  false, 0.80),     # 12  profundidad máxima
    (:f2,    0.0,  0.8,   false, 0.0),      # 13  fracción en la zona curva
    (:d2,    0.40, 0.50,  false, 0.45),     # 14  plenum común (nivel de nervio)
    (:E,     5e6,  5e8,   true,  20e6),     # 15
    (:fv,    0.0,  0.7,   false, 0.0),      # 16  fracción bajo el nervio (a d2)
    (:dloss, 0.0,  0.15,  false, 0.0),      # 17  pérdidas del plenum del aula (delta)
    (:Lp,  0.30, 0.60,  false, 0.40),   # 18  semiperiodo de celda [m]
    (:Rc,  0.0,  1e4,   false, 0.0),    # 19  resistencia de acoplo por nervio [Rayl]
    (:mc,  0.0,  5.0,   false, 0.0),    # 20  masa de acoplo [kg/m^2]
    (:wn,  0.0,  0.30,  false, 0.0),    # 21  anchura efectiva del nervio [m] (0 = L - w1)
    (:PA,  0.0,  2.0,   false, 0.0),    # 22  P_e/A_c [1/m]
    (:Re,  0.0,  1e4,   false, 0.0),    # 23  resistencia de borde [Pa s/m^2]
    (:me,  0.0,  5.0,   false, 0.0),    # 24  masa de borde [kg/m^3]
    # Cara de fábrica de la placa (en el ensayo ISO 354 de la ficha): siempre película permeable en paralelo. 0 = sin cara
    (:Rf_fab, 0.0, 5000.0, false, 0.0), # 25  resistencia de la cara de fábrica [Rayl]
    (:ms_fab, 0.0, 0.40,   false, 0.0), # 26  masa de la cara de fábrica [kg/m^2]
    # Cara por áreas (opts.cara = :areas, ver S.CaraAreas): placa fisurada con piel pintada.
    # Fábrica (ficha): tau, b, t, m. Aula (repintada): tau k_tau, b k_b, t + dm/rho_pintura, m + dm
    (:tau_f,  0.02, 0.60,   false, 0.20),  # 27  fracción abierta de la cara de fábrica
    (:b_f,    5e-6, 1e-3,   true,  5e-5),  # 28  anchura de las rendijas [m]
    (:m_f,    0.02, 0.80,   false, 0.15),  # 29  masa de la piel de fábrica [kg/m^2]
    (:t_f,    5e-4, 5e-3,   false, 2e-3),  # 30  profundidad de las rendijas [m] (fija por defecto)
    (:k_tau,  0.02, 1.0,    false, 1.0),   # 31  fracción de rendijas que siguen abiertas tras repintar
    (:k_b,    0.2,  1.0,    false, 1.0),   # 32  estrechamiento de las rendijas por la repintura
    (:dm,     0.0,  0.40,   false, 0.0),   # 33  masa añadida por la repintura [kg/m^2]
]
const NP = length(PSPACE)
const IPHI, IALPHA, ICL, IRL = 2, 3, 4, 5
const IRF, IMS, IDA, IF2, ID2, IE, IFV, IDL = 7, 11, 12, 13, 14, 15, 16, 17
const ILP, IRC, IMC, IWN, IPA, IRE, IME = 18, 19, 20, 21, 22, 23, 24
const IRFF, IMSF = 25, 26

# Película del aula. Con opts.aula_sobre_ficha = true, Rf y ms del aula se suman a la cara de fábrica
# (Rf_aula = Rf_fab + Rf, ms_aula = ms_fab + ms): la cara del aula nunca es más abierta ni más ligera.
film_aula(p, opts) = get(opts, :aula_sobre_ficha, false) ? (p[IRFF] + p[IRF], p[IMSF] + p[IMS]) :
                                                           (p[IRF], p[IMS])

# Cara POR ÁREAS (opts.cara = :areas): sustituye a Rf/ms en la ficha y en el aula.
const ITAUF, IBF, IMF, ITF, IKTAU, IKB, IDM = 27, 28, 29, 30, 31, 32, 33
const RHO_PINTURA = 1400.0          # kg/m^3, pintura plástica seca: dm/rho engrosa la piel
usa_areas(opts) = get(opts, :cara, :pelicula) == :areas
cara_ficha(p, air) = S.cara_areas(p[ITAUF], p[IBF], p[ITF], p[IMF], air)
cara_aula(p, air)  = S.cara_areas(p[ITAUF] * p[IKTAU], p[IBF] * p[IKB],
                                  p[ITF] + p[IDM] / RHO_PINTURA, p[IMF] + p[IDM], air)

# (Rf, ms, film) que ven los modelos en cada conjunto; con caras por áreas Rf y ms no se usan
pelicula_ficha(p, opts, air) = usa_areas(opts) ? (0.0, 0.0, cara_ficha(p, air)) :
                                                 (p[IRFF], p[IMSF], :paralelo)
function pelicula_aula(p, opts, air)
    usa_areas(opts) && return (0.0, 0.0, cara_aula(p, air))
    Rf, ms = film_aula(p, opts)
    return (Rf, ms, FILM_MODE[])
end

# Igual, pero con Rf y ms equivalentes de baja frecuencia si la cara es por áreas (informes, CSV)
function pelicula_aula_eq(p, opts, air)
    Rf, ms, FL = pelicula_aula(p, opts, air)
    FL isa S.CaraAreas || return (Rf, ms, FL)
    e = S.cara_equivalente(FL)
    return (e.Rf, e.ms, FL)
end

# Rangos activos de un caso (solo lectura dentro de la zona paralela)
const BOUNDS = Dict{Int, Tuple{Float64, Float64}}()
rng(i) = haskey(BOUNDS, i) ? BOUNDS[i] : (PSPACE[i][2], PSPACE[i][3])

const G_MAT   = [1, 2, 3, 4, 5, 6]
const REG_IDX = G_MAT

# react va dentro de opts para no depender de estado global
const OPTS0 = (d_ficha = 0.4, edge = 0.0, rho_mode = :acoplada, h = H_SAMPLE,
               react = :cavity_local)

rho1_of(phi, mode) = mode == :acoplada ? (1 - phi) * RHO_S : RHO1

const PVec = SVector{NP, Float64}

# Inversa de make_p para un parámetro libre: valor -> u (recortado un poco dentro del rango)
const START_SPREAD = parse(Float64, get(ENV, "START_SPREAD", "0.6"))
function u_de_valor(i, v)
    lo, hi = rng(i)
    s = PSPACE[i][4] ? (log(v) - log(lo)) / (log(hi) - log(lo)) : (v - lo) / (hi - lo)
    s = clamp(s, 1e-4, 1 - 1e-4)
    return log(s / (1 - s))
end

function make_p(u, fidx, fixed)::PVec
    p = MVector{NP, Float64}(undef)
    @inbounds for i in 1:NP
        p[i] = PSPACE[i][5]
    end
    for (i, v) in fixed
        p[i] = v
    end
    for (k, i) in enumerate(fidx)
        lg = PSPACE[i][4]
        lo, hi = rng(i)
        s = 1 / (1 + exp(-clamp(u[k], -12.0, 12.0)))
        p[i] = lg ? exp(log(lo) + s * (log(hi) - log(lo))) : lo + s * (hi - lo)
    end
    return PVec(p)
end

# Devuelve (bulks, phib, d); airs = (aula = ..., ficha = ...). Lambda y k0' se calculan con el aire del aula.
# need_a / need_f: solo se construye lo que se usa. freqs: F_GRID por defecto (el FEM usa otra rejilla)
function material_bulk(p, airs, opts; need_a = true, need_f = true, freqs = F_GRID)
    sigma, phi, tort, cL, rL, rK = p[1], p[2], p[3], p[4], p[5], p[6]
    ref  = airs.aula
    Lambda    = cL * sqrt(8 * ref.eta * tort / (sigma * phi))
    k0p  = rK * ref.eta / sigma
    rho1 = rho1_of(phi, opts.rho_mode)
    mk(air) = biot_bulk_waves(freqs, sigma, phi, tort, Lambda, rL * Lambda, k0p,
                              rho1, p[IE], POISSON, ETA_S, air)
    bulks = (aula  = need_a ? mk(airs.aula)  : nothing,
             ficha = need_f ? mk(airs.ficha) : nothing)
    Lam, Lamp = Lambda, rL * Lambda
    return bulks, biot_porosity(phi, nothing),
           (; sigma, phi, tort, Lambda = Lam, Lambdap = Lamp, k0p, rho1)
end

# Perfil de profundidades: [(profundidad, peso de área)]
const SLOPE_T = (0.0, 0.5, 1.0)
const SLOPE_W = (1/6, 4/6, 1/6)                        # Simpson (rampa)
const GL_T = (0.5 - 0.5 * 0.8611363116, 0.5 - 0.5 * 0.3399810436,
              0.5 + 0.5 * 0.3399810436, 0.5 + 0.5 * 0.8611363116)   # Gauss-Legendre 4 pts
const GL_W = (0.5 * 0.3478548451, 0.5 * 0.6521451549,
              0.5 * 0.6521451549, 0.5 * 0.3478548451)

# Tres grupos (modo :curve; :discrete ignora fv): fv a d2 (bajo el nervio), f2 curva d2 -> dA, 1 - fv - f2 a dA (bajo la clave)
function depth_profile(dA, f2, d2, fv = 0.0)
    f2 <= 1e-4 && fv <= 1e-4 && return [(dA, 1.0)]
    PROFILE[] == :discrete && return [(dA, 1 - f2), (d2, f2)]
    d2e = min(d2, dA)
    wA  = max(0.0, 1 - f2 - fv)
    tot = wA + f2 + fv
    wA, f2n, fvn = wA / tot, f2 / tot, fv / tot
    prof = Tuple{Float64, Float64}[]
    wA  > 1e-4 && push!(prof, (dA, wA))
    fvn > 1e-4 && push!(prof, (d2e, fvn))
    if PROFILE[] == :curve
        for (t, w) in zip(GL_T, GL_W)
            s = 1 - (1 - t)^CURVE_P[]
            push!(prof, (d2e + s * (dA - d2e), f2n * w))
        end
    else
        for (t, w) in zip(SLOPE_T, SLOPE_W)
            push!(prof, (d2e + t * (dA - d2e), f2n * w))
        end
    end
    return prof
end

# Predicción del modelo
function predict(p, airs, sets, opts; extra = false)
    coupled = COUPLED[]
    need_f = (:ficha in sets) || extra
    need_a = (:aula  in sets) || extra
    # Biot del aula: se necesita siempre (columnas independientes, o la capa exacta del acoplado)
    bulks, phib, d = material_bulk(p, airs, opts; need_a = need_a, need_f = need_f)
    bulk_a, bulk_f = bulks.aula, bulks.ficha
    air_a,  air_f  = airs.aula,  airs.ficha
    # película del aula (sola, sumada a la de fábrica o cara por áreas) y su topología
    Rf, ms, FL = pelicula_aula(p, opts, air_a)
    Rff, msf, FLF = pelicula_ficha(p, opts, air_f)
    th0, sth, thmin = p[8], p[9], p[10]
    dA, f2, d2, fv = p[IDA], p[IF2], p[ID2], p[IFV]
    dl = p[IDL]                         # pérdidas del plenum del aula (la ficha usa 0)
    rc = opts.react                     # reacción de la cavidad del aula
    wfun = theta -> exp(-(theta - deg2rad(th0))^2 / (2 * deg2rad(sth)^2))
    out = Dict{Any, Any}()
    prof = depth_profile(dA, f2, d2, fv)

    mixed(g) = sum(w .* real.(g(dd)) for (dd, w) in prof)

    if need_f
        # Ficha ISO 354: plenum continuo, reacción extendida y cara de fábrica (Rf_fab en paralelo con i w ms_fab; 0 = sin cara)
        a = alpha_diffuse(bulk_f, phib, opts.h, air_f; theta_max_deg = 78,
                          dtheta_deg = 2.0, d_air = opts.d_ficha, Rf = Rff, ms = msf,
                          dloss = 0.0, react = :extended, film = FLF)
        out[:ficha] = octave_means(real.(a))
    end
    if need_a
        # modelo de columnas independientes con Biot (aula_local si el aula es acoplada)
        room_alpha(thmax) = mixed(dd -> alpha_weighted(bulk_a, phib, opts.h, air_a, wfun;
                                  theta_min_deg = thmin, theta_max_deg = thmax,
                                  dtheta_deg = 2.0, d_air = dd, Rf = Rf, ms = ms,
                                  dloss = dl, react = rc, film = FL))
        local cc, zs
        if coupled
            cc = CCACHE[]
            cc === nothing && error("COUPLED activo pero no hay caché de cavidad")
            # Capa exacta de fluido equivalente: la misma que usa la GUI (AbsorcionCore)
            zs = S.slab_layers(bulk_a, opts.h, Rf, ms; frame = FRAME_MODE[], film = FL)
            fine = OBJ[] == :paris ? [qparis(cc, zs)] :
                   [qweighted(cc, zs, thmin, thmax, th0, sth) for (_, thmax) in ROOMS]
        else
            fine = OBJ[] == :paris ?
                   [mixed(dd -> alpha_diffuse(bulk_a, phib, opts.h, air_a; theta_max_deg = 78,
                                              dtheta_deg = 2.0, d_air = dd, Rf = Rf, ms = ms,
                                              dloss = dl, react = rc, film = FL))] :
                   [room_alpha(thmax) for (_, thmax) in ROOMS]
        end
        out[:aula]   = aula_bands(fine[1])
        out[:aula_f] = fine[1]
        if extra
            # columna "peq.": siempre el modelo ponderado por ángulos (aunque el objetivo sea Paris)
            out[(:small, :w)] = OBJ[] == :paris ?
                (coupled ? aula_bands(qweighted(cc, zs, thmin, ROOMS[1][2], th0, sth)) :
                           aula_bands(room_alpha(ROOMS[1][2]))) : out[:aula]
            if coupled
                out[:paris]  = aula_bands(qparis(cc, zs))
                out[:normal] = aula_bands(CavAc.alpha_normal_f(cc, zs))
                loc = [aula_bands(room_alpha(thmax)) for (_, thmax) in ROOMS]
                out[:aula_local] = mean(loc)
                an = mixed(dd -> alpha_at_angle(0.0, bulk_a, phib, opts.h, air_a; d_air = dd,
                                                Rf = Rf, ms = ms, dloss = dl, react = rc, film = FL))
                out[:normal_biot] = octave_means(an)
            else
                ap = mixed(dd -> alpha_diffuse(bulk_a, phib, opts.h, air_a; theta_max_deg = 78,
                                               dtheta_deg = 2.0, d_air = dd, Rf = Rf, ms = ms,
                                               dloss = dl, react = rc, film = FL))
                an = mixed(dd -> alpha_at_angle(0.0, bulk_a, phib, opts.h, air_a; d_air = dd,
                                                Rf = Rf, ms = ms, dloss = dl, react = rc, film = FL))
                # tercios (18), igual que en el caso acoplado; normal_biot en octavas (6)
                out[:paris]       = aula_bands(ap)
                out[:normal]      = aula_bands(an)
                out[:normal_biot] = octave_means(an)
            end
        end
    end
    return out, d
end

# Errores
function ficha_bounds()
    ENVELOPE[] ? (FICHA_MIN[] .* (1 - TOL_FICHA[]), FICHA_MAX[] .* (1 + TOL_FICHA[])) :
                 (FICHA_T[]   .* (1 - TOL_FICHA[]), FICHA_T[]   .* (1 + TOL_FICHA[]))
end

const SHAPE_REG = Ref(0.0)
const SHAPE_TOL = 0.03

function shape_loss(a3, t3, w)
    s = 0.0; sw = 0.0
    for i in 2:length(a3)
        wi = min(w[i], w[i-1]); wi > 0 || continue
        e = ((a3[i] - a3[i-1]) - (t3[i] - t3[i-1])) / SHAPE_TOL
        s += wi * e^2; sw += wi
    end
    return s / sw
end

const PK_MARG = 0.03     # el pico debe superar al resto en al menos esto
peak_excess_m(a3) = max(0.0, maximum(a3[IPK_OUT]) + PK_MARG - maximum(a3[IPK_IN]))

peak_excess(a3) = max(0.0, maximum(a3[IPK_OUT]) - maximum(a3[IPK_IN]))

function set_loss(s, pr, opts)
    if s == :ficha
        lo, hi = ficha_bounds()
        centro = (lo .+ hi) ./ 2
        escala = max.((hi .- lo) ./ 2, 0.05)
        wf = WF_LOSS[]
        return sum(wf .* ((pr[:ficha] .- centro) ./ escala).^2) / sum(wf)
    else
        e  = (pr[:aula] .- aula_target()) ./ aula_tol()
        wa = W_LOSS[]
        l0 = sum(wa .* e.^2) / sum(wa)
        a3 = third_means(pr[:aula_f])
        PK_REG[]    > 0 && (l0 += PK_REG[]    * (peak_excess_m(a3) / PK_SCALE)^2)
		VAL_REG[]   > 0 && (l0 += VAL_REG[]   * (valley_excess(a3) / PK_SCALE)^2)
		SHAPE_REG[] > 0 && (l0 += SHAPE_REG[] * shape_loss(a3, aula_target(), W_LOSS[]))
        return l0
    end
end

const LOGGED = Threads.Atomic{Bool}(false)

function loss(u, fidx, airs, sets, fixed, opts)
    try
        p = make_p(u, fidx, fixed)
        pr, d = predict(p, airs, sets, opts)
        any(v -> any(!isfinite, v), values(pr)) && return 1e3
        tot = sum(W_SET[s] * set_loss(s, pr, opts) for s in sets) / sum(W_SET[s] for s in sets)
        ks  = [k for k in eachindex(fidx) if fidx[k] in REG_IDX]
        isempty(ks) || (tot += REG * mean(u[k]^2 for k in ks))
        rhos = d.rho1 / (1 - d.phi)
        tot += RHOS_REG * (max(0.0, rhos - RHOS_MAX) / 500.0)^2
        return isfinite(tot) ? tot : 1e3
    catch e
        e isa InterruptException && rethrow()
        if !Threads.atomic_xchg!(LOGGED, true)
            @warn "loss falló (se devuelve 1e3)" exception = (e, catch_backtrace())
        end
        return 1e3
    end
end

# Ajuste: los arranques se ejecutan en paralelo
const RunT = NamedTuple{(:loss, :u), Tuple{Float64, Vector{Float64}}}

function fit(; free, sets, fixed = Dict{Int, Float64}(), opts = OPTS0,
             nstarts = NSTARTS, seed = 1, iters = ITERS, screen = false, start = nothing)
    airs = (aula  = air_properties(AIR_AULA_T,  AIR_AULA_P),
            ficha = air_properties(AIR_FICHA_T, AIR_FICHA_P))
    fidx = [i for i in free if !haskey(fixed, i)]
    if isempty(fidx)      # nada que optimizar: se evalúa el punto fijo
        l = loss(Float64[], fidx, airs, sets, fixed, opts)
        return (p = make_p(Float64[], fidx, fixed), fidx = fidx, loss = l, air = airs,
                sets = sets, opts = opts, fixed = fixed,
                runs = [(loss = l, u = Float64[])])
    end
    nf = length(fidx)
    f = u -> loss(u, fidx, airs, sets, fixed, opts)
    nit = screen ? iters : max(iters, 250 * nf)

    # Puntos iniciales en serie y con RNG propio: reproducibles con cualquier número de hilos
    rg = Xoshiro(seed)
    # Con start (p. ej. el mejor de otro ajuste) el arranque 1 sale de ahí y el resto son perturbaciones a su alrededor (START_SPREAD)
    u0s = Vector{Vector{Float64}}(undef, nstarts)
    uini = start === nothing ? zeros(nf) : [haskey(start, i) ? u_de_valor(i, start[i]) : 0.0 for i in fidx]
    for k in 1:nstarts
        u0s[k] = k == 1 ? copy(uini) :
                 start === nothing ? clamp.(randn(rg, nf), -2, 2) :
                 uini .+ clamp.(START_SPREAD .* randn(rg, nf), -2, 2)
    end

        runs  = Vector{RunT}(undef, nstarts)
    nfail = Threads.Atomic{Int}(0)
    ndone = Threads.Atomic{Int}(0)
    its   = zeros(Int, nstarts)          # iteraciones acumuladas por arranque
    bestv = fill(Inf, nstarts)           # mejor pérdida vista por arranque
    t0fit = time(); lastp = Ref(t0fit); plock = ReentrantLock()
    function progreso(force = false)
        lock(plock) do
            (force || time() - lastp[] >= PROG_EVERY) || return
            lastp[] = time()
            fin = [v for v in bestv if isfinite(v)]
            @printf("    [ajuste %5.1f min] arranques terminados %d/%d | iter. media %d (tope %d) | mejor pérdida %.4g | RAM libre %.1f GB\n",
                    (time() - t0fit) / 60, ndone[], nstarts, round(Int, mean(its)), 2 * nit,
                    isempty(fin) ? NaN : minimum(fin), Sys.free_memory() / 2^30)
            flush(stdout)
        end
    end

    @threads :dynamic for k in 1:nstarts
                try
            base = 0
            cb = st -> (its[k] = base + st.iteration; bestv[k] = min(bestv[k], st.value);
                        screen || progreso(); false)
            opt  = Optim.Options(iterations = nit, time_limit = TIME_LIMIT, callback = cb)
            res  = Optim.optimize(f, u0s[k], NelderMead(), opt)
            if screen        # cribado: una sola pasada, sin segunda optimización
                l = Optim.minimum(res)
                runs[k] = (loss = isfinite(l) ? l : Inf, u = copy(Optim.minimizer(res)))
            else
                base = Optim.iterations(res)
                res2 = Optim.optimize(f, Optim.minimizer(res), NelderMead(), opt)
                l = Optim.minimum(res2)
                runs[k] = (loss = isfinite(l) ? l : Inf, u = copy(Optim.minimizer(res2)))
            end
        catch e
            Threads.atomic_add!(nfail, 1)
            @warn "arranque $k falló y se descarta" exception = (e, catch_backtrace())
            runs[k] = (loss = Inf, u = copy(u0s[k]))
        end
        Threads.atomic_add!(ndone, 1)
        screen || progreso(true)
    end
    nfail[] > 0 && println("  [", nfail[], " de ", nstarts, " arranques fallaron y se descartaron]")
    sort!(runs, by = r -> r.loss)
    best = runs[1]
    isfinite(best.loss) || error("Todos los arranques fallaron o dieron pérdida no finita")
    return (p = make_p(best.u, fidx, fixed), fidx = fidx, loss = best.loss, air = airs,
            sets = sets, opts = opts, fixed = fixed, runs = runs)
end

function dispersion(r)
    rows = NamedTuple[]
    good = [x for x in r.runs if isfinite(x.loss) && x.loss <= 1.15 * r.runs[1].loss + 1e-4]
    println("  Arranques equivalentes (pérdida ≤ 1.15·mejor): ", length(good), " de ", length(r.runs))
    length(good) < 2 && return rows
    P = [make_p(x.u, r.fidx, r.fixed) for x in good]
    for i in r.fidx
        nm, lg = PSPACE[i][1], PSPACE[i][4]
        lo, hi = rng(i)
        v = [q[i] for q in P]
        spread = lg ? (log(maximum(v)) - log(minimum(v))) / (log(hi) - log(lo)) :
                      (maximum(v) - minimum(v)) / (hi - lo)
        flag = spread > 0.25 ? "  ← poco identificable" : ""
        println("    ", rpad(string(nm), 7), round(minimum(v), sigdigits = 3), " – ",
                round(maximum(v), sigdigits = 3), flag)
        push!(rows, (param = nm, vmin = minimum(v), vmax = maximum(v), lo = lo, hi = hi,
                     spread = spread, flag = spread > 0.25))
    end
    return rows
end

slugify(name) = strip(replace(lowercase(name), r"[^a-z0-9]+" => "_"), '_')

# Volcado a CSV de un caso
function save_case(name, pr, a3, target)
    mkpath(OUT_DIR)
    slug = slugify(name)
    open(joinpath(OUT_DIR, slug * "_tercios.csv"), "w") do io
        println(io, "fc_Hz,residuo_objetivo,residuo_modelo,aula_peq,aula_paris,aula_normal,peso_aula")
        for i in eachindex(THIRDS)
            @printf(io, "%d,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f\n", THIRDS[i],
                    target[i], pr[:aula][i], pr[(:small, :w)][i],
                    pr[:paris][i], pr[:normal][i], W_LOSS[][i])
        end
    end
    open(joinpath(OUT_DIR, slug * "_ficha_octavas.csv"), "w") do io
        println(io, "fc_Hz,ficha_modelo,ficha_objetivo")
        for i in eachindex(OCT_FC)
            @printf(io, "%d,%.5f,%.5f\n", OCT_FC[i], pr[:ficha][i], FICHA_T[][i])
        end
    end
end

# alfa normal sobre el perfil de plenum con la capa exacta (ABCD completo), en octavas
function layer_alpha_normal(lays, air, prof)
    Z0 = air.rho0 * air.c0
    a  = zeros(length(F_GRID))
    for (dd, w) in prof, (i, f) in enumerate(F_GRID)
        L  = lays[i]; omega = 2pi * f
        kc = omega * sqrt(L.rho / L.K)
        ssz = abs(kc) < 1e-12 ? L.h : sin(kc * L.h) / kc
        A  = cos(kc * L.h)
        B  = im * omega * L.rho * ssz
        C  = im * kc^2 * ssz / (omega * L.rho)
        Zcav = -im * Z0 * cot(omega * dd / air.c0)
        Z  = (A * Zcav + B) / (C * Zcav + A) + L.Zf
        a[i] += w * (1 - abs2((Z - Z0) / (Z + Z0)))
    end
    return octave_means(a)
end

# Escribe <slug>_layer.csv (entrada del FEM) y compara con la columna normal de Biot (octavas).
# Columnas: f_Hz, Re_rho, Im_rho, Re_K, Im_K, h_m, Rf_Rayl, ms_kgm2, Re_Zf, Im_Zf. Convención exp(+i w t): kc^2 = w^2 rho/K, Zc^2 = rho K.
# Zf es la impedancia de la película ya con su topología: el FEM debe usar Zf, no rehacerla con Rf y ms.
function export_layer(slug, p, airs, opts, pr)
    mkpath(OUT_DIR)
    fz = collect(50.0:5.0:6000.0)
    bk, _, _ = material_bulk(p, airs, opts; need_a = true, need_f = false, freqs = fz)
    Rfa, msa, FLa = pelicula_aula_eq(p, opts, airs.aula)   # película efectiva del aula
    lay = S.slab_layers(bk.aula, opts.h, Rfa, msa; film = FLa)
    layer_file = slug * "_layer.csv"
    open(joinpath(OUT_DIR, layer_file), "w") do io
        println(io, "f_Hz,Re_rho,Im_rho,Re_K,Im_K,h_m,Rf_Rayl,ms_kgm2,Re_Zf,Im_Zf")
        for (f, L) in zip(fz, lay)
            @printf(io, "%.3f,%.10g,%.10g,%.10g,%.10g,%.8g,%.8g,%.8g,%.10g,%.10g\n", f,
                    real(L.rho), imag(L.rho), real(L.K), imag(L.K), L.h, Rfa, msa,
                    real(L.Zf), imag(L.Zf))
        end
    end
    err = NaN
    try
        prof = depth_profile(p[IDA], p[IF2], p[ID2], p[IFV])
        bkg, _, _ = material_bulk(p, airs, opts; need_a = true, need_f = false)
        a    = layer_alpha_normal(S.slab_layers(bkg.aula, opts.h, Rfa, msa; film = FLa),
                                  airs.aula, prof)
        dif  = a .- pr[:normal_biot]                 # 6 octavas
        err  = maximum(abs.(dif[2:6]))               # octavas 250-4k
        println("\nCapa exacta para FEM (fluido equivalente JCAL, marco rígido, con rama paralelo) → ", layer_file)
        println("  α normal con la capa vs ajuste (Biot), dif. por banda 250…4k: ",
                join([@sprintf("%+.3f", dif[i]) for i in 2:6], "  "),
                "   |máx| = ", @sprintf("%.3f", err),
                err > 0.05 ? "   ← el marco de Biot (libre) importa: la capa de marco rígido no es equivalente" : "")
    catch e
        @warn "chequeo de la capa falló" exception = e
    end
    return layer_file, err
end

# Caché de la cavidad acoplada de un caso (geometría fija)
function case_geom(c)
    gv(i) = get(c.fixed, i, PSPACE[i][5])
    return CavAc.Geom(Lp = get(c.fixed, ILP, LP_CELDA), dA = gv(IDA), d2 = gv(ID2), fv = gv(IFV), f2 = gv(IF2),
                      curvep = c.curvep, form = CURVE_FORM)
end

case_ext(c) = CavAc.Ext(Rc = get(c.fixed, IRC, 0.0), mc = get(c.fixed, IMC, 0.0),
                        wn = get(c.fixed, IWN, 0.0), PA = get(c.fixed, IPA, 0.0),
                        Re = get(c.fixed, IRE, 0.0), me = get(c.fixed, IME, 0.0))

case_thmin(c) = get(c.fixed, 10, PSPACE[10][5])

# Nodos angulares del caso, con la misma tupla de cuadratura que el solver (QUAD[]) para que estén en la caché
function build_ccache(c; res = CC_FAST, extra = false, quad = QUAD[])
	store_Y = false
    air = air_properties(AIR_AULA_T, AIR_AULA_P)
    thmin = case_thmin(c)
    th = Float64[]
    if c.obj == :ponderada || extra
        for (_, thmax) in ROOMS
            append!(th, CavAc.weighted_nodes(thmin, thmax; dth = quad.dth, rule = quad.rule,
                                             npan = quad.wnpan, order = quad.order))
        end
    end
    if extra || c.obj == :paris
        push!(th, 0.0)
        append!(th, CavAc.paris_nodes_for(78.0; dth = quad.dthp, rule = quad.rule,
                                          npan = quad.pnpan, order = quad.order))
    end
        return CavAc.get_cache(case_geom(c), F_GRID, th; rho0 = air.rho0, c0 = air.c0,
                           M = res.M, N = res.N, nc = res.nc,
                           delta = get(c.fixed, IDL, 0.0), ext = case_ext(c))
end

# Informe
rmse(m, t) = sqrt(mean((m .- t) .^ 2))
r2(x) = round(x, digits = 2)

function report(r, name = "caso")
    p, opts = r.p, r.opts
    coupled = COUPLED[]
    trunc_max = NaN
    cfull = nothing
    ia = findall(>(0), W_LOSS[])          # tercios evaluables de este caso (peso > 0)
    thmax_l = length(ROOMS) >= 2 ? ROOMS[2][2] : NaN
    if coupled
        # alta resolución para el informe; el modelo rápido (el del ajuste) se guarda aparte
        QUAD[] = QUAD_FAST
        pr_fast, _ = predict(p, r.air, [:aula], opts)
        tc = time()
        QUAD[] = QUAD_FULL
        cfull = build_ccache(r.cfg; res = CC_FULL, extra = true, quad = QUAD_FULL)
        CCACHE[] = cfull
        @printf("  [caché acoplada de alta resolución: %.1f s]\n", time() - tc)
    end
    pr, d = predict(p, r.air, [:ficha, :aula], opts; extra = true)
    coupled && (trunc_max = maximum(abs.(pr_fast[:aula][ia] .- pr[:aula][ia])))
	let
    e  = (pr[:aula] .- aula_target()) ./ aula_tol()
    wa = W_LOSS[]
    a3 = third_means(pr[:aula_f])
    t_dat = sum(wa .* e.^2) / sum(wa)
    t_pk  = PK_REG[]  * (peak_excess_m(a3) / PK_SCALE)^2
    t_val = VAL_REG[] * (valley_excess(a3) / PK_SCALE)^2
    t_shp = SHAPE_REG[] > 0 ? SHAPE_REG[] * shape_loss(a3, aula_target(), wa) : 0.0
    t_fic = set_loss(:ficha, pr, opts)
    @printf("  DESGLOSE aula: datos %.3f | pico %.3f | valle %.3f | forma %.3f   ||   ficha %.3f\n",
            t_dat, t_pk, t_val, t_shp, t_fic)
end
    target = aula_target()
    tolv   = aula_tol()
    println("Valores para la interfaz (doble porosidad: Desactivada):")
    println("  σ = ", round(Int, d.sigma), "   φ = ", round(d.phi, digits = 3),
            "   α∞ = ", r2(d.tort), "   Λ = ", round(d.Lambda * 1e6, digits = 0),
            " µm   Λ' = ", round(d.Lambdap * 1e6, digits = 0), " µm   k0' = ",
            round(d.k0p / 1e-10, digits = 1), "e-10 m²   E = ",
            round(p[IE] / 1e6, digits = 1), " MPa")
    rhos = d.rho1 / (1 - d.phi)
    println("  ρ1 = ", round(d.rho1, digits = 0), " kg/m³ (", opts.rho_mode,
            ")   → ρs implícita = ", round(rhos, digits = 0), " kg/m³",
            rhos > RHOS_MAX ? "    mayor que una fibra mineral típica" : "")
    estado(i) = i in r.fidx ? "libre" : "fijo"
    Rfa, msa, _ = pelicula_aula_eq(p, opts, r.air.aula)
    if usa_areas(opts)
        cf, ca = cara_ficha(p, r.air.ficha), cara_aula(p, r.air.aula)
        ef, ea = S.cara_equivalente(cf), S.cara_equivalente(ca)
        cara_txt(c, e) = string("τ = ", round(100c.tau, digits = 1), " % abierto   b = ",
                                round(c.b * 1e6, digits = 1), " µm   t = ", round(c.t * 1e3, digits = 2),
                                " mm   piel m = ", round(Int, c.m * 1e3), " g/m²   [≈ Rf ",
                                round(Int, e.Rf), " Rayl ‖ ms ", round(Int, e.ms * 1e3), " g/m²]")
        println("  Cara POR ÁREAS (rendijas de Stinson + piel estanca como masa):")
        println("    FÁBRICA (ficha): ", cara_txt(cf, ef))
        println("    AULA (repintada): ", cara_txt(ca, ea))
        println("    Repintura: quedan abiertas el ", round(100p[IKTAU], digits = 1), " % de las rendijas (",
                estado(IKTAU), "), anchura ×", round(p[IKB], digits = 2), " (", estado(IKB), "), +",
                round(Int, p[IDM] * 1e3), " g/m² (", estado(IDM), ") ≈ ",
                round(p[IDM] * 1e3 / 65, digits = 1), " manos de ~65 g/m²")
        println("    Libres: τ ", estado(ITAUF), ", b ", estado(IBF), ", m ", estado(IMF), ", t ", estado(ITF))
    elseif get(opts, :aula_sobre_ficha, false)
        println("  Cara de FÁBRICA (ficha, Rf‖iωms): Rf_fab = ", round(p[IRFF], digits = 0), " Rayl (", estado(IRFF),
                ")   ms_fab = ", round(p[IMSF] * 1e3, digits = 0), " g/m² (", estado(IMSF), ")")
        println("  Repintura del aula (se SUMA a la de fábrica): ΔRf = ", round(p[IRF], digits = 0), " Rayl (", estado(IRF),
                ")   Δms = ", round(p[IMS] * 1e3, digits = 0), " g/m² (", estado(IMS), ")")
        println("  Cara del AULA (", FILM_MODE[], "): Rf = ", round(Rfa, digits = 0), " Rayl   ms = ",
                round(msa * 1e3, digits = 0), " g/m²   (interfaz: Rf en Rayl, ms en g/m²)")
    else
        println("  Rf = ", round(p[IRF], digits = 0), " Rayl (", estado(IRF), ")   ms = ",
                round(p[IMS] * 1e3, digits = 0),
                " g/m² (", estado(IMS), ")   (interfaz: Rf en Rayl, ms en g/m²)")
        (p[IRFF] > 0 || p[IMSF] > 0) &&
            println("  Cara de FÁBRICA (solo ficha, Rf‖iωms): Rf_fab = ", round(p[IRFF], digits = 0),
                    " Rayl (", estado(IRFF), ")   ms_fab = ", round(p[IMSF] * 1e3, digits = 0), " g/m² (", estado(IMSF), ")")
    end
    zm = 2pi * 4000 * msa / (r.air.aula.rho0 * r.air.aula.c0)
    (msa > 1e-4 && !usa_areas(opts)) && println("  Chequeo: |ω·ms| a 4 kHz = ", round(zm, digits = 1),
                          " ρ₀c₀   (≈ ", round(msa * 1e3 / 65, digits = 1),
                          " manos de pintura a ~65 g/m² cada una)")
    println("  Ángulos (", any(i -> i in r.fidx, (8, 9, 10)) ? "libres" : "fijos",
            "): θ₀ = ", round(p[8], digits = 1),
            "°  σθ = ", round(p[9], digits = 1), "°  θmín = ", round(p[10], digits = 1),
            "°   θmáx = ", join(["$(string(rm)): $(th)°" for (rm, th) in ROOMS], ", "))
    dlo, dhi = rng(IDA)
    fv, f2 = p[IFV], p[IF2]
    wA = max(0.0, 1 - fv - f2)
    perfil_txt = "   PERFIL (" * string(PROFILE[]) * ", p = " * string(CURVE_P[]) * "): " *
        "$(round(Int, fv * 100)) % bajo nervio a d2 = $(round(Int, min(p[ID2], p[IDA]) * 1e3)) mm, " *
        "$(round(Int, f2 * 100)) % en curva d2→dA, " *
        "$(round(Int, wA * 100)) % bajo clave a dA"
    println("  Plenum aula dA = ", round(p[IDA] * 1e3, digits = 0), " mm (",
            IDA in r.fidx ? "libre" : "fijo", ", rango ",
            round(Int, dlo * 1e3), "–", round(Int, dhi * 1e3), " mm)", perfil_txt)
    println("  Pérdidas del plenum del aula δ = ", round(p[IDL], digits = 3), " (",
            IDL in r.fidx ? "libre" : "fijo", "; ficha: 0)")
    film_txt = usa_areas(opts) ? "cara por áreas (rendijas + piel)" :
               FILM_MODE[] == :paralelo ? "Rf‖iωms (película permeable)" : "Rf + iωms (película estanca, serie)"
    println("  Aula: ", coupled ? "CAVIDAD ACOPLADA 2D (celda 2Lp, Bloch, Floquet; capa exacta, marco " * string(FRAME_MODE[]) * " + " * film_txt * ")" :
                                  "columnas independientes, reacción " * string(opts.react) * "; película " * film_txt,
            "   (ficha: siempre :extended", usa_areas(opts) ? ", cara de fábrica por áreas)" : ", cara de fábrica Rf_fab‖ms_fab si la hay)")
    coupled && println("  Cuadratura: ", FIT_RULE, " (ajuste: Paris ", QUAD_FAST.pnpan, " paneles, ponderada ",
                       QUAD_FAST.wnpan, " paneles; informe: ", QUAD_FULL.pnpan, " y ", QUAD_FULL.wnpan,
                       ")   topes modales ajuste M≤", CC_FAST.M, " N≤", CC_FAST.N,
                       "   informe M≤", CC_FULL.M, " N≤", CC_FULL.N)
    println("  Aire aula: ", AIR_AULA_T, " ºC, ", round(Int, AIR_AULA_P), " Pa   |   aire ficha: ",
            AIR_FICHA_T, " ºC, ", round(Int, AIR_FICHA_P), " Pa")
    println("  Objetivo del ajuste del aula: ", OBJ[] == :paris ?
            "PARIS (campo difuso, 0–78°; θ₀, σθ y θmín no intervienen)" : "ponderado por ángulos")
    println("  Pesos aula = ", collect(W_LOSS[]), "   pesos ficha = ", collect(WF_LOSS[]),
            "   desplazamiento del residuo = ", RES_SHIFT[], " tol")
    any(!=(1.0), TOL_VEC[]) &&
        println("  Escala de tolerancia por tercio (100…5k) = ", round.(collect(TOL_VEC[]), digits = 2))
    println("  Peso del conjunto ficha = ", W_SET[:ficha], "   penalización pico T30 = ", PK_REG[],
            "   penalización valle 2k = ", VAL_REG[],
            "   escala de tolerancia aula = ", TOL_SCALE[])
    any(!=(0), DELTA_FEM[]) &&
        println("  Corrección FEM aplicada al objetivo (−delta por banda): ",
                round.(collect(DELTA_FEM[]), digits = 3))
    for (i, v) in r.fixed
        println("  (fijado: ", PSPACE[i][1], " = ", round(v, sigdigits = 4), ")")
    end
    hits = String[]
    for i in r.fidx
        nm, lg = PSPACE[i][1], PSPACE[i][4]
        lo, hi = rng(i)
        s = lg ? (log(p[i]) - log(lo)) / (log(hi) - log(lo)) : (p[i] - lo) / (hi - lo)
        (s > 0.97 || (s < 0.03 && !(lo == 0.0 && nm in (:f2, :fv, :dloss)))) && push!(hits, string(nm))
    end
    isempty(hits) || println("   parámetros pegados al límite del rango: ", join(hits, ", "))
    disp = dispersion(r)

    lo, hi = ficha_bounds()
    println("\nFICHA (plenum ", round(Int, opts.d_ficha * 1e3), " mm [hipótesis], borde permitido ",
            opts.edge, ", Paris, ",
            usa_areas(opts) ? "con cara de fábrica por áreas (τ = $(round(100p[ITAUF], digits = 1)) %, b = $(round(p[IBF] * 1e6, digits = 1)) µm, m = $(round(Int, 1e3p[IMF])) g/m²)" :
            (p[IRFF] > 0 && p[IMSF] > 0) ? "con cara de fábrica $(round(Int, p[IRFF])) Rayl / $(round(Int, 1e3p[IMSF])) g/m²" : "sin cara de fábrica",
            ") — ", :ficha in r.sets ? "AJUSTADA" : "no usada")
    println(rpad("Hz", 7), rpad("modelo", 9), rpad("objetivo", 10), "rango admitido")
    nin = 0
    for i in 1:6
        m = pr[:ficha][i]
        inside = (lo[i] - opts.edge) <= m <= hi[i]
        nin += inside
        println(rpad(OCT_FC[i], 7), rpad(r2(m), 9), rpad(r2(FICHA_T[][i]), 10),
                r2(lo[i] - opts.edge), "–", r2(hi[i]), inside ? "   ok" : "   fuera")
    end
    rf = rmse(pr[:ficha], FICHA_T[])
    println("RMSE ficha = ", r2(rf), "   bandas dentro de rango: ", nin, "/6")

    w = pr[:aula]
    rn = (w .- target) ./ tolv      # residuo normalizado (modelo - MC)/tol
    println("\nAULA (media de pequeña y grande, dA = ", round(Int, p[IDA] * 1e3), " mm) — ",
            :aula in r.sets ? "AJUSTADA" : "no usada",
            coupled ? "   [modelo ACOPLADO, alta resolución]" : "")
    println(rpad("Hz", 7), rpad("residuo", 9), rpad("obj.", 7), rpad("peq.", 7), rpad("gran.", 7),
            rpad("Paris", 7), rpad("normal", 8), rpad("r/Δ", 8), "OK(pond., tol. por banda)   [n/e = no evaluable]")
    for i in eachindex(AULA.fcs)
        ok = W_LOSS[][i] > 0 ? (abs(w[i] - target[i]) <= tolv[i] ? "sí" : "NO") : "n/e"
        println(rpad(round(Int, AULA.fcs[i]), 7), rpad(r2(target[i]), 9), rpad(r2(w[i]), 7),
                rpad(r2(pr[(:small, :w)][i]), 7), rpad(r2(pr[(:small, :w)][i]), 7),
                rpad(r2(pr[:paris][i]), 7), rpad(r2(pr[:normal][i]), 8),
                rpad(W_LOSS[][i] > 0 ? string(r2(rn[i])) : "—", 8),
                ok, "  (±", r2(tolv[i]), ")")
    end
    ra  = rmse(w[ia], target[ia])
    ra6 = rmse(w[ICT], target[ICT])
    println("RMSE aula (tercios con peso > 0): objetivo [", OBJ[], "] = ", r2(ra), "   Paris = ",
            r2(rmse(pr[:paris][ia], target[ia])), "   normal = ",
            r2(rmse(pr[:normal][ia], target[ia])),
            "   | 6 octavas: ponderada = ", r2(ra6))
    rn_rms = sqrt(mean(rn[ia] .^ 2)); rn_max = maximum(abs.(rn[ia]))
    println("Residuo normalizado r = (modelo − MC)/Δ: RMS = ", r2(rn_rms), "   |máx| = ", r2(rn_max),
            "   bandas con |r|>1: ", count(>(1), abs.(rn[ia])), "/", length(ia))
    println("  Celda Lp = ", p[ILP], " m   nervio: Rc = ", p[IRC], " Rayl, mc = ", p[IMC], " kg/m², wn = ", p[IWN],
            " m   borde: PA = ", p[IPA], " 1/m, Re = ", p[IRE], ", me = ", p[IME])
    rms_loc = NaN
    if coupled
        wl = pr[:aula_local]
        rms_loc = rmse(wl[ia], target[ia])
        println("  Columnas independientes con Biot (aula_local), mismos parámetros: ",
                join([@sprintf("%d:%.2f", OCT_FC[i], wl[ICT[i]]) for i in 2:6], "  "),
                "   RMSE = ", r2(rms_loc))
        println("  acoplado − columnas, por banda 250…4k: ",
                join([@sprintf("%+.2f", w[ICT[i]] - wl[ICT[i]]) for i in 2:6], "  "),
                "   (si es grande, el modelo de columnas no vale para esta geometría)")
        println("  Modelo rápido (usado en el ajuste: topes modales + cuadratura) vs alta resolución: |máx| = ",
                @sprintf("%.3f", trunc_max),
                trunc_max > 0.02 ? "   ← sube CC_FAST_M/CC_FAST_N o FIT_PNPAN" : "")
    end

    a3 = third_means(pr[:aula_f])
    println("\nα aula (ponderada) por tercios: ",
            join(["$(THIRDS[i]):$(r2(a3[i]))" for i in eachindex(THIRDS)], "  "))
    ii = findall(f -> 250 <= f <= 2000, THIRDS)
    kpk = ii[argmax(a3[ii])]
    pkok = PK_WINDOW[1] <= THIRDS[kpk] <= PK_WINDOW[2]
    println("Pico del modelo (250–2000 Hz): ", THIRDS[kpk], " Hz (α = ", r2(a3[kpk]),
            ")   |   T30: pico entre ", round(Int, PK_WINDOW[1]), " y ", round(Int, PK_WINDOW[2]),
            " Hz  ", pkok ? "✓ dentro" : "✗ fuera",
            "   (exceso fuera de ventana = ", r2(peak_excess(a3)), ")")
    vdep = valley_depth(a3)
    vlok = vdep > 0
    println("Valle 2 kHz: α(1600) = ", r2(a3[IVAL_N[1]]), "   α(2000) = ", r2(a3[IVAL]),
            "   α(2500) = ", r2(a3[IVAL_N[2]]), "   profundidad = ", @sprintf("%.3f", vdep),
            vlok ? "  ✓ hay valle" : "  ✗ sin valle",
            vlok && vdep < VAL_MARG ? "   (menor que el margen " * string(VAL_MARG) * ")" : "")
    ngood = count(x -> isfinite(x.loss) && x.loss <= 1.15 * r.runs[1].loss + 1e-4, r.runs)

    save_case(name, pr, a3, aula_target_real())
    slug = slugify(name)
    layer_file, zs_err = export_layer(slug, p, r.air, opts, pr)
    # vector de parámetros completo (sirve de punto de partida a otros planes, p. ej. GE_DESDE)
    write_csv(joinpath(OUT_DIR, slug * "_p.csv"), ["parametro", "valor"],
              [Any[string(PSPACE[i][1]), p[i]] for i in 1:NP])

    # Filas por banda (lo que se imprime en las tablas FICHA y AULA)
    bands = [(fc = THIRDS[i], residuo_objetivo = target[i], tol = tolv[i], peso_aula = W_LOSS[][i],
              peso_ficha = (i in ICT) ? WF_LOSS[][findfirst(==(i), ICT)] : NaN,
              aula_pond = w[i], aula_peq = pr[(:small, :w)][i],
              aula_paris = pr[:paris][i], aula_normal = pr[:normal][i], aula_err = w[i] - target[i], aula_rnorm = rn[i],
              aula_ok = W_LOSS[][i] > 0 ? Int(abs(w[i] - target[i]) <= tolv[i]) : -1,
              ficha_modelo = (i in ICT) ? pr[:ficha][findfirst(==(i), ICT)] : NaN,
              ficha_obj = (i in ICT) ? FICHA_T[][findfirst(==(i), ICT)] : NaN,
              ficha_min = (i in ICT) ? lo[findfirst(==(i), ICT)] - opts.edge : NaN,
              ficha_max = (i in ICT) ? hi[findfirst(==(i), ICT)] : NaN,
              ficha_dentro = (i in ICT) ? Int((lo[findfirst(==(i), ICT)] - opts.edge) <= pr[:ficha][findfirst(==(i), ICT)] <= hi[findfirst(==(i), ICT)]) : -1) for i in 1:18]

    # Una fila de parámetros y diagnósticos por caso (lo que se imprime en la cabecera)
    par = (sigma = d.sigma, phi = d.phi, alpha_inf = d.tort, Lambda_um = d.Lambda * 1e6,
           Lambdap_um = d.Lambdap * 1e6, k0p_e10 = d.k0p / 1e-10, E_MPa = p[IE] / 1e6,
           rho1 = d.rho1, rhos = rhos, Rf = Rfa, ms_g = msa * 1e3, Rf_fab = p[IRFF], ms_fab_g = p[IMSF] * 1e3, zm_4k = zm,
           cara = string(get(opts, :cara, :pelicula)), tau_f = p[ITAUF], b_f_um = p[IBF] * 1e6,
           m_f_g = p[IMF] * 1e3, t_f_mm = p[ITF] * 1e3, k_tau = p[IKTAU], k_b = p[IKB], dm_g = p[IDM] * 1e3,
           th0 = p[8], sth = p[9], thmin = p[10],
           thmax_small = ROOMS[1][2], thmax_large = thmax_l,
           dA_mm = p[IDA] * 1e3, d2_mm = p[ID2] * 1e3, fv = p[IFV], f2 = p[IF2],
           dloss = p[IDL], perfil = string(PROFILE[]), curve_p = CURVE_P[],
           d_ficha_mm = opts.d_ficha * 1e3, edge = opts.edge,
           aire_aula_T = AIR_AULA_T, aire_aula_P = AIR_AULA_P,
           aire_ficha_T = AIR_FICHA_T, aire_ficha_P = AIR_FICHA_P,
           w_ficha_set = W_SET[:ficha], pk_reg = PK_REG[], val_reg = VAL_REG[],
           tol_scale = TOL_SCALE[],
           res_shift = RES_SHIFT[],
           rmse_paris = rmse(pr[:paris][ia], target[ia]),
           rmse_normal = rmse(pr[:normal][ia], target[ia]),
           rmse_aula_6b = ra6, bandas_ficha_ok = nin,
           pico_alpha = a3[kpk], pico_exceso = peak_excess(a3),
           valle_prof = vdep, valle_ok = vlok, objetivo = string(OBJ[]),
           capa_vs_normal_max = zs_err,
           acoplado = coupled, rmse_aula_columnas = rms_loc, truncado_max = trunc_max,
           cuadratura = string(FIT_RULE),
           limites = join(hits, ";"),
           Lp_m = p[ILP], Rc = p[IRC], mc = p[IMC], wn = p[IWN], PA = p[IPA], Re = p[IRE], me = p[IME],
           rn_rms = rn_rms, rn_max = rn_max)

    return (name = name, ficha = rf, aula = ra, loss = r.loss, nfree = length(r.fidx),
            Rf = Rfa, ms = msa, sigma = d.sigma, nin = nin,
            dA = p[IDA], f2 = p[IF2], d2 = p[ID2], fv = p[IFV],
            pico = THIRDS[kpk], pkok = pkok, vlok = vlok, vdep = vdep,
            ngood = ngood, nruns = length(r.runs),
            react = coupled ? :acoplado : opts.react, phi = d.phi, profile = PROFILE[], dloss = p[IDL],
            err_aula = w .- target, err_ficha = pr[:ficha] .- FICHA_T[],
            bands = bands, par = par, disp = disp, slug = slug, rnorm = rn,
            fem = (zs_file = layer_file, dA = p[IDA], d2 = p[ID2], fv = p[IFV], f2 = p[IF2],
                   curvep = CURVE_P[], perfil = string(PROFILE[]), ms = msa, Rf = Rfa,
                   rho0 = r.air.aula.rho0, c0 = r.air.aula.c0, h = opts.h, th0 = p[8], sth = p[9], thmin = p[10],
                   thmaxs = ROOMS[1][2], thmaxl = thmax_l, dloss = p[IDL]))
end

# Rangos físicos comunes
const PHYS_BOUNDS = Dict{Int, Tuple{Float64, Float64}}(
    IPHI   => (0.85, 0.92),
    IALPHA => (1.2, 1.6),
    ICL    => (0.6, 3.0),
    IRL    => (1.0, 4.0),
    IDA    => (0.70, 0.90),     # máximo de la bóveda (común + 300-400 mm)
    ID2    => (0.40, 0.50),     # plenum común (nivel de nervio)
)

# Rango de fv cuando se deja libre
const FV_FREE_BOUNDS = merge(PHYS_BOUNDS, Dict{Int, Tuple{Float64, Float64}}(IFV => (0.10, 0.60)))

# Rango de f2 (y fv) cuando se dejan libres
const F2_BOUNDS   = merge(PHYS_BOUNDS, Dict{Int, Tuple{Float64, Float64}}(IF2 => (0.0, 0.6)))
const F2FV_BOUNDS = merge(F2_BOUNDS,   Dict{Int, Tuple{Float64, Float64}}(IFV => (0.10, 0.60)))

# Rangos relajados:
const RELAX_BOUNDS = Dict{Int, Tuple{Float64, Float64}}(
    IPHI   => (0.50, 0.96),
    IALPHA => (1.0, 2.0),
    ICL    => (0.3, 3.0),
    IRL    => (1.0, 6.0),
    IDA    => (0.60, 1.00),
    ID2    => (0.30, 0.60),
)

const ANCHO = Dict{Int, Tuple{Float64, Float64}}(
    1      => (2e3, 2e5),     # sigma (log)
    IPHI   => (0.50, 0.98),
    IALPHA => (1.0, 3.0),
    ICL    => (0.2, 6.0),
    IRL    => (1.0, 10.0),
    6      => (0.3, 10.0),    # rK
    IMS    => (0.0, 0.30),
    IRF    => (0.0, 800.0),
    IE     => (1e6, 1e9),
)

# Rangos de la película permeable: en serie, Rf > 1000 Rayl ya vuelve reflectante la cara; en paralelo Rf
# es la resistencia de las fisuras abiertas y fija la meseta de alfa en agudos, así que necesita un rango mucho mayor
const FILM_PAR_BOUNDS = Dict{Int, Tuple{Float64, Float64}}(
    IRF => (100.0, 2.0e4),      # Rayl
    IMS => (0.02, 0.40))        # kg/m^2 (película y lo que arrastre de la fibra)

function acop_cfg(tag; geom, fx = Dict{Int, Float64}(), kw...)
    dA, d2, fv, f2 = geom
    mkcfg("AC $tag dA=$dA d2=$d2 fv=$fv f2=$f2"; coupled = true,
          fixed = merge(Dict{Int, Float64}(IDA => dA, ID2 => d2, IFV => fv, IF2 => f2), fx),
          kw...)
end

const GEOM_BEST = (0.760, 0.497, 0.35, 0.30)     # (dA, d2, fv, f2), fija en todo el plan
const MS_LIBRE  = 0.065                          # kg/m^2 = 65 g/m^2 (1 mano de pintura)
const NS_LIBRE  = parse(Int, get(ENV, "NS_LIBRE", "24"))   # arranques (múltiplo de los hilos)

# Rangos amplios: más holgura que :ancho (tort hasta 2, cL desde 0.05, phi y E libres)
const LIBRE_BOUNDS = Dict{Int, Tuple{Float64, Float64}}(
    1      => (2e3, 2e5),      # sigma  (log)
    IPHI   => (0.50, 0.98),
    IALPHA => (1.0, 2.0),
    ICL    => (0.05, 6.0),
    IRL    => (1.0, 10.0),
    6      => (0.3, 10.0),     # rK
    IRF    => (0.0, 800.0),
    IE     => (1e6, 1e9),      # E  (log)
)

const NS_BARR = parse(Int, get(ENV, "NS_BARR", "12"))

# Rejillas del barrido
const E_GRID   = (250e3, 500e3, 1e6, 2e6)                 # Pa
const PHI_GRID = (0.85, 0.875, 0.90, 0.925, 0.95)

# sigma ligada a phi: más porosidad => menos resistividad (interpolación log-lineal)
const PHI_LO, PHI_HI = 0.85, 0.95
const SIG_AT_PHI_LO, SIG_AT_PHI_HI = 5e4, 1e4             # Pa s/m^2 en phi = 0.85 y phi = 0.95
sigma_de_phi(phi) = SIG_AT_PHI_LO *
    (SIG_AT_PHI_HI / SIG_AT_PHI_LO)^((phi - PHI_LO) / (PHI_HI - PHI_LO))

# Rangos: lo no pedido se queda como en :libre, para poder comparar con L1
const BARR_BOUNDS = merge(LIBRE_BOUNDS, Dict{Int, Tuple{Float64, Float64}}(
    1    => (1e4, 5e4),        # sigma  (log)
    IPHI => (0.85, 0.95),
    IE   => (2.5e5, 2e6),      # E  (log)
))

const NS_CAJA = parse(Int, get(ENV, "NS_CAJA", "24"))
const E_FIJO  = 1e6                                   # Pa

#                          sigma (log)          phi             tort          cL (log)       rL           rK (log)
const CAJA_A = Dict{Int, Tuple{Float64, Float64}}(
    1 => (1e3, 1e5),  IPHI => (0.85, 0.98),  IALPHA => (1.0, 3.0),  ICL => (0.05, 3.0),
    IRL => (1.0, 10.0),  6 => (0.3, 10.0))
const CAJA_B = Dict{Int, Tuple{Float64, Float64}}(
    1 => (3e2, 3e5),  IPHI => (0.80, 0.99),  IALPHA => (1.0, 4.0),  ICL => (0.02, 6.0),
    IRL => (1.0, 20.0),  6 => (0.1, 20.0))
const CAJA_C = Dict{Int, Tuple{Float64, Float64}}(
    1 => (1e2, 1e6),  IPHI => (0.70, 0.995), IALPHA => (1.0, 6.0),  ICL => (0.01, 10.0),
    IRL => (1.0, 40.0),  6 => (0.05, 50.0))
# Plausible para una placa de fibra: phi <= 0.97, sigma de 5k a 60k, forma de poro amplia
const CAJA_D = Dict{Int, Tuple{Float64, Float64}}(
    1 => (5e3, 6e4),  IPHI => (0.85, 0.97),  IALPHA => (1.0, 3.0),  ICL => (0.05, 3.0),
    IRL => (1.0, 10.0),  6 => (0.3, 10.0))

# Sintaxis de cada valor (separados por comas, se pueden mezclar):
#   0.9                 valor suelto
#   0.85:0.95:0.01      lineal de a a b con paso
#   lin:0.85:0.95:11    lineal, n puntos
#   log:1e3:6e4:8       logarítmico, n puntos
function expandir(s::AbstractString)
    out = Float64[]
    for tok in split(strip(s), ',')
        t = strip(tok); isempty(t) && continue
        pr = split(t, ':')
        if pr[1] in ("log", "lin")
            length(pr) == 4 || error("«$t»: usa log:a:b:n o lin:a:b:n")
            a, b, n = parse(Float64, pr[2]), parse(Float64, pr[3]), parse(Int, pr[4])
            append!(out, n == 1 ? [a] : pr[1] == "log" ?
                    exp.(range(log(a), log(b), length = n)) : collect(range(a, b, length = n)))
        elseif length(pr) == 3
            a, b, st = parse.(Float64, pr)
            n = floor(Int, (b - a) / st + 1e-9) + 1
            append!(out, a .+ st .* (0:n-1))
        elseif length(pr) == 1
            push!(out, parse(Float64, pr[1]))
        else
            error("Rango no válido: «$t»")
        end
    end
    return round.(out; sigdigits = 6)
end
lista(s) = expandir(s)

const PG_RL = parse(Float64, get(ENV, "PG_RL", "2.0"))
const PG_RK = parse(Float64, get(ENV, "PG_RK", "1.0"))
const PG_MS = get(ENV, "PG_MS", "65")                 # g/m^2 o "libre"
const PG_DA = lista(get(ENV, "PG_DA", "0.80,0.85,0.90"))
const PG_D2 = lista(get(ENV, "PG_D2", "0.45,0.50"))
const PG_FV = lista(get(ENV, "PG_FV", "0.01,0.05,0.10,0.15,0.20,0.25,0.30"))
const PG_F2 = lista(get(ENV, "PG_F2", "0.15,0.30,0.45"))
const MAT_FIJO = (sigma = 2500.0, phi = 0.92, alpha = 1.6, Lambda = 36e-6)

function cL_de_Lambda(Lambda, sigma, phi, tort)
    air = air_properties(AIR_AULA_T, AIR_AULA_P)
    return Lambda / sqrt(8 * air.eta * tort / (sigma * phi))
end

# Banda crítica del plan :geofija: entre GF_FLO y GF_FHI la tolerancia del aula se multiplica por GF_TOL
# y el peso por GF_PESO (efecto sobre la pérdida: GF_PESO / GF_TOL^2). Con 430-3000 Hz: tercios de 500 a 2.5k
const GF_FLO     = parse(Float64, get(ENV, "GF_FLO",  "430"))
const GF_FHI     = parse(Float64, get(ENV, "GF_FHI",  "3000"))
const GF_TOL     = parse(Float64, get(ENV, "GF_TOL",  "0.5"))
const GF_PESO    = parse(Float64, get(ENV, "GF_PESO", "4.0"))
const GF_D_FICHA = 0.6                                  # plenum de la ficha: 600 mm (conocido)

function banda_critica(flo, fhi, wmult, tmult)
    w  = copy(W_AULA)
    tv = ones(length(THIRDS))
    for (i, fc) in enumerate(THIRDS)
        if flo <= fc <= fhi
            w[i]  *= wmult
            tv[i]  = tmult
        end
    end
    return w, tv
end

# Definición de casos (aula en :cavity_local por defecto)
mkcfg(name; free, fixed = Dict{Int, Float64}(), d = 0.4, edge = 0.0, rho = :acoplada,
      sets = [:ficha, :aula], nstarts = NSTARTS, react = :cavity_local,
      profile = :curve, bounds = PHYS_BOUNDS,
      shift = 0.0, waula = W_AULA, wficha = ones(6), seed = 1,
      tolsc = 1.0, tolvec = ones(18), wset = 0.25, pkreg = 0.3, valreg = 0.0,
	  shapereg = 0.0, obj = :ponderada,
      curvep = 2.0, coupled = false,
      residuo = nothing, ficha_obj = nothing, tolficha = 0.20, envelope = true,
      rooms = DEFAULT_ROOMS, pkwin = (500.0, 630.0), h = H_SAMPLE,
      frame = Symbol(get(ENV, "FRAME", "rigido")),
      film = Symbol(get(ENV, "FILM", "serie")),
      sobre_ficha = false,           # true: Rf y ms del aula = repintura sumada a la cara de fábrica
      cara = :pelicula,              # :areas = cara por áreas (S.CaraAreas) en ficha y aula
      start = nothing) =             # Dict índice => valor: arranques alrededor de ese punto
    (name = name, free = free, fixed = fixed, sets = sets, nstarts = nstarts,
     react = react, profile = profile,
     # en paralelo, Rf y ms toman los rangos de FILM_PAR_BOUNDS salvo que el caso los dé
     bounds = film == :paralelo ? merge(FILM_PAR_BOUNDS, bounds) : bounds, film = film,
     shift = shift, waula = waula, wficha = wficha, seed = seed,
     tolsc = tolsc, tolvec = tolvec, wset = wset, pkreg = pkreg, valreg = valreg,
	 shapereg = shapereg, obj = obj,
     curvep = curvep, coupled = coupled,
     residuo = residuo, ficha_obj = ficha_obj, tolficha = tolficha, envelope = envelope,
     rooms = rooms, pkwin = pkwin, frame = frame,
     start = start,
     opts = (d_ficha = d, edge = edge, rho_mode = rho, h = h, react = react,
             aula_sobre_ficha = sobre_ficha, cara = cara))

# Geometrías del plan :ancho (dA, d2, fv, f2); se cambian con GEOM="dA,d2,fv,f2;dA,d2,fv,f2"
function parse_geoms()
    s = get(ENV, "GEOM", "")
    isempty(s) && return [(0.895, 0.498, 0.60, 0.30), (0.760, 0.497, 0.35, 0.30),
                          (0.741, 0.500, 0.35, 0.30), (0.80, 0.45, 0.35, 0.30)]
    return [Tuple(parse.(Float64, strip.(split(g, ',')))) for g in split(s, ';')]
end

# Plan :perfiles
const NS_PERF  = parse(Int, get(ENV, "NS_PERF", "12"))
const PERF_PAR = get(ENV, "PERF_PAR", "todo")          # sigma | phi | alpha | todo

# Caja ancha común (el parámetro barrido sale de aquí al fijarse)
const PERF_BOUNDS = Dict{Int, Tuple{Float64, Float64}}(
    1 => (1e2, 1e6),  IPHI => (0.70, 0.99),  IALPHA => (1.0, 3.0),
    ICL => (0.02, 6.0),  IRL => (1.0, 20.0),  6 => (0.1, 20.0))

const PERF_GRID = Dict(
    1      => ("sigma", [1e2, 3e2, 1e3, 3e3, 1e4, 3e4, 1e5]),
    IPHI   => ("phi",   [0.85, 0.90, 0.93, 0.95, 0.97, 0.98]),
    IALPHA => ("alpha", [1.0, 1.3, 1.6, 2.0, 2.5, 3.0]))

const PLAN_CFGS = Dict{Symbol, Function}()     # planes JSON: nombre -> () -> casos

function make_configs(run)
    haskey(PLAN_CFGS, run) && return PLAN_CFGS[run]()
    c = Any[]
    base = G_MAT
    geo  = Dict{Int, Float64}(IF2 => 0.30, IFV => 0.35)
    fr   = vcat(G_MAT, [IDA, ID2])

    # Un solo caso: el "GM" dA=0.9, d2=0.5, fv=0.1, f2=0.45 (material fijo, cavidad acoplada)
    if run == :casobueno
        m  = MAT_FIJO
        fx = Dict{Int, Float64}(
            IDA => 0.9, ID2 => 0.5, IFV => 0.1, IF2 => 0.45,
            1 => m.sigma, IPHI => m.phi, IALPHA => m.alpha,
            ICL => cL_de_Lambda(m.Lambda, m.sigma, m.phi, m.alpha),
            IRL => PG_RL, 6 => PG_RK, IE => E_FIJO)
        libre = PG_MS == "libre"
        libre || (fx[IMS] = parse(Float64, PG_MS) / 1000)
        push!(c, mkcfg("caso bueno"; coupled = true, fixed = fx,
                       free = libre ? [IMS] : Int[], d = 0.6,
                       nstarts = libre ? 4 : 1))
    end

    # Geometría fija (dA=0.9, d2=0.5, fv=0.10, f2=0.45), ms = 65 g/m^2, cavidad acoplada, ficha a 600 mm.
    # Banda crítica (GF_FLO-GF_FHI): tolerancia x GF_TOL, peso x GF_PESO
    if run == :geofija
        geom = (0.900, 0.500, 0.10, 0.45)              # (dA, d2, fv, f2)
        LIM = Dict{Int, Tuple{Float64, Float64}}(
            1      => (2e3, 2e4),      # sigma (log)
            IPHI   => (0.88, 0.95),
            IALPHA => (1.0, 3.0),      # tortuosidad
            ICL    => (0.05, 6.0),     # Lambda = cL sqrt(8 eta alpha_inf / (sigma phi)) (log)
            IRL    => (1.0, 10.0),     # Lambda'/Lambda
            6      => (0.3, 10.0),     # rK = k0'/(eta/sigma) (log)
            IE     => (1e6, 1e9))      # E (log); solo afecta a la ficha (Biot)
        libres = vcat(G_MAT, [IE])
        fx = Dict{Int, Float64}(IMS => 0.065)          # 65 g/m^2 fijo (Rf = 0 por defecto)
        wcrit, tcrit = banda_critica(GF_FLO, GF_FHI, GF_PESO, GF_TOL)
        println("  [geofija] banda crítica ", GF_FLO, "–", GF_FHI, " Hz: tolerancia ×", GF_TOL,
                ", peso ×", GF_PESO, "  →  tercios ",
                join([THIRDS[i] for i in eachindex(THIRDS) if GF_FLO <= THIRDS[i] <= GF_FHI], ", "))
        common = (geom = geom, fx = fx, free = libres, bounds = LIM,
                  nstarts = NS_LIBRE, d = GF_D_FICHA)
        G(n; kw...)  = acop_cfg(n; common..., waula = wcrit, tolvec = tcrit, kw...)   # con banda crítica
        G0(n; kw...) = acop_cfg(n; common..., kw...)                                  # pesos y tolerancias originales
        push!(c, G("GF ficha 600 mm"))
        push!(c, G("GF ficha 600 peso 1";           wset = 1.0))
        push!(c, G("GF solo aula";                  sets = [:aula]))
        push!(c, G("GF solo aula sin pico T30";     sets = [:aula], pkreg = 0.0))
        push!(c, G0("GF ficha 600 pesos originales"))     # referencia para comparar
    end
    if run == :acoplado500
        LIM = Dict{Int, Tuple{Float64, Float64}}(
            1      => (1e3, 2e4),
            IPHI   => (0.88, 0.97),
            IALPHA => (1.0, 3.0),
            ICL    => (0.05, 6.0),
            IRL    => (1.0, 10.0),
            6      => (0.1, 10.0),
            IE     => (1e6, 1e9))
        for (tag, pk, val) in (("plano500 pk3 val3", 3.0, 3.0),
                               ("plano500 libre", 0.0, 0.0))
            push!(c, acop_cfg(tag; geom = (0.50, 0.50, 0.0, 0.0),
                              fx = Dict{Int, Float64}(IMS => 0.065),
                              free = vcat(G_MAT, [IE]), bounds = LIM, nstarts = 12,
                              d = GF_D_FICHA, pkreg = pk, valreg = val, obj = :paris))
        end
    end
    # y del valle a 2 kHz. Todo ajustable por ENV:
    #   AC_DA, AC_D2, AC_FV, AC_F2 (listas separadas por comas), AC_NS (arranques),
    #   AC_PK (penalización pico), AC_VAL (penalización valle)
    if run == :acoplado
        das = expandir(get(ENV, "AC_DA", "0.80,0.90"))
d2s = expandir(get(ENV, "AC_D2", "0.45,0.50"))
fvs = expandir(get(ENV, "AC_FV", "0.10,0.25,0.40,0.55"))
f2s = expandir(get(ENV, "AC_F2", "0,0.15,0.30,0.45"))
dls = expandir(get(ENV, "AC_DL", "0.005"))
mss = expandir(get(ENV, "AC_MS", "65")) ./ 1000      # una mano de pintura
ns  = parse(Int,     get(ENV, "AC_NS",  "12"))
pk  = parse(Float64, get(ENV, "AC_PK",  "3"))
val = parse(Float64, get(ENV, "AC_VAL", "3"))
shp = parse(Float64, get(ENV, "AC_SHAPE", "0.3"))
obj = Symbol(get(ENV, "AC_OBJ", "ponderada"))
solo_aula = get(ENV, "AC_SOLO", "1") == "1"
# Material físico (fibra mineral): ya no se permite phi = 0.7
LIM = Dict{Int, Tuple{Float64, Float64}}(
    1      => (2e3, 6e4),
    IPHI   => (0.88, 0.97),
    IALPHA => (1.0, 1.6),
    ICL    => (0.1, 3.0))
		wcrit, tcrit = banda_critica(430, 3000, 2.0, 0.5)
        # Material: lo que tenga variable de entorno se barre (AC_SIGMA, AC_PHI, AC_ALPHA, AC_CL, AC_RL, AC_RK); lo demás queda libre
        NM = Dict(1 => "σ", IPHI => "φ", IALPHA => "α", ICL => "cL", IRL => "rL", 6 => "rK")
        esc = [(i, expandir(ENV[nm])) for (i, nm) in
               ((1, "AC_SIGMA"), (IPHI, "AC_PHI"), (IALPHA, "AC_ALPHA"),
                (ICL, "AC_CL"), (IRL, "AC_RL"), (6, "AC_RK")) if !isempty(get(ENV, nm, ""))]
        libres = [i for i in (1, IPHI, IALPHA, ICL) if !any(e -> e[1] == i, esc)]
        get(ENV, "AC_ANG", "0") == "1" && obj == :ponderada && append!(libres, [8, 9])
        mdef = Dict{Int, Float64}(IRL => 2.0, 6 => 1.0)             # por defecto, fijos
        println("  [acoplado] dA ∈ ", das, "  d2 ∈ ", d2s, "  fv ∈ ", fvs, "  f2 ∈ ", f2s,
                "  δ ∈ ", dls, "  ms ∈ ", mss, "   barridos: ",
                isempty(esc) ? "ninguno" : join(["$(NM[i]) ($(length(v)) valores)" for (i, v) in esc], ", "),
                "   libres: ", join([NM[i] for i in libres], ","),
                "   arranques = ", ns, "   pk = ", pk, "   valle = ", val, "   forma = ", shp, "   objetivo = ", obj)
        for dA in das, d2 in d2s, fv in fvs, f2 in f2s, dl in dls
            (fv + f2 > 0.95 || d2 > dA) && continue
            # dloss y la geometría fijan la caché: ms y material van dentro para reutilizarla
            for combo in Iterators.product((e[2] for e in esc)...), ms in mss
                fx = merge(mdef, Dict{Int, Float64}(IMS => ms, IE => E_FIJO, IDL => dl))
                mtag = ""
                for (k, (i, _)) in enumerate(esc)
                    fx[i] = combo[k]
                    mtag *= " $(NM[i])=$(round(combo[k], sigdigits = 4))"
                end
                push!(c, acop_cfg("dl=$dl ms=$(round(Int, ms * 1000))$mtag";
                  geom = (dA, d2, fv, f2), fx = fx,
                  free = libres, bounds = LIM, nstarts = ns,
                  d = GF_D_FICHA, pkreg = pk, valreg = val, obj = obj,
                  waula = wcrit, tolvec = tcrit, shapereg = shp,
                  sets = solo_aula ? [:aula] : [:ficha, :aula]))
            end
        end
    end

           if run == :ancho
        geom = parse_geoms()[2]                          # (0.760, 0.497, 0.35, 0.30)
        # Caja amplia (la ficha con peso bajo evita valores absurdos)
        LIM_A = Dict{Int, Tuple{Float64, Float64}}(
            1      => (2e3, 2e5),      # sigma (log)
            IPHI   => (0.85, 0.98),
            IALPHA => (1.0, 3.0),
            ICL    => (0.05, 6.0),     # log
            IRL    => (1.0, 10.0),
            6      => (0.3, 10.0),     # rK (log)
            IE     => (2.5e5, 2e7),    # log
            IMS    => (0.0, 0.25),
            IRF    => (0.0, 2000.0))
        # Caja física (rango de lana mineral)
        LIM_F = Dict{Int, Tuple{Float64, Float64}}(
            1      => (5e3, 4e4),      # sigma (log)
            IPHI   => (0.90, 0.96),
            IALPHA => (1.0, 1.5),
            ICL    => (0.5, 2.0),      # log
            IRL    => (1.0, 4.0),
            6      => (0.5, 3.0),      # rK (log)
            IMS    => (0.0, 0.25),
            IRF    => (0.0, 2000.0))
        wcrit, tcrit = banda_critica(430, 3000, 2.0, 0.5)
        ns   = parse(Int, get(ENV, "MR_NS", "12"))
        val  = parse(Float64, get(ENV, "MR_VAL", "3"))      # 0 = sin penalización de valle
        shp  = parse(Float64, get(ENV, "MR_SHAPE", "0.3"))  # 0 = sin penalización de forma
        wf   = parse(Float64, get(ENV, "MR_WFICHA", "0.05"))
        E0   = parse(Float64, get(ENV, "MR_E0", "2e6"))
        ms0  = parse(Float64, get(ENV, "MR_MS0", "65")) / 1000     # una mano, valor "medido"
        frames = [Symbol(strip(s)) for s in split(get(ENV, "MR_FRAMES", "rigido,biot"), ',')]
        base = Dict{Int, Float64}(IDL => 0.005)
        mk(tag, fx, free; bounds = LIM_A, sets = [:ficha, :aula], wset = 1.0, frame = :rigido) =
            acop_cfg(tag; geom = geom, fx = merge(base, fx), free = free, bounds = bounds,
                     nstarts = ns, d = GF_D_FICHA, sets = sets, wset = wset,
                     pkreg = 3.0, valreg = val, shapereg = shp, obj = :ponderada,
                     waula = wcrit, tolvec = tcrit, frame = frame)

        # Opción 2: ficha como regularizador (peso bajo), material en caja amplia (marco rígido)
        push!(c, mk("P2 ms libre", Dict{Int, Float64}(IRF => 0.0),
                    vcat(G_MAT, [IE, IMS]); wset = wf))
        push!(c, mk("P2 Rf libre", Dict{Int, Float64}(IMS => 0.0),
                    vcat(G_MAT, [IE, IRF]); wset = wf))

        # Opción 3: solo aula, material acotado a rango físico, superficie libre.
        # La ficha no entra en la pérdida, pero el informe imprime su RMSE como control.
        # Cada caso se repite con cada marco de MR_FRAMES (rigido, biot).
        for fr in frames
            push!(c, mk("P3 fisico ms libre [$fr]", Dict{Int, Float64}(IRF => 0.0, IE => E0),
                        vcat(G_MAT, [IMS]); bounds = LIM_F, sets = [:aula], frame = fr))
            push!(c, mk("P3 fisico Rf libre [$fr]", Dict{Int, Float64}(IMS => 0.0, IE => E0),
                        vcat(G_MAT, [IRF]); bounds = LIM_F, sets = [:aula], frame = fr))
        end
        push!(c, mk("P3 fisico ms medido Rf libre", Dict{Int, Float64}(IMS => ms0, IE => E0),
                    vcat(G_MAT, [IRF]); bounds = LIM_F, sets = [:aula]))
    end

    # Película permeable frente a estanca en serie, con material de lana mineral. En serie el material se va a valores
    # absurdos para bajar los agudos del aula; en paralelo la meseta de 1,6-4 kHz sale de Rf.
    # Variables: PL_NS (arranques), PL_WFICHA (peso de la ficha), PL_FRAME (rigido | biot), PL_OBJ (paris | ponderada)
    if run == :pelicula
        geom = parse_geoms()[2]                          # (0.760, 0.497, 0.35, 0.30)
        LIM = Dict{Int, Tuple{Float64, Float64}}(
            1      => (5e3, 6e4),      # sigma (log)
            IPHI   => (0.88, 0.97),
            IALPHA => (1.0, 1.6),
            ICL    => (0.5, 2.0),      # log
            IRL    => (1.0, 4.0),
            6      => (0.5, 3.0))      # rK (log)
        wcrit, tcrit = banda_critica(430, 3000, 2.0, 0.5)
        ns  = parse(Int, get(ENV, "PL_NS", "12"))
        wf  = parse(Float64, get(ENV, "PL_WFICHA", "0.25"))
        fr  = Symbol(get(ENV, "PL_FRAME", "rigido"))
        # El valle de 2 kHz del residuo es de 0,02 (menor que su tolerancia): sin penalización
        val = parse(Float64, get(ENV, "PL_VAL", "0"))
        E0  = parse(Float64, get(ENV, "MR_E0", "2e6"))
        # Objetivo del aula: Paris por defecto. El trazado de rayos (src/scripts/angulos_techo.jl) da en la ventana del T30
        # ángulos casi difusos en el techo (media 48-55 grados); la ponderada antigua (30-53 grados) dejaba fuera el 65 % de la energía
        obj = Symbol(get(ENV, "PL_OBJ", "paris"))
        obj in (:paris, :ponderada) || error("PL_OBJ debe ser paris o ponderada")
        base = Dict{Int, Float64}(IDL => 0.005, IE => E0)
        mk_pl(tag, film, sets; kw...) =
            acop_cfg(tag; geom = geom, fx = base, free = vcat(G_MAT, [IRF, IMS]),
                     bounds = film == :paralelo ? LIM :
                              merge(LIM, Dict(IRF => (0.0, 2000.0), IMS => (0.0, 0.30))),
                     film = film, frame = fr, nstarts = ns, d = GF_D_FICHA, sets = sets,
                     wset = wf, pkreg = 3.0, valreg = val, shapereg = 0.3, obj = obj,
                     waula = wcrit, tolvec = tcrit, kw...)
        push!(c, mk_pl("PL paralelo ficha+aula", :paralelo, [:ficha, :aula]))
        push!(c, mk_pl("PL paralelo solo aula",  :paralelo, [:aula]))
        push!(c, mk_pl("PL serie ficha+aula (referencia)", :serie, [:ficha, :aula]))
    end

    # Ficha sola: qué material y qué plenum (E-xxx de la ISO 354) reproducen la ficha; un caso por (producto, plenum, espesor).
    # Sin aula, sin película y sin efecto de borde. Material de placa mineral, E libre.
    # Variables: FI_D (plenums [m], 0.2-0.8), FI_PROD (productos de TARGETS), FI_H (espesores [mm]),
    # FI_TOL (tolerancia relativa, 0.07: las fichas se publican redondeadas a 0,05), FI_NS (arranques)
    if run == :ficha
        LIM = Dict{Int, Tuple{Float64, Float64}}(
            1      => (5e3, 3e5),      # sigma (log)
            IPHI   => (0.80, 0.97),
            IALPHA => (1.0, 2.5),
            ICL    => (0.3, 3.0),      # log
            IRL    => (1.0, 6.0),
            6      => (0.3, 6.0),      # rK (log)
            IE     => (1e6, 5e8))      # log
        ds    = expandir(get(ENV, "FI_D", "0.2,0.3,0.4,0.5,0.6,0.8"))
        prods = [Symbol(strip(s)) for s in split(get(ENV, "FI_PROD", "Tatra,Thermatex"), ',')]
        hs    = expandir(get(ENV, "FI_H", string(H_SAMPLE * 1e3))) ./ 1e3
        tol   = parse(Float64, get(ENV, "FI_TOL", "0.07"))
        ns    = parse(Int, get(ENV, "FI_NS", "12"))
        for pr in prods
            haskey(TARGETS, pr) || error("FI_PROD: producto desconocido '$pr' (hay: ", join(keys(TARGETS), ", "), ")")
        end
        println("  [ficha] productos ", prods, "   plenums ", ds, " m   espesores ", hs .* 1e3,
                " mm   tolerancia ±", round(Int, 100tol), " %   arranques ", ns)
        for pr in prods, h in hs, d in ds
            push!(c, mkcfg("FI $pr E-$(round(Int, d * 1e3)) h=$(round(h * 1e3, digits = 1))mm";
                           free = vcat(G_MAT, [IE]), sets = [:ficha], d = d, h = h,
                           bounds = LIM, ficha_obj = Dict(pr => TARGETS[pr]), tolficha = tol,
                           envelope = false, wset = 1.0, nstarts = ns, coupled = false))
        end
    end

    # Conjunto: una placa con dos estados de la cara. Ficha (ISO 354): material + cara de fábrica; aula (cavidad acoplada): mismo material + cara repintada.
    # Cara (CJ_CARA): areas (por defecto, ver S.CaraAreas; la repintura deja abiertas k_tau tau, estrecha b k_b y añade dm)
    # o pelicula (Rf_fab en paralelo con i w ms_fab y repintura dRf, dms >= 0). Objetivo del aula: Paris.
    # Variables: CJ_D (plenums de la ficha, "0.6"), CJ_PROD ("Tatra"), CJ_NS, CJ_WFICHA (1.0), CJ_TOL (0.07),
    # CJ_OBJ (paris | ponderada), CJ_FRAME (rigido | biot), CJ_TF (profundidad de rendija en mm, 2 o "libre"),
    # CJ_ESTRECHA (1 = la repintura también estrecha las rendijas)
    if run == :conjunto
        geom = parse_geoms()[2]                          # (0.760, 0.497, 0.35, 0.30)
        cara = Symbol(get(ENV, "CJ_CARA", "areas"))
        cara in (:areas, :pelicula) || error("CJ_CARA debe ser areas o pelicula")
        LIM = Dict{Int, Tuple{Float64, Float64}}(
            1      => (5e3, 3e5),      # sigma (log)
            IPHI   => (0.80, 0.97),
            IALPHA => (1.0, 2.5),
            ICL    => (0.3, 3.0),      # log
            IRL    => (1.0, 6.0),
            6      => (0.3, 6.0),      # rK (log)
            IE     => (1e6, 5e8),      # log (actúa en la ficha)
            IRFF   => (100.0, 5000.0), # cara de fábrica (película)
            IMSF   => (0.01, 0.40),
            IRF    => (0.0, 2.0e4),    # dRf de la repintura
            IMS    => (0.0, 0.40),     # dms de la repintura
            ITAUF  => (0.02, 0.60),    # cara por áreas
            IBF    => (5e-6, 1e-3),    # log
            IMF    => (0.02, 0.80),
            ITF    => (5e-4, 5e-3),
            IKTAU  => (0.02, 1.0),
            IKB    => (0.2, 1.0),
            IDM    => (0.0, 0.40))
        ds    = expandir(get(ENV, "CJ_D", "0.6"))
        prods = [Symbol(strip(s)) for s in split(get(ENV, "CJ_PROD", "Tatra"), ',')]
        ns    = parse(Int, get(ENV, "CJ_NS", "12"))
        wf    = parse(Float64, get(ENV, "CJ_WFICHA", "1.0"))
        tol   = parse(Float64, get(ENV, "CJ_TOL", "0.07"))
        obj   = Symbol(get(ENV, "CJ_OBJ", "paris"))
        fr    = Symbol(get(ENV, "CJ_FRAME", "rigido"))
        tfs   = get(ENV, "CJ_TF", "2")
        estr  = get(ENV, "CJ_ESTRECHA", "0") == "1"
        obj in (:paris, :ponderada) || error("CJ_OBJ debe ser paris o ponderada")
        for pr in prods
            haskey(TARGETS, pr) || error("CJ_PROD: producto desconocido '$pr' (hay: ", join(keys(TARGETS), ", "), ")")
        end
        fx = Dict{Int, Float64}(IDL => 0.005)
        if cara == :areas
            libres = [ITAUF, IBF, IMF, IKTAU, IDM]
            estr && push!(libres, IKB)
            tfs == "libre" ? push!(libres, ITF) : (fx[ITF] = parse(Float64, tfs) / 1e3)
        else
            libres = [IRFF, IMSF, IRF, IMS]
        end
        wcrit, tcrit = banda_critica(430, 3000, 2.0, 0.5)
        println("  [conjunto] cara ", cara, cara == :areas ?
                    "   (t = $(tfs == "libre" ? "libre" : tfs * " mm"), repintura estrecha rendijas: $(estr ? "sí" : "no"))" : "",
                "   productos ", prods, "   plenum de la ficha ", ds, " m   objetivo del aula ", obj,
                "   peso ficha ", wf, "   tolerancia ficha ±", round(Int, 100tol), " %")
        for pr in prods, d in ds
            push!(c, acop_cfg("CJ $pr ficha E-$(round(Int, d * 1e3)) cara $cara";
                              geom = geom, fx = fx,
                              free = vcat(G_MAT, [IE], libres), bounds = LIM,
                              film = :paralelo, sobre_ficha = cara == :pelicula, cara = cara, frame = fr,
                              nstarts = ns, d = d, sets = [:ficha, :aula], wset = wf,
                              ficha_obj = Dict(pr => TARGETS[pr]), tolficha = tol, envelope = false,
                              pkreg = 3.0, valreg = 0.0, shapereg = 0.3, obj = obj,
                              waula = wcrit, tolvec = tcrit))
        end
    end

    # Geometría: barrido de la forma del plenum con el material y la cara de :conjunto (Tatra E-600, Paris).
    # Cada geometría arranca alrededor del mejor :conjunto; pasan al ajuste completo las GE_MAX mejores.
    # Forjado reticular: fv y f2 son fracciones de área en planta del módulo:
    #   fv = 1 - (a_b/M)^2 (bajo nervios), f2 = (a_b^2 - a_t^2)/M^2 (paredes inclinadas), resto = (a_t/M)^2 (fondo a dA).
    # Variables: GE_DA ("0.86,0.90,0.94"), GE_D2 ("0.50"), GE_FV ("0.15,0.25,0.35,0.45"), GE_F2 ("0.20,0.35,0.50",
    # solo fv + f2 <= 0.85), GE_LP, GE_P ("1,2": 1 = pared recta, 2 = curva), GE_DESDE (<slug>_p.csv de un :conjunto),
    # GE_NS (12), GE_SCR_IT (120), GE_MAX (4); CJ_TF, CJ_ESTRECHA, CJ_WFICHA, CJ_TOL, CJ_OBJ y CJ_FRAME como en :conjunto
    if run == :geometria
        PLAN_CRIBADO[:geometria] = (parse(Int, get(ENV, "GE_SCR_IT", "120")), parse(Int, get(ENV, "GE_MAX", "4")))
        # punto de partida: material + cara del mejor :conjunto con cara por áreas
        ini = Dict{Int, Float64}(1 => 5776.0, IPHI => 0.958, IALPHA => 1.0, ICL => 2.87, IRL => 3.45,
                                 6 => 0.984, IE => 1.0e6, ITAUF => 0.60, IBF => 22.0e-6, IMF => 0.064,
                                 IKTAU => 0.238, IDM => 0.192, IKB => 1.0)
        desde = get(ENV, "GE_DESDE", "")
        if isempty(desde)
            for dir in (joinpath(dirname(@__DIR__), "Resultados", "Optimizador", "ajustes", "fit_results_conjunto"),
                        "fit_results_conjunto")
                isdir(dir) || continue
                fs = filter(x -> endswith(x, "_p.csv") && occursin("cara_areas", x), readdir(dir; join = true))
                isempty(fs) || (desde = fs[argmax(mtime.(fs))]; break)
            end
        end
        if !isempty(desde)
            for ln in Iterators.drop(eachline(desde), 1)
                nm, v = split(ln, ',')
                nm = strip(nm, ['"', ' '])
                i = findfirst(q -> string(q[1]) == nm, PSPACE)
                i !== nothing && i in (1, IPHI, IALPHA, ICL, IRL, 6, IE, ITAUF, IBF, IMF, IKTAU, IKB, IDM) &&
                    (ini[i] = parse(Float64, v))
            end
        end
        LIM = Dict{Int, Tuple{Float64, Float64}}(
            1 => (5e3, 3e5), IPHI => (0.80, 0.97), IALPHA => (1.0, 2.5), ICL => (0.3, 3.0),
            IRL => (1.0, 6.0), 6 => (0.3, 6.0), IE => (1e6, 5e8),
            ITAUF => (0.02, 0.60), IBF => (5e-6, 1e-3), IMF => (0.02, 0.80), ITF => (5e-4, 5e-3),
            IKTAU => (0.02, 1.0), IKB => (0.2, 1.0), IDM => (0.0, 0.40),
            IDA => (0.70, 1.10), ID2 => (0.30, 0.70))
        das  = expandir(get(ENV, "GE_DA", "0.86,0.90,0.94"))
        d2s  = expandir(get(ENV, "GE_D2", "0.50"))
        fvs  = expandir(get(ENV, "GE_FV", "0.15,0.25,0.35,0.45"))
        f2s  = expandir(get(ENV, "GE_F2", "0.20,0.35,0.50"))
        lps  = expandir(get(ENV, "GE_LP", string(LP_CELDA)))
        pps  = expandir(get(ENV, "GE_P", "1,2"))
        fmax = parse(Float64, get(ENV, "GE_FMAX", "0.85"))
        ns   = parse(Int, get(ENV, "GE_NS", "12"))
        wf   = parse(Float64, get(ENV, "CJ_WFICHA", "1.0"))
        tol  = parse(Float64, get(ENV, "CJ_TOL", "0.07"))
        obj  = Symbol(get(ENV, "CJ_OBJ", "paris"))
        fr   = Symbol(get(ENV, "CJ_FRAME", "rigido"))
        tfs  = get(ENV, "CJ_TF", "2")
        estr = get(ENV, "CJ_ESTRECHA", "0") == "1"
        libres = [ITAUF, IBF, IMF, IKTAU, IDM]
        estr && push!(libres, IKB)
        fx0 = Dict{Int, Float64}(IDL => 0.005)
        tfs == "libre" ? push!(libres, ITF) : (fx0[ITF] = parse(Float64, tfs) / 1e3)
        wcrit, tcrit = banda_critica(430, 3000, 2.0, 0.5)
        println("  [geometria] dA ", das, "   d2 ", d2s, "   fv ", fvs, "   f2 ", f2s, " (fv+f2 ≤ ", fmax,
                ")   Lp ", lps, "   p ", pps)
        println("  [geometria] arranques alrededor de ", isempty(desde) ? "el :conjunto del 2026-11-20 (valores fijos en el código)" : desde,
                "   (dispersión u = ", START_SPREAD, ")")
        for dA in das, d2 in d2s, fv in fvs, f2 in f2s, lp in lps, pc in pps
            (fv + f2 <= fmax + 1e-9 && d2 < dA) || continue
            fx = merge(fx0, Dict(ILP => lp))
            tag = "GE dA=$dA d2=$d2 fv=$fv f2=$f2" * (length(lps) > 1 ? " Lp=$lp" : "") * (length(pps) > 1 ? " p=$pc" : "")
            push!(c, mkcfg(tag; coupled = true,
                           fixed = merge(Dict{Int, Float64}(IDA => dA, ID2 => d2, IFV => fv, IF2 => f2), fx),
                           free = vcat(G_MAT, [IE], libres), bounds = LIM, curvep = pc,
                           film = :paralelo, cara = :areas, frame = fr,
                           nstarts = ns, d = 0.6, sets = [:ficha, :aula], wset = wf,
                           ficha_obj = Dict(:Tatra => TARGETS[:Tatra]), tolficha = tol, envelope = false,
                           pkreg = 3.0, valreg = 0.0, shapereg = 0.3, obj = obj,
                           waula = wcrit, tolvec = tcrit, start = ini))
        end
    end

    # Secuencia del documento: celda, nervio y borde (geometría y material fijos). Variables HIP_NS, HIP_LP, HIP_RC, HIP_MC, HIP_WN, HIP_PA, HIP_RE, HIP_ME
    if run == :hipotesis
        geom = parse_geoms()[2]                         # (0.760, 0.497, 0.35, 0.30) por defecto
        LIM  = Dict{Int, Tuple{Float64, Float64}}(1 => (2e3, 6e4), IPHI => (0.88, 0.97),
                                                  IALPHA => (1.0, 1.6), ICL => (0.1, 3.0))
        wcrit, tcrit = banda_critica(430, 3000, 2.0, 0.5)
        base = Dict{Int, Float64}(IRL => 2.0, 6 => 1.0, IMS => 0.065, IE => E_FIJO, IDL => 0.005)
        ns   = parse(Int, get(ENV, "HIP_NS", "12"))
        H(tag, extra...) = acop_cfg(tag; geom = geom, fx = merge(base, Dict{Int, Float64}(extra...)),
                                    free = [1, IPHI, IALPHA, ICL], bounds = LIM, nstarts = ns,
                                    d = GF_D_FICHA, pkreg = 3.0, valreg = 3.0, shapereg = 0.3,
                                    obj = :ponderada, waula = wcrit, tolvec = tcrit, sets = [:aula])
        push!(c, H("H0 base"))
        for lp in expandir(get(ENV, "HIP_LP", "0.45,0.5"))                       # 1) celda
            push!(c, H("C Lp=$lp", ILP => lp))
        end
        for rc in expandir(get(ENV, "HIP_RC", "200,1000")),                      # 2) nervio
            mc in expandir(get(ENV, "HIP_MC", "0,0.05")), wn in expandir(get(ENV, "HIP_WN", "0"))
            push!(c, H("N Rc=$rc mc=$mc wn=$wn", IRC => rc, IMC => mc, IWN => wn))
        end
        for re in expandir(get(ENV, "HIP_RE", "500,2000")),                      # 3) borde
            pa in expandir(get(ENV, "HIP_PA", "0.5")), me in expandir(get(ENV, "HIP_ME", "0"))
            push!(c, H("E PA=$pa Re=$re me=$me", IPA => pa, IRE => re, IME => me))
        end
    end

    # planes que se han conservado
    if run in (:ident, :todo)
        push!(c, mkcfg("I: identificabilidad (15 arranques)";
                       free = vcat(base, [IDA, ID2, IFV]),
                       fixed = Dict{Int, Float64}(IF2 => 0.30),
                       nstarts = 15, bounds = FV_FREE_BOUNDS))
    end
    if run in (:diag, :todo)
        k(n; free = fr, kw...) = mkcfg(n; free = free, fixed = geo, kw...)
        push!(c, k("D0 referencia"))
        push!(c, k("D4 rL hasta 6";
                   bounds = merge(PHYS_BOUNDS, Dict(IRL => (1.0, 6.0)))))
        push!(c, k("D5 residuo en p05"; shift = -1.0))
        push!(c, k("D6 residuo en p95"; shift = +1.0))
        push!(c, k("D7 sin 250 Hz";
                   waula  = [0.0, 0.0, 2, 1, 1, 0.5],
                   wficha = [1.0, 0.0, 1, 1, 1, 1]))
    end
    if run == :semillas
        for sd in (1, 2, 3)
            push!(c, mkcfg("S$sd: referencia, semilla $sd";
                           free = fr, fixed = geo, seed = sd))
        end
    end

    # planes nuevos
    # f2 y fv fijos en rejilla (fv + f2 <= 0.95 para dejar algo bajo la clave)
    if run in (:f2grid, :todo2)
        for f2 in (0.0, 0.15, 0.30, 0.45, 0.60), fv in (0.20, 0.35, 0.50)
            f2 + fv > 0.95 && continue
            push!(c, mkcfg("F2 f2=$f2 fv=$fv";
                           free = fr, fixed = Dict{Int, Float64}(IF2 => f2, IFV => fv)))
        end
    end
    # f2 libre (fv fijo) y f2 + fv libres
    # Cavidad acoplada, ficha 600 mm, phi y E libres, ms fijo, geometría fija
    if run in (:f2free, :todo2)
        m = MAT_FIJO
        fx = Dict{Int, Float64}(1 => m.sigma, IPHI => m.phi, IALPHA => m.alpha,
                                ICL => cL_de_Lambda(m.Lambda, m.sigma, m.phi, m.alpha),
                                IRL => PG_RL, 6 => PG_RK, IE => E_FIJO)
        libre = PG_MS == "libre"
        libre || (fx[IMS] = parse(Float64, PG_MS) / 1000)
        for dA in PG_DA, d2 in PG_D2, fv in PG_FV, f2 in PG_F2
            (fv + f2 > 0.95 || d2 > dA) && continue
            push!(c, acop_cfg("GM"; geom = (dA, d2, fv, f2), fx = fx,
                              free = libre ? [IMS] : Int[], d = 0.6,
                              nstarts = libre ? 4 : 1))
        end
    end
    # Penalización del pico T30
    if run in (:pk, :todo2)
        for pk in (0.0, 0.1, 1.0)
            push!(c, mkcfg("PK pico reg=$pk"; free = fr, fixed = geo, pkreg = pk))
        end
    end
    # Conflicto ficha y aula
    if run in (:sets, :todo2)
        push!(c, mkcfg("SE solo aula"; free = fr, fixed = geo, sets = [:aula]))
        push!(c, mkcfg("SE ficha peso 0.05"; free = fr, fixed = geo, wset = 0.05))
        push!(c, mkcfg("SE ficha peso 1"; free = fr, fixed = geo, wset = 1.0))
    end
    # Plenum de la ficha con el aula libre (el 400 mm es hipótesis)
    if run in (:plenumaula, :todo2)
        for d in (0.1, 0.2, 0.3, 0.6)
            n = round(Int, d * 1e3)
            push!(c, mkcfg("PL plenum ficha $n mm"; d = d, free = fr, fixed = geo))
        end
    end
    # Ángulos libres (th0, sth, thmin)
    if run in (:angulos, :todo2)
        push!(c, mkcfg("AN angulos libres"; free = vcat(fr, [8, 9, 10]), fixed = geo))
    end
    # Rangos relajados
    if run in (:relajado, :todo2)
        push!(c, mkcfg("RB rangos relajados"; free = fr, fixed = geo,
                       bounds = RELAX_BOUNDS))
        push!(c, mkcfg("RB relajado + E,dl";
                       free = vcat(fr, [IE, IDL]), fixed = geo,
                       bounds = RELAX_BOUNDS))
    end
    # Tolerancia del aula
    if run in (:tol, :todo2)
        for ts in (0.5, 2.0)
            push!(c, mkcfg("T tolerancia x$ts"; free = fr, fixed = geo, tolsc = ts))
        end
    end
    # Forma del perfil
    if run in (:perfil, :todo2)
        push!(c, mkcfg("PF curva p=1"; free = fr, fixed = geo, curvep = 1.0))
        push!(c, mkcfg("PF curva p=3"; free = fr, fixed = geo, curvep = 3.0))
        push!(c, mkcfg("PF rampa"; free = fr, fixed = geo, profile = :ramp))
    end

    # Solo aula: la ficha no entra en la pérdida, pero se evalúa en el informe
    if run == :soloaula
        solo(n; free = fr, fixed = geo, kw...) =
            mkcfg(n; free = free, fixed = fixed, sets = [:aula], kw...)
        push!(c, solo("SA solo aula"))
        push!(c, solo("SA solo aula, sin pico T30"; pkreg = 0.0))
        push!(c, solo("SA solo aula, fv libre, sin pico T30";
                      free = vcat(fr, [IFV]), fixed = Dict{Int, Float64}(IF2 => 0.30),
                      pkreg = 0.0, bounds = FV_FREE_BOUNDS, nstarts = 15))
        push!(c, solo("SA solo aula, rangos relajados, sin pico T30";
                      pkreg = 0.0, bounds = RELAX_BOUNDS))
    end

    isempty(c) && error("RUN desconocido: $run")
    return c
end

# Ejecución: los casos van en serie (comparten estado global); el paralelismo está dentro de fit (arranques)
function setup_case(c)
    PROFILE[]   = c.profile
    FRAME_MODE[] = c.frame
    c.film in S.FILM_MODES || error("película desconocida: $(c.film) (serie | paralelo)")
    FILM_MODE[]  = c.film
    RES_SHIFT[] = c.shift
    TOL_SCALE[] = c.tolsc
    tv = Vector{Float64}(c.tolvec)
    length(tv) == 6  && (tv = [tv[k] for k in 1:6 for _ in 1:3])
    length(tv) == 18 || error("tolvec debe tener 18 (tercios) o 6 (octavas) valores")
    TOL_VEC[] = tv
    W_SET[:ficha] = c.wset
    set_ficha!(c.ficha_obj === nothing ? TARGETS : c.ficha_obj)
    TOL_FICHA[] = c.tolficha
    ENVELOPE[]  = c.envelope
    c.residuo === nothing && !RES_DEF_OK &&
        error("El caso «", c.name, "» usa el residuo por defecto, pero no se encontró ningún CSV ",
              "de residuo válido en ", MC_ROOT_FIT, ". Elige una carpeta de residuo en el caso.\n",
              "Intentos:\n", join(first(RES_DIAG, 6), "\n"))
    set_residuo!(c.residuo === nothing ? RES_DEF : c.residuo)
    set_pk_window!(c.pkwin...)
    empty!(ROOMS); append!(ROOMS, c.rooms)
    PK_REG[]    = c.pkreg
    VAL_REG[]   = c.valreg
	SHAPE_REG[] = c.shapereg
    c.obj in (:ponderada, :paris) || error("obj debe ser :ponderada o :paris")
    OBJ[]       = c.obj
    CURVE_P[]   = c.curvep
    w18 = length(c.waula) == 6 ? [c.waula[k] for k in 1:6 for _ in 1:3] : Vector{Float64}(c.waula)
    W_LOSS[] = w18
    d18 = get(FEM_DELTA_TABLE, c.name, zeros(18))
    DELTA_FEM[] = length(d18) == 6 ? [d18[k] for k in 1:6 for _ in 1:3] : Vector{Float64}(d18)
    WF_LOSS[]   = SV6(c.wficha)
    empty!(BOUNDS); merge!(BOUNDS, c.bounds)

    QUAD[]    = QUAD_FAST
    COUPLED[] = c.coupled
    CCACHE[]  = nothing
    if c.coupled
        for i in (IDA, ID2, IF2, IFV, 10, ILP, IRC, IMC, IWN, IPA, IRE, IME)
            i in c.free && error("Aula acoplada: ", PSPACE[i][1],
                                 " debe ir FIJO (la caché de la cavidad depende de la geometría y de θmin)")
        end
        c.profile == :curve || error("Aula acoplada: solo perfil :curve")
        tc = time()
        CCACHE[] = build_ccache(c; res = CC_FAST, quad = QUAD_FAST)
        @printf("  [caché de la cavidad acoplada (M≤%d, N≤%d, %d rebanadas, cuadratura %s): %.1f s]\n",
                CC_FAST.M, CC_FAST.N, CC_FAST.nc, FIT_RULE, time() - tc)
    end
end

function run_config(c; screen = false)
    setup_case(c)
    r = fit(; free = c.free, sets = c.sets, fixed = c.fixed, opts = c.opts,
            nstarts = screen ? SCR_NS : c.nstarts, seed = c.seed,
            iters = screen ? SCR_ACT[] : ITERS, screen = screen,
            start = hasproperty(c, :start) ? c.start : nothing)
    out = screen ? r.loss : report((; r..., cfg = c), c.name)
    COUPLED[] = false
    CCACHE[]  = nothing
    QUAD[]    = QUAD_FAST
    return out
end

# Reanudar tras una caída (REANUDAR=1, lo pone lanzar_plan.jl): OUT_DIR/_reanudar/cribado.csv (caso, pérdida)
# y caso_<slug>.jls (cada caso completo). Sin REANUDAR=1 se borra todo al empezar.
dir_reanudar() = joinpath(OUT_DIR, "_reanudar")
reanudando() = get(ENV, "REANUDAR", "0") == "1"

function preparar_reanudar()
    d = dir_reanudar()
    reanudando() || rm(d; force = true, recursive = true)
    mkpath(d)
end

function anotar_cribado(nombre, l)
    open(joinpath(dir_reanudar(), "cribado.csv"), "a") do io
        println(io, fmtcsv(nombre), ",", fmtcsv(Float64(l)))
    end
end

function reanudar_cribado()
    out = Dict{String, Float64}()
    f = joinpath(dir_reanudar(), "cribado.csv")
    (reanudando() && isfile(f)) || return out
    for ln in eachline(f)
        i = findlast(',', ln); i === nothing && continue
        nm = replace(strip(ln[1:i-1], '"'), "\"\"" => "\"")
        v = tryparse(Float64, ln[i+1:end])
        v === nothing || (out[nm] = v)
    end
    isempty(out) || println("  [reanudar] cribado: ", length(out), " casos ya hechos")
    return out
end

archivo_caso(nombre) = joinpath(dir_reanudar(), "caso_" * slugify(nombre) * ".jls")
guardar_caso_hecho(nombre, m, t) = serialize(archivo_caso(nombre), (nombre, m, t))
function caso_hecho(nombre)
    f = archivo_caso(nombre)
    (reanudando() && isfile(f)) || return nothing
    try
        return deserialize(f)
    catch e
        @warn "no se pudo leer el caso guardado; se repite" caso = nombre exception = e
        return nothing
    end
end

function cribar(cfgs)
    println("\n", "="^72, "\nCRIBADO: ", length(cfgs), " casos × ", SCR_NS,
            " arranques × ", SCR_ACT[], " iteraciones")
    ls = fill(Inf, length(cfgs)); t0 = time()
    previos = reanudar_cribado()                  # caso => pérdida de un intento anterior
    for (i, c) in enumerate(cfgs)
        if haskey(previos, c.name)
            ls[i] = previos[c.name]
            @printf("  [cribado %d/%d] %-44s pérdida %.4g   (ya hecho antes de reanudar)\n",
                    i, length(cfgs), first(c.name, 44), ls[i])
            continue
        end
        try
            ls[i] = run_config(c; screen = true)
        catch e
            e isa InterruptException && rethrow()
            COUPLED[] = false; CCACHE[] = nothing; QUAD[] = QUAD_FAST
            @warn "cribado: el caso falló y se descarta" caso = c.name exception = e
        end
        @printf("  [cribado %d/%d | %.1f min] %-44s pérdida %.4g   (mejor hasta ahora %.4g)\n",
                i, length(cfgs), (time() - t0) / 60, first(c.name, 44), ls[i], minimum(ls))
        anotar_cribado(c.name, ls[i])
        # prueba de lanzar_plan.jl: PRUEBA_CAIDA=k simula un fallo nativo tras el caso k del cribado
        if get(ENV, "PRUEBA_CAIDA", "") == string(i) && !reanudando()
            println("Exception: EXCEPTION_ACCESS_VIOLATION (simulada por PRUEBA_CAIDA)"); flush(stdout); exit(1)
        end
        flush(stdout)
        GC.gc()
    end
    ref  = SCR_REF > 0 ? SCR_REF : minimum(ls)
    keep = findall(l -> isfinite(l) && l <= (1 + SCR_TOL) * ref, ls)
    sort!(keep; by = i -> ls[i])
    SCR_MAX_ACT[] > 0 && length(keep) > SCR_MAX_ACT[] && (keep = keep[1:SCR_MAX_ACT[]])
    println("Cribado: referencia ", round(ref, sigdigits = 4), "  → pasan ", length(keep),
            " de ", length(cfgs), " (pérdida ≤ ", 1 + SCR_TOL, "×referencia)")
    mkpath(OUT_DIR)
    write_csv(joinpath(OUT_DIR, "cribado.csv"), ["caso", "perdida_cribado", "pasa"],
              [Any[c.name, ls[i], Int(i in keep)] for (i, c) in enumerate(cfgs)])
    return cfgs[keep]
end

# Escritura de CSV genérica (texto entre comillas, números con 6 cifras significativas)
fmtcsv(x::Bool) = x ? "1" : "0"
fmtcsv(x::Integer) = string(x)
fmtcsv(x::AbstractFloat) = isfinite(x) ? @sprintf("%.6g", x) : "NaN"
fmtcsv(x::Symbol) = fmtcsv(string(x))
fmtcsv(x::AbstractString) = "\"" * replace(x, "\"" => "\"\"") * "\""

function write_csv(path, header, rows)
    open(path, "w") do io
        println(io, join(header, ","))
        for r in rows
            println(io, join(fmtcsv.(r), ","))
        end
    end
end

# Todos los CSV globales; se llama tras cada caso para que lo calculado quede en disco si el proceso se cae
function escribir_salidas(summary, tiempos)
    isempty(summary) && return
    mkpath(OUT_DIR)
    open(joinpath(OUT_DIR, "resumen_ajustes.csv"), "w") do io
        println(io, "caso,react,nlib,rmse_ficha,rmse_aula,perdida,ms_g,phi,dA_mm,d2_mm,fv,f2,dloss,pico_Hz,T30_ok,arranques_eq,arranques,",
                "ea_125,ea_250,ea_500,ea_1000,ea_2000,ea_4000,ef_125,ef_250,ef_500,ef_1000,ef_2000,ef_4000")
        for (n, m) in summary
            @printf(io, "\"%s\",%s,%d,%.4f,%.4f,%.4f,%.1f,%.4f,%.1f,%.1f,%.3f,%.3f,%.3f,%d,%d,%d,%d",
                    n, string(m.react), m.nfree, m.ficha, m.aula, m.loss, m.ms * 1e3, m.phi,
                    m.dA * 1e3, m.d2 * 1e3, m.fv, m.f2, m.dloss, m.pico, m.pkok, m.ngood, m.nruns)
            for v in m.err_aula[ICT]; @printf(io, ",%.4f", v); end
            for v in m.err_ficha;     @printf(io, ",%.4f", v); end
            println(io)
        end
    end
    # parametros_ajustes.csv: un caso por fila
    pnames = collect(keys(summary[1][2].par))
    write_csv(joinpath(OUT_DIR, "parametros_ajustes.csv"),
              vcat(["caso", "react", "nlib", "perdida", "arranques_eq", "arranques", "pico_Hz",
                    "T30_ok", "tiempo_s"], string.(pnames)),
              [vcat(Any[n, m.react, m.nfree, m.loss, m.ngood, m.nruns, m.pico, m.pkok, tiempos[k]],
                    Any[m.par[q] for q in pnames])
               for (k, (n, m)) in enumerate(summary)])

    # bandas_detalle.csv: caso x banda (tablas FICHA y AULA)
    bnames = collect(keys(summary[1][2].bands[1]))
    write_csv(joinpath(OUT_DIR, "bandas_detalle.csv"),
              vcat(["caso"], string.(bnames)),
              [vcat(Any[n], Any[b[q] for q in bnames])
               for (n, m) in summary for b in m.bands])

    # dispersion_arranques.csv: caso x parámetro libre
    write_csv(joinpath(OUT_DIR, "dispersion_arranques.csv"),
              ["caso", "arranques_eq", "arranques", "parametro", "min", "max",
               "rango_lo", "rango_hi", "spread_rel", "poco_identificable"],
              [Any[n, m.ngood, m.nruns, q.param, q.vmin, q.vmax, q.lo, q.hi, q.spread, q.flag]
               for (n, m) in summary for q in m.disp])

    # fem_entrada.csv: entrada de fem.jl (--fit <carpeta>); zs_file apunta a <slug>_layer.csv
    write_csv(joinpath(OUT_DIR, "fem_entrada.csv"),
              ["caso", "slug", "dA_m", "d2_m", "fv", "f2", "curvep", "perfil", "ms_kgm2",
               "Rf_Rayl", "rho0", "c0", "h_fibra_m", "zs_file",
               "th0", "sth", "thmin", "thmax_small", "thmax_large", "dloss", "modelo_losa"],
              [Any[n, m.slug, m.fem.dA, m.fem.d2, m.fem.fv, m.fem.f2, m.fem.curvep,
                   m.fem.perfil, m.fem.ms, m.fem.Rf, m.fem.rho0, m.fem.c0, m.fem.h,
                   m.fem.zs_file, m.fem.th0, m.fem.sth, m.fem.thmin, m.fem.thmaxs,
                   m.fem.thmaxl, m.fem.dloss, "capa_exacta_rho_K"] for (n, m) in summary])
end

function run_all(run::Symbol = RUN)
    run == :autotest && return autotest()
    println("Plan: ", run, "   |   Hilos de Julia: ", nthreads(),
            nthreads() == 1 ? "   (¡arranca con `julia -t 12` para paralelizar!)" : "")
    summary = []
    tiempos = Float64[]
    fallidos = String[]
    t0 = time()
    cfgs = make_configs(run)
    isempty(CASE_ONLY[]) || (cfgs = filter(c -> c.name in CASE_ONLY[], cfgs))
    println("Casos: ", length(cfgs))
    # cribado: SCR_IT del entorno o, si no se da, el que propone el plan (PLAN_CRIBADO)
    preparar_reanudar()
    SCR_ACT[], SCR_MAX_ACT[] = SCR_IT > 0 ? (SCR_IT, SCR_MAX) : get(PLAN_CRIBADO, run, (0, SCR_MAX))
	if SCR_ACT[] > 0 && length(cfgs) > 1
        cfgs = cribar(cfgs)
        isempty(cfgs) && (println("Ningún caso pasa el cribado."); return [])
    end
       for (ic, c) in enumerate(cfgs)
        println("\n", "#"^72, "\n# [", ic, "/", length(cfgs), "] ", c.name, "\n", "#"^72)
        flush(stdout)
        hecho = caso_hecho(c.name)
        if hecho !== nothing
            println("  [reanudar] caso ya completado antes de la caída: se reutiliza su resultado")
            push!(summary, (hecho[1], hecho[2])); push!(tiempos, hecho[3])
            escribir_salidas(summary, tiempos)
            continue
        end
        tc = time()
        try
            m = run_config(c)
            push!(summary, (c.name, m))
            push!(tiempos, time() - tc)
            guardar_caso_hecho(c.name, m, tiempos[end])
            @printf("  [tiempo del caso: %.1f s | quedan %d casos, ≈ %.0f min]\n",
                    tiempos[end], length(cfgs) - ic, mean(tiempos) * (length(cfgs) - ic) / 60)
            flush(stdout)
            escribir_salidas(summary, tiempos)
        catch e
            e isa InterruptException && rethrow()
            COUPLED[] = false
            CCACHE[]  = nothing
            QUAD[]    = QUAD_FAST
            push!(fallidos, c.name)
            @error "El caso falló y se salta" caso = c.name exception = (e, catch_backtrace())
        end
        GC.gc()                                       # libera memoria entre casos
    end
    @printf("\nTiempo total: %.1f s con %d hilos\n", time() - t0, nthreads())
    isempty(fallidos) || println("Casos fallidos (", length(fallidos), "): ", join(fallidos, " | "))
    isempty(summary) && (println("No se ha ejecutado ningún caso."); return summary)

    println("\n", "="^72, "\nRESUMEN (RMSE; aula: tercios con peso > 0; menor = mejor)")
    println(rpad("caso", 38), rpad("react", 14), rpad("nlib", 5), rpad("ficha", 7),
            rpad("aula", 7), rpad("pérd.", 8), rpad("ms[g]", 7), rpad("φ", 6),
            rpad("dA", 6), rpad("d2", 6), rpad("fv", 6), rpad("f2", 6), rpad("δ", 6),
            rpad("pico", 6), rpad("T30", 5), rpad("V2k", 5), "arranques")
    for (n, m) in summary
        println(rpad(first(n, 36), 38), rpad(string(m.react), 14), rpad(m.nfree, 5),
                rpad(r2(m.ficha), 7), rpad(r2(m.aula), 7),
                rpad(round(m.loss, sigdigits = 3), 8),
                rpad(round(Int, m.ms * 1e3), 7), rpad(round(m.phi, digits = 2), 6),
                rpad(round(Int, m.dA * 1e3), 6), rpad(round(Int, m.d2 * 1e3), 6),
                rpad(r2(m.fv), 6), rpad(r2(m.f2), 6), rpad(round(m.dloss, digits = 3), 6),
                rpad(m.pico, 6), rpad(m.pkok ? "✓" : "✗", 5), rpad(m.vlok ? "✓" : "✗", 5),
                "$(m.ngood)/$(m.nruns)")
    end

    # Error por banda (modelo - objetivo): comparable aunque cambien tolerancias o pesos
    println("\nERROR POR BANDA (modelo - objetivo)   aula: 250 / 500 / 1k / 2k / 4k   |   ficha: 250 / 1k")
    for (n, m) in summary
        ea, ef = m.err_aula, m.err_ficha
        println(rpad(first(n, 36), 38),
                join([@sprintf("%+.2f", ea[ICT[i]]) for i in 2:6], "  "), "   |   ",
                @sprintf("%+.2f  %+.2f", ef[2], ef[4]))
    end

    # Ranking: solo casos con pico en la ventana del T30 y valle a 2 kHz
	println("  penalización de forma = ", SHAPE_REG[])
    println("\nRANKING (pico en 500–630 Hz Y valle a 2 kHz; por pérdida, comparable dentro del plan)")
    ok = [(n, m) for (n, m) in summary if m.pkok && m.vdep >= VAL_MARG]
    if isempty(ok)
        println("  Ningún caso cumple ambas condiciones: sube AC_PK / AC_VAL o amplía la rejilla de geometría.")
    else
        for (n, m) in sort(ok; by = x -> x[2].loss)
            println("  ", rpad(first(n, 44), 46), "pérd. ", rpad(round(m.loss, sigdigits = 3), 8),
                    "aula ", rpad(r2(m.aula), 6), "ficha ", rpad(r2(m.ficha), 6),
                    "valle ", rpad(@sprintf("%.3f", m.vdep), 7), "arranques ", m.ngood, "/", m.nruns)
        end
    end

    println("\nCSV de cada caso (octavas, tercios, capa ρ-K), resumen_ajustes.csv, parametros_ajustes.csv, ",
            "bandas_detalle.csv, dispersion_arranques.csv y fem_entrada.csv en ./$OUT_DIR/")

    println("\nLectura: 'T30 ✓' = el máximo del aula cae en 500–630 Hz; 'V2k ✓' = α(2 kHz) queda por debajo de ",
            "α(1.6k) y α(2.5k). Compara 'pérd.' solo ",
            "entre casos del mismo plan y con los mismos pesos/tolerancias (usa el error por banda ",
            "para el resto). Desconfía de ajustes con parámetros pegados a los límites o con pocos ",
            "arranques equivalentes. La geometría del plenum (fv, f2, d2, dA) debería venir del plano.")
    return summary
end

let fd = get(ENV, "FEM_DELTA", ""), co = get(ENV, "CASO", "")
    isempty(fd) || println("Corrección FEM cargada para ", set_fem_delta!(fd), " casos")
    isempty(co) || (CASE_ONLY[] = String.(split(co, ";")))
end

RUN == :autotest && include(joinpath(@__DIR__, "autotest_fit.jl"))

results = run_all(RUN)
