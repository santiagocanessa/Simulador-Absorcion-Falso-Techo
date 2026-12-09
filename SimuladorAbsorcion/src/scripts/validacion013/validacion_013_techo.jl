# validacion_013_techo.jl: predice el T30 del aula 013 con el alfa del techo obtenido en la 016 y lo compara con el medido.
# Dos techos: el residuo del MC de la 016 y el modelo ajustado por el optimizador (FIT_DIR, FIT_CASO).
# Lee (carpeta del script o variables de entorno): materiales_013.csv y las salidas del MC de la 016 (MC016_DIR):
# residuo_techo_resumen/tercios.csv, muestras_alpha_techo_*.csv y muestras_parametros.csv. Escribe: mc_results_validacion_013_<modelo>/
# Modos de muestreo (MODO_TECHO): pareado (muestras con sus k y V, lo correcto), muestras (k y V aparte, sobreestima
# la dispersión) o resumen (Normal truncada por banda); auto elige el mejor disponible.
# Variables: MODELO (fk, eyring, sabine), MODO_TECHO, SIGMA_S, MAT_INTERP, CSV_* y MUESTRAS_* para cambiar rutas.

using Random, Distributions, Statistics, StatsBase, DelimitedFiles, Printf

const V0   = 354.375          # m^3  aula 016 (volumen con el que se hizo el MC de la 016)
const V013 = 724.5            # m^3 aula 013 (157,5 m^2 de planta)

# Ambiente de la medición en la 013 para el 4mV de la predicción (las muestras de la 016 ya llevan el suyo)
const TEMP_C_013 = 20.5       # ºC
const HR_013     = 40.0       # %
const P_ATM_013  = 93700.0    # Pa  (Valladolid; cambiar si se tiene la presión del día)

const T_AIRE = 273.15 + TEMP_C_013      # K
const HR     = HR_013
const P_ATM  = P_ATM_013
const T0     = 293.15                   # constantes de la ISO 9613-1 (no tocar)
const p0     = 101325.0
const T01    = 273.16

const SUPERFICIES_013 = (
    techo     = 157.5 - 11.23 - 14.4,    # 131,87 m^2 de placas
    suelo     = 61.0,
    paredes   = 214.39,
    ventanas  = 10.35,
    puerta    = 6.72,
    sillas    = 76.3,
    tarima    = 24.66,
    perfiles  = 11.23,
    luminaria = 14.4,
)

# Fitzroy-Kuttruff: paredes en el eje Y = 2 x 4,5 m x 10,5 m; el resto en X. Ventanas y puerta van con las paredes
const S_PAREDES_Y_013 = 2 * 4.5 * 10.5   # 94,5 m^2

# Incertidumbre relativa (lognormal) de cada superficie de la 013. 0 = sin incertidumbre
const SIGMA_S = parse(Float64, get(ENV, "SIGMA_S", "0.03"))

# Bandas
const BANDS  = [125, 250, 500, 1000, 2000, 4000]
const NB     = length(BANDS)
const THIRDS = [100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000,
                1250, 1600, 2000, 2500, 3150, 4000, 5000]
const NT     = length(THIRDS)
const ICT        = [2 + 3 * (k - 1) for k in 1:NB]
const OCT_THIRDS = [(i - 1):(i + 1) for i in ICT]        # los 3 tercios de cada octava
@assert THIRDS[ICT] == BANDS

# Datos
const T30_013 = [1.49, 1.44, 1.71, 1.67, 1.45, 1.29, 1.16, 0.99, 1.06, 1.25,
                 1.27, 1.49, 1.58, 1.56, 1.49, 1.36, 1.24, 1.15]
#                1000  1250  1600  2000  2500  3150  4000  5000
# MeasUnct (%) del XL2, mismos tercios (100-5000 Hz)
const UNC_013 = [10.36, 8.87, 7.19, 6.51, 6.24, 5.90, 5.52, 5.34, 4.60, 3.76,
                 3.34, 2.76, 2.36, 2.13, 1.95, 1.82, 1.69, 1.57]

# Ajustes y rutas
const MODELO      = Symbol(get(ENV, "MODELO", "fk"))
MODELO in (:fk, :eyring, :sabine) || error("MODELO debe ser fk, eyring o sabine")
const MAT_INTERP  = Symbol(get(ENV, "MAT_INTERP", "loglin"))
const APP_DIR     = normpath(joinpath(@__DIR__, "..", "..", ".."))
# MC de la 016 (16-nov, Fitzroy-Kuttruff). Los CSV antiguos (29-oct, Eyring) siguen en esta carpeta.
const MC016_DIR   = get(ENV, "MC016_DIR", joinpath(APP_DIR, "Resultados", "MonteCarloTecho",
                                                   "MonteCarloTecho_2026-11-16_20-29-07"))
mc016(n) = joinpath(MC016_DIR, "mc_residuo_016_" * n)
const MUESTRAS_OCT  = get(ENV, "MUESTRAS_OCT",  mc016("muestras_alpha_techo_oct.csv"))
const MUESTRAS_TERC = get(ENV, "MUESTRAS_TERC", mc016("muestras_alpha_techo_tercios.csv"))
const CSV_PARAMS    = get(ENV, "CSV_PARAMS",    mc016("muestras_parametros.csv"))
const CSV_MAT     = get(ENV, "CSV_MAT",  joinpath(@__DIR__, "materiales_013.csv"))
const CSV_OCT     = get(ENV, "CSV_OCT",  mc016("residuo_techo_resumen.csv"))
const CSV_TERC    = get(ENV, "CSV_TERC", mc016("residuo_techo_tercios.csv"))
# Modelo ajustado (techo "MODELO"): <FIT_DIR>/<FIT_CASO>_tercios.csv, columna residuo_modelo
const FIT_DIR     = get(ENV, "FIT_DIR", joinpath(APP_DIR, "Resultados", "Optimizador", "ajustes", "fit_results_geometria"))
const FIT_CASO    = get(ENV, "FIT_CASO", "ge_da_0_86_d2_0_5_fv_0_15_f2_0_5_p_1_0")
const OUT_DIR     = joinpath(@__DIR__, "mc_results_validacion_013_" * String(MODELO))   # la carpeta antigua no se toca

# Materiales
function a_tercio(tab)
    lf = log.(Float64.(BANDS))
    map(THIRDS) do f
        x = log(Float64(f))
        x <= lf[1]   && return tab[1]
        x >= lf[end] && return tab[end]
        i = findlast(<=(x), lf)
        tab[i] + (tab[i + 1] - tab[i]) * (x - lf[i]) / (lf[i + 1] - lf[i])
    end
end
a_escalon(tab) = [tab[argmin(abs.(log.(Float64.(BANDS)) .- log(Float64(f))))] for f in THIRDS]
mat3(tab) = MAT_INTERP == :escalon ? a_escalon(tab) : a_tercio(tab)

function carga_materiales(path)
    isfile(path) || error("No encuentro $path")
    D, h = readdlm(path, ',', header = true)
    fcs = [Int(round(parse(Float64, strip(string(x))))) for x in vec(h)[3:end]]
    fcs == BANDS || error("La cabecera de $path debe ser material,S_013_m2,$(join(BANDS, ','))")
    nombres = Symbol[]; S = Dict{Symbol, Float64}(); AL = Dict{Symbol, Vector{Float64}}()
    for i in axes(D, 1)
        m = Symbol(strip(string(D[i, 1])))
        S[m] = Float64(D[i, 2])
        m == :techo && continue
        AL[m] = Float64.(D[i, 3:end])
        push!(nombres, m)
    end
    sust = Symbol[]
    for (m, v) in pairs(SUPERFICIES_013)
        v === nothing && continue
        haskey(S, m) || error("SUPERFICIES_013 incluye '$m', que no está en $path")
        S[m] = Float64(v); push!(sust, m)
    end
    isempty(sust) || @info "Superficies tomadas del script (no del CSV): $(join(sust, ", "))"
    haskey(S, :techo) || error("Falta la fila 'techo' en $path")
    isempty(nombres) && error("No hay materiales en $path")
    mats   = Tuple(nombres)
    S013   = merge((techo = S[:techo],), NamedTuple{mats}(Tuple(S[m] for m in mats)))
    AL_OCT = NamedTuple{mats}(Tuple(AL[m] for m in mats))
    AL3    = NamedTuple{mats}(Tuple(mat3(AL[m]) for m in mats))
    return mats, S013, AL_OCT, AL3
end

const MATS, S013, AL_OCT, AL3 = carga_materiales(CSV_MAT)
const NM = length(MATS)

# Absorción del aire (ISO 9613-1)
function Psat(T)
    C = -6.8346 * (T01 / T)^1.261 + 4.6151
    return p0 * 10.0^C
end
FRO(h, P)    = (P / p0) * (24.0 + 4.04e4 * h * (0.02 + h) / (0.391 + h))
FRN(h, P, T) = (P / p0) * (T / T0)^(-0.5) *
               (9.0 + 280.0 * h * exp(-4.17 * ((T / T0)^(-1/3) - 1.0)))

function absorcion_aire(f, frO, frN, T, P)           # dB/m
    termo_clasico = 1.84e-11 * (P / p0)^(-1) * (T / T0)^0.5
    termo_relax   = (T / T0)^(-5/2) * (
        0.01275 * exp(-2239.1 / T) / (frO + f^2 / frO) +
        0.1068  * exp(-3352.0 / T) / (frN + f^2 / frN))
    return 8.686 * f^2 * (termo_clasico + termo_relax)
end

function termino_aire(V, T, hr, P; fs)               # 4mV por banda (m^2)
    h   = hr * (Psat(T) / p0) / (P / p0)
    frO = FRO(h, P)
    frN = FRN(h, P, T)
    return [4 * (absorcion_aire(Float64(f), frO, frN, T, P) / 4.343) * V for f in fs]
end

# Carga de bandas

function carga_techo(path)
    isfile(path) || error("No encuentro $path")
    D, h = readdlm(path, ',', header = true)
    nombres = String.(strip.(string.(vec(h))))
    col(n) = findfirst(==(n), nombres)
    for n in ("fc_Hz", "media", "desv")
        col(n) === nothing && error("$path: falta la columna $n")
    end
    g(n) = Float64.(D[:, col(n)])
    mu = g("media")
    # alpha del techo nominal: nominal_<MODELO> (CSV antiguos) o nominal (CSV nuevos, una sola fórmula)
    cn = MODELO == :fk ? "nominal_fk" : "nominal_" * String(MODELO)
    nom = col(cn) !== nothing ? g(cn) : col("nominal") !== nothing ? g("nominal") : mu
    if col("formula") !== nothing
        fml = strip(string(D[1, col("formula")]))
        esperada = MODELO == :fk ? "fitzroy_kuttruff" : String(MODELO)
        fml == esperada || @warn "$path está hecho con $fml y la predicción usa $esperada: el residuo y la predicción no son coherentes"
    end
    return (fc = Int.(round.(g("fc_Hz"))), nom = nom, mu = mu, sigma = g("desv"))
end

# Muestras de alpha del techo: sin cabecera, una columna por banda del CSV de resumen
function carga_alpha(path, c)
    isfile(path) || return nothing
    A = Float64.(readdlm(path, ','))
    size(A, 2) == length(c.fc) ||
        error("$path tiene $(size(A, 2)) columnas y el resumen tiene $(length(c.fc)) bandas ($(c.fc))")
    d = maximum(abs.(vec(mean(A, dims = 1)) .- c.mu))
    d > 0.005 && @warn "$path: la media de las muestras difiere del resumen en hasta $(round(d, digits = 4))"
    return A
end

function banda_terc()
    c   = carga_techo(CSV_TERC)
    idx = [findfirst(==(f), THIRDS) for f in c.fc]
    any(isnothing, idx) && error("CSV de tercios con frecuencias fuera de $THIRDS")
    return (res = :terc, fc = c.fc, idx = idx, nom = c.nom, mu = c.mu, sigma = c.sigma, As = carga_alpha(MUESTRAS_TERC, c),
            Tmed = T30_013[idx], unc = UNC_013[idx], AL = map(a -> a[idx], AL3))
end

function banda_oct()
    c   = carga_techo(CSV_OCT)
    idx = [findfirst(==(f), BANDS) for f in c.fc]
    any(isnothing, idx) && error("CSV de octavas con frecuencias fuera de $BANDS")
    # Octava medida = media de los T30 de sus 3 tercios (misma agrupación que el MC de la 016)
    Tmed = [mean(T30_013[OCT_THIRDS[j]]) for j in idx]
    unc  = [mean(UNC_013[OCT_THIRDS[j]]) for j in idx]
    return (res = :oct, fc = c.fc, idx = idx, nom = c.nom, mu = c.mu, sigma = c.sigma, As = carga_alpha(MUESTRAS_OCT, c),
            Tmed = Tmed, unc = unc, AL = map(a -> a[idx], AL_OCT))
end

# Parámetros (V, k_*) del MC de la 016, con cabecera (si existen)
function carga_params()
    isfile(CSV_PARAMS) || return nothing
    P, h = readdlm(CSV_PARAMS, ',', header = true)
    return (P = Float64.(P), hdr = String.(vec(h)))
end

const MODO_PED = Symbol(get(ENV, "MODO_TECHO", "auto"))
const PARAMS   = MODO_PED == :resumen || MODO_PED == :muestras ? nothing : carga_params()

function modo_de(b)
    MODO_PED == :resumen && return :resumen
    if b.As === nothing
        MODO_PED == :auto || error("MODO_TECHO=$MODO_PED pero no existen las muestras de alpha (res = $(b.res))")
        return :resumen
    end
    MODO_PED == :muestras && return :muestras
    ok = PARAMS !== nothing && size(PARAMS.P, 1) == size(b.As, 1)
    if !ok
        MODO_PED == :pareado && error("MODO_TECHO=pareado requiere $CSV_PARAMS con $(size(b.As, 1)) filas")
        PARAMS !== nothing && @warn "muestras_parametros.csv tiene $(size(PARAMS.P, 1)) filas y las muestras de alpha $(size(b.As, 1)): no se puede parear"
    end
    return ok ? :pareado : :muestras
end

# T30 predicho
# Fitzroy-Kuttruff, la misma implementación que el MC de la 016 (mc_residuo_016.jl, aire contado una vez).
# Sw, alpha_w: paredes (X, Y, ventanas, puerta); Sc, alpha_c: techo, suelo y el resto
function T_fk(V, Sw, alpha_w, Sc, alpha_c, m4V)
    Swt = sum(Sw); Sct = sum(Sc); S = Swt + Sct
    Aw  = sum(Sw .* alpha_w); Ac = sum(Sc .* alpha_c)
    rho   = 1 - (Aw + Ac + m4V) / S
    rho >= 1 && return Inf
    rho <= 1e-12 && return 0.0
    rho_w  = 1 - Aw / Swt
    rho_c  = 1 - Ac / Sct
    Delta_w  = sum((1 .- alpha_w) .* ((1 .- alpha_w) .- rho_w) .* Sw .^ 2) / (rho_w * Swt)^2
    Delta_c  = sum((1 .- alpha_c) .* ((1 .- alpha_c) .- rho_c) .* Sc .^ 2) / (rho_c * Sct)^2
    L   = -log(rho)
    Awc = S^2 * (L + Delta_w) * (L + Delta_c) / (S * L + Swt * Delta_c + Sct * Delta_w)
    return 0.161 * V / Awc
end

const GRUPO_PAREDES = (:paredes, :ventanas, :puerta)
const FY_013 = S_PAREDES_Y_013 / SUPERFICIES_013.paredes      # fracción de "paredes" en el eje Y

function T_pred(fcs, V, S, k, alpha_t, AL; modelo = MODELO)
    aire = termino_aire(V, T_AIRE, HR, P_ATM; fs = fcs)          # 4mV (m^2) por banda
    cl(a) = min.(a, 1.0)
    if modelo == :fk
        T = Vector{Float64}(undef, length(fcs))
        for j in eachindex(fcs)
            Sw = Float64[]; alpha_w = Float64[]; Sc = [S.techo]; alpha_c = [min(alpha_t[j], 1.0)]
            for m in MATS
                a = min(AL[m][j] * k[m], 1.0)
                if m == :paredes
                    append!(Sw, (S[m] * (1 - FY_013), S[m] * FY_013)); append!(alpha_w, (a, a))
                elseif m in GRUPO_PAREDES
                    push!(Sw, S[m]); push!(alpha_w, a)
                else
                    push!(Sc, S[m]); push!(alpha_c, a)
                end
            end
            T[j] = T_fk(V, Sw, alpha_w, Sc, alpha_c, aire[j])
        end
        return T
    end
    A = S.techo .* cl(alpha_t)
    for m in MATS
        A = A .+ S[m] .* cl(AL[m] .* k[m])
    end
    Stot = sum(S)
    if modelo == :eyring
        ab = min.(A ./ Stot, 0.999)
        return 0.161 .* V ./ (-Stot .* log.(1 .- ab) .+ aire)
    else
        return 0.161 .* V ./ (A .+ aire)
    end
end

# Muestreo y Monte Carlo
function genera(b, N, rng, modo)
    nb = length(b.fc)
    dk = LogNormal(-0.03125, 0.25)
    dV = truncated(Normal(V013, 0.01 * V013), 0.9 * V013, 1.1 * V013)
    if modo == :pareado
        n  = size(b.As, 1)
        Vs = (V013 / V0) .* PARAMS.P[:, findfirst(==("V"), PARAMS.hdr)]
        Ks = hcat((begin
                       c = findfirst(==("k_$m"), PARAMS.hdr)
                       c === nothing ? rand(rng, dk, n) : PARAMS.P[:, c]
                   end for m in MATS)...)
        At = b.As
    elseif modo == :modelo
        # Techo del modelo ajustado: alfa fijo por banda +- dispersión entre geometrías; V y k, las mismas filas del MC de la 016 que el residuo
        if PARAMS !== nothing
            n  = size(PARAMS.P, 1)
            Vs = (V013 / V0) .* PARAMS.P[:, findfirst(==("V"), PARAMS.hdr)]
            Ks = hcat((begin
                           c = findfirst(==("k_$m"), PARAMS.hdr)
                           c === nothing ? rand(rng, dk, n) : PARAMS.P[:, c]
                       end for m in MATS)...)
        else
            n  = N
            Vs = rand(rng, dV, n)
            Ks = rand(rng, dk, n, NM)
        end
        At = hcat((b.sigma[j] > 0 ? rand(rng, truncated(Normal(b.mu[j], b.sigma[j]), 0.0, 1.0), n) :
                               fill(b.mu[j], n) for j in 1:nb)...)
    elseif modo == :muestras
        n  = size(b.As, 1)
        Vs = rand(rng, dV, n)
        Ks = rand(rng, dk, n, NM)
        At = b.As
    else
        n  = N
        Vs = rand(rng, dV, n)
        Ks = rand(rng, dk, n, NM)
        At = hcat((rand(rng, truncated(Normal(b.mu[j], b.sigma[j]), 0.0, 1.0), n) for j in 1:nb)...)
    end
    Ss = SIGMA_S > 0 ? rand(rng, LogNormal(-0.5 * SIGMA_S^2, SIGMA_S), n, NM + 1) : ones(n, NM + 1)
    return Vs, Ks, Ss, At
end

stats(A) = (mu = vec(mean(A, dims = 1)), sd = vec(std(A, dims = 1)),
            q05 = [quantile(A[:, b], 0.05) for b in axes(A, 2)],
            q95 = [quantile(A[:, b], 0.95) for b in axes(A, 2)])
spearman(X, A) = [corspearman(X[j, :], A[:, b]) for j in axes(X, 1), b in axes(A, 2)]

function evalua(b, N; seed = 1, modo = modo_de(b))
    rng = MersenneTwister(seed)
    nb  = length(b.fc)
    Vs, Ks, Ss, At = genera(b, N, rng, modo)
    n = length(Vs)
    T = Matrix{Float64}(undef, n, nb)
    for i in 1:n
        k = NamedTuple{MATS}(Tuple(Ks[i, :]))
        S = merge((techo = S013.techo * Ss[i, NM + 1],),
                  NamedTuple{MATS}(ntuple(j -> S013[MATS[j]] * Ss[i, j], NM)))
        T[i, :] = T_pred(b.fc, Vs[i], S, k, At[i, :], b.AL)
    end
    K1   = NamedTuple{MATS}(ntuple(_ -> 1.0, NM))
    Tnom = T_pred(b.fc, V013, S013, K1, b.nom, b.AL)
    S    = stats(T)
    # Spearman: V, k_*, S_* (y S_techo) y el alpha del techo de la propia banda
    X  = vcat(Vs', Ks', Ss')
    rho  = vcat(spearman(X, T), permutedims([corspearman(At[:, j], T[:, j]) for j in 1:nb]))
    pn = vcat(["V"], ["k_$m" for m in MATS], ["S_$m" for m in MATS], ["S_techo"], ["alpha_techo"])
    z  = (b.Tmed .- S.mu) ./ S.sd
    return (; T, Tnom, S, rho, pn, z, n, modo)
end

# Techo del modelo ajustado
function alfa_modelo_tercios(path)
    D, h = readdlm(path, ',', header = true)
    nombres = String.(strip.(string.(vec(h))))
    cf, ca = findfirst(==("fc_Hz"), nombres), findfirst(==("residuo_modelo"), nombres)
    (cf === nothing || ca === nothing) && error("$path: faltan fc_Hz o residuo_modelo")
    Int.(round.(Float64.(D[:, cf]))) == THIRDS || error("$path: no tiene los 18 tercios 100..5000 Hz")
    return Float64.(D[:, ca])
end

function carga_modelo()
    isempty(FIT_CASO) && return nothing
    ref = joinpath(FIT_DIR, FIT_CASO * "_tercios.csv")
    isfile(ref) || (@warn "No encuentro $ref: se omite la predicción con el modelo ajustado"; return nothing)
    a = alfa_modelo_tercios(ref)
    todos = [joinpath(FIT_DIR, f) for f in readdir(FIT_DIR) if endswith(f, "_tercios.csv")]
    A = hcat((alfa_modelo_tercios(p) for p in todos)...)
    sigma_t = size(A, 2) > 1 ? vec(std(A, dims = 2)) : zeros(NT)
    Ao = vcat((permutedims([mean(A[r, c]) for r in OCT_THIRDS]) for c in axes(A, 2))...)
    sigma_o = size(A, 2) > 1 ? vec(std(Ao, dims = 1)) : zeros(NB)
    return (terc = a, sigma_terc = sigma_t, oct = [mean(a[r]) for r in OCT_THIRDS], sigma_oct = sigma_o, ncasos = size(A, 2))
end

const MOD = carga_modelo()

banda_modelo(b) = b.res == :oct ? merge(b, (nom = MOD.oct, mu = MOD.oct, sigma = MOD.sigma_oct, As = nothing)) :
                                  merge(b, (nom = MOD.terc, mu = MOD.terc, sigma = MOD.sigma_terc, As = nothing))

# Salidas
epsilon(T, Tm) = 100 .* (T .- Tm) ./ Tm

function imprime(etq, b, r)
    println("\n$etq  (modelo $(MODELO), muestreo $(r.modo), n = $(r.n))")
    println("   fc | T_med | ±unc% | T_nom | ε_nom% | T_MC  | desv  |  p05  |  p95  | ε_MC%  |   z   | medido en IC90")
    for j in eachindex(b.fc)
        dentro = r.S.q05[j] <= b.Tmed[j] <= r.S.q95[j] ? "sí" : "no"
        @printf("%5d | %.2f  | %5.2f | %.2f  | %+6.1f | %.3f | %.3f | %.3f | %.3f | %+6.1f | %+5.2f | %s\n",
                b.fc[j], b.Tmed[j], b.unc[j], r.Tnom[j], epsilon(r.Tnom[j], b.Tmed[j]),
                r.S.mu[j], r.S.sd[j], r.S.q05[j], r.S.q95[j], epsilon(r.S.mu[j], b.Tmed[j]), r.z[j], dentro)
    end
end

function exporta(dir, etq, b, r)
    mkpath(dir)
    open(joinpath(dir, "validacion_013_$(lowercase(etq)).csv"), "w") do io
        println(io, "fc_Hz,T_med,unc_pct,T_nominal,err_nominal_pct,T_mc_media,T_mc_desv,T_mc_p05,T_mc_p95,err_mc_pct,err_mc_p05_pct,err_mc_p95_pct,z,medido_en_IC90")
        for j in eachindex(b.fc)
            dentro = r.S.q05[j] <= b.Tmed[j] <= r.S.q95[j] ? 1 : 0
            @printf(io, "%d,%.4f,%.3f,%.4f,%.3f,%.4f,%.4f,%.4f,%.4f,%.3f,%.3f,%.3f,%.3f,%d\n",
                    b.fc[j], b.Tmed[j], b.unc[j], r.Tnom[j], epsilon(r.Tnom[j], b.Tmed[j]),
                    r.S.mu[j], r.S.sd[j], r.S.q05[j], r.S.q95[j], epsilon(r.S.mu[j], b.Tmed[j]),
                    epsilon(r.S.q05[j], b.Tmed[j]), epsilon(r.S.q95[j], b.Tmed[j]), r.z[j], dentro)
        end
    end
    open(joinpath(dir, "spearman_$(lowercase(etq)).csv"), "w") do io
        println(io, "parametro," * join(b.fc, ","))
        for (j, n) in enumerate(r.pn)
            println(io, n, ",", join(round.(r.rho[j, :], digits = 4), ","))
        end
    end
end

function figuras(dir, etq, b, r)
    @eval using CairoMakie
    Base.invokelatest(_figuras, dir, etq, b, r)
end

function _figuras(dir, etq, b, r)
    M   = CairoMakie
    x   = Float64.(b.fc)
    xt  = (b.fc, string.(b.fc))
    rot = startswith(etq, "TERCIOS") ? pi / 3 : 0.0

    # T30 y error relativo
    fig = M.Figure(size = (1250, 480))
    ax1 = M.Axis(fig[1, 1], xlabel = "Frecuencia (Hz)", ylabel = "T30 (s)", xscale = log10,
                 xticks = xt, xticklabelrotation = rot, title = "T30 aula 013: medido vs predicho ($etq)")
    M.band!(ax1, x, r.S.q05, r.S.q95; color = (:steelblue, 0.3), label = "MC 5–95 %")
    M.lines!(ax1, x, r.S.mu; color = :steelblue, linewidth = 2.5, label = "media MC")
    M.scatter!(ax1, x, r.Tnom; color = :crimson, marker = :diamond, markersize = 12, label = "nominal")
    M.errorbars!(ax1, x, b.Tmed, b.Tmed .* b.unc ./ 100; color = :black, whiskerwidth = 8)
    M.scatter!(ax1, x, b.Tmed; color = :black, label = "medido ± MeasUnct")
    M.axislegend(ax1, position = :rt, labelsize = 10)

    ax2 = M.Axis(fig[1, 2], xlabel = "Frecuencia (Hz)", ylabel = "error relativo del T30 (%)",
                 xscale = log10, xticks = xt, xticklabelrotation = rot,
                 title = "ε = (T_pred − T_med)/T_med")
    M.band!(ax2, x, -b.unc, b.unc; color = (:gray, 0.35), label = "± incertidumbre de medida (XL2)")
    M.band!(ax2, x, epsilon(r.S.q05, b.Tmed), epsilon(r.S.q95, b.Tmed); color = (:steelblue, 0.3), label = "MC 5–95 %")
    M.lines!(ax2, x, epsilon(r.S.mu, b.Tmed); color = :steelblue, linewidth = 2.5, label = "media MC")
    M.scatter!(ax2, x, epsilon(r.Tnom, b.Tmed); color = :crimson, marker = :diamond, markersize = 12, label = "nominal")
    M.hlines!(ax2, [0.0]; color = :black, linestyle = :dash)
    M.axislegend(ax2, position = :lt, labelsize = 10)
    M.save(joinpath(dir, "validacion_013_T30_$(lowercase(etq)).png"), fig)

    # z: dónde cae el medido respecto a la distribución del MC
    figz = M.Figure(size = (700, 400))
    axz = M.Axis(figz[1, 1], xlabel = "Frecuencia (Hz)", ylabel = "z = (T_med − media MC)/desv MC",
                 xscale = log10, xticks = xt, xticklabelrotation = rot,
                 title = "Desvío del medido en unidades de σ_MC ($etq)")
    M.hlines!(axz, [-1.645, 1.645]; color = :gray, linestyle = :dot)
    M.hlines!(axz, [0.0]; color = :black, linestyle = :dash)
    M.barplot!(axz, x, r.z; color = [abs(v) > 1.645 ? :crimson : :steelblue for v in r.z],
               width = x .* 0.08)
    M.save(joinpath(dir, "validacion_013_z_$(lowercase(etq)).png"), figz)

    # Spearman
    np = length(r.pn); nb = length(b.fc)
    fig2 = M.Figure(size = (850, 700))
    ax3 = M.Axis(fig2[1, 1], xlabel = "Banda (Hz)", ylabel = "Parámetro",
                 title = "Spearman con T30 predicho 013 ($etq)",
                 xticks = (1:nb, string.(b.fc)), yticks = (1:np, r.pn))
    hm = M.heatmap!(ax3, 1:nb, 1:np, r.rho'; colormap = :balance, colorrange = (-1, 1))
    M.Colorbar(fig2[1, 2], hm)
    M.save(joinpath(dir, "validacion_013_spearman_$(lowercase(etq)).png"), fig2)
end

# Las dos predicciones (residuo de la 016 y modelo ajustado) frente al medido
function figura_comparacion(dir, etq, b, rr, rm)
    @eval using CairoMakie
    Base.invokelatest(_figura_comparacion, dir, etq, b, rr, rm)
end

function _figura_comparacion(dir, etq, b, rr, rm)
    M   = CairoMakie
    x   = Float64.(b.fc)
    xt  = (b.fc, string.(b.fc))
    rot = startswith(etq, "TERCIOS") ? pi / 3 : 0.0
    fig = M.Figure(size = (1250, 640), fontsize = 18)
    ax1 = M.Axis(fig[1, 1], xlabel = "Frecuencia (Hz)", ylabel = "T30 (s)", xscale = log10, xticks = xt,
                 xticklabelrotation = rot)
    M.band!(ax1, x, rr.S.q05, rr.S.q95; color = (:darkorange, 0.25), label = "techo = residuo 016 (MC 5–95 %)")
    M.lines!(ax1, x, rr.S.mu; color = :darkorange, linewidth = 2, linestyle = :dash, label = "techo = residuo 016 (media)")
    M.band!(ax1, x, rm.S.q05, rm.S.q95; color = (:steelblue, 0.3), label = "techo = modelo ajustado (MC 5–95 %)")
    M.lines!(ax1, x, rm.S.mu; color = :steelblue, linewidth = 2.5, label = "techo = modelo ajustado (media)")
    M.errorbars!(ax1, x, b.Tmed, b.Tmed .* b.unc ./ 100; color = :black, whiskerwidth = 8)
    M.scatter!(ax1, x, b.Tmed; color = :black, label = "medido ± incertidumbre XL2")
    ax2 = M.Axis(fig[1, 2], xlabel = "Frecuencia (Hz)", ylabel = "error relativo del T30 (%)", xscale = log10,
                 xticks = xt, xticklabelrotation = rot)
    er, em = epsilon(rr.S.mu, b.Tmed), epsilon(rm.S.mu, b.Tmed)
    M.band!(ax2, x, -b.unc, b.unc; color = (:gray, 0.35), label = "± incertidumbre de medida (XL2)")
    M.lines!(ax2, x, er; color = :darkorange, linewidth = 2, linestyle = :dash, label = "residuo 016")
    M.lines!(ax2, x, em; color = :steelblue, linewidth = 2.5, label = "modelo ajustado")
    M.scatter!(ax2, x, em; color = :steelblue)
    M.hlines!(ax2, [0.0]; color = :black, linestyle = :dash)
    # Límites con todas las curvas y leyendas debajo de cada panel (dentro tapaban los valores de 125-200 Hz)
    lo, hi = extrema(vcat(er, em, -b.unc, b.unc))
    M.ylims!(ax2, lo - 0.06 * (hi - lo), hi + 0.06 * (hi - lo))
    for (j, ax) in ((1, ax1), (2, ax2))
        M.Legend(fig[2, j], ax; orientation = :horizontal, nbanks = 3, framevisible = false,
                 labelsize = 15, tellwidth = false)
    end
    M.save(joinpath(dir, "validacion_013_comparacion_$(lowercase(etq)).png"), fig)
end

function exporta_comparacion(dir, etq, b, rr, rm)
    open(joinpath(dir, "comparacion_residuo_vs_modelo_$(lowercase(etq)).csv"), "w") do io
        println(io, "fc_Hz,T_med,unc_pct,T_residuo016,err_residuo016_pct,z_residuo016,T_modelo,err_modelo_pct,z_modelo,alpha_residuo016,alpha_modelo,alpha_modelo_desv_geom")
        for j in eachindex(b.fc)
            @printf(io, "%d,%.4f,%.3f,%.4f,%.3f,%.3f,%.4f,%.3f,%.3f,%.5f,%.5f,%.5f\n", b.fc[j], b.Tmed[j], b.unc[j],
                    rr.S.mu[j], epsilon(rr.S.mu[j], b.Tmed[j]), rr.z[j], rm.S.mu[j], epsilon(rm.S.mu[j], b.Tmed[j]), rm.z[j],
                    b.mu[j], (b.res == :oct ? MOD.oct : MOD.terc)[j], (b.res == :oct ? MOD.sigma_oct : MOD.sigma_terc)[j])
        end
    end
end

function imprime_comparacion(etq, b, rr, rm)
    println("\n$etq — RESUMEN: error del T30 predicho de la 013 (media MC)")
    println("   fc | T_med | ±unc% | techo = residuo 016   | techo = modelo ajustado | α residuo | α modelo")
    for j in eachindex(b.fc)
        @printf("%5d | %.2f  | %5.2f | %.3f s (%+5.1f %%)    | %.3f s (%+5.1f %%)       |   %.3f   |  %.3f\n",
                b.fc[j], b.Tmed[j], b.unc[j], rr.S.mu[j], epsilon(rr.S.mu[j], b.Tmed[j]),
                rm.S.mu[j], epsilon(rm.S.mu[j], b.Tmed[j]), b.mu[j], (b.res == :oct ? MOD.oct : MOD.terc)[j])
    end
    em(r) = mean(abs.(epsilon(r.S.mu, b.Tmed)))
    @printf("   error medio |ε|: residuo 016 = %.1f %%   modelo ajustado = %.1f %%\n", em(rr), em(rm))
end

# Principal
function main()
    N = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 20_000
    println("Modelo: $MODELO | MODO_TECHO = $MODO_PED | N (solo modo resumen) = $N | SIGMA_S = $SIGMA_S")
    println("MC de la 016: $MC016_DIR")
    MOD === nothing || println("Modelo ajustado: $FIT_CASO  (σ geométrica entre $(MOD.ncasos) casos de $FIT_DIR)")
    println("Ambiente 013: $(TEMP_C_013) ºC | HR = $(HR_013) % | P = $(P_ATM) Pa")
    println("V013 = $(round(V013, digits = 2)) m³ | Superficies 013 (m²): ",
            join(["$k=$(round(v, digits = 2))" for (k, v) in pairs(S013)], ", "))
    MODELO == :fk && @printf("Fitzroy-Kuttruff: paredes eje X = %.2f m², eje Y = %.2f m²\n",
                             S013.paredes * (1 - FY_013), S013.paredes * FY_013)
    hay_fig = Base.find_package("CairoMakie") !== nothing
    for (etq, b) in (("OCTAVAS", banda_oct()), ("TERCIOS", banda_terc()))
        r = evalua(b, N)
        r.modo == :pareado || @warn "$etq: muestreo '$(r.modo)' -> la dispersión del T30 predicho está sobreestimada (falta el pareado con los k)"
        imprime(etq * " (techo = residuo 016)", b, r)
        exporta(OUT_DIR, etq, b, r)
        hay_fig && figuras(OUT_DIR, etq, b, r)
        MOD === nothing && continue
        bm = banda_modelo(b)
        rm = evalua(bm, N; modo = :modelo)
        imprime(etq * " (techo = MODELO AJUSTADO)", bm, rm)
        exporta(OUT_DIR, etq * "_modelo", bm, rm)
        hay_fig && figuras(OUT_DIR, etq * "_MODELO", bm, rm)
        imprime_comparacion(etq, b, r, rm)
        exporta_comparacion(OUT_DIR, etq, b, r, rm)
        hay_fig && figura_comparacion(OUT_DIR, etq, b, r, rm)
    end
    println("\nResultados en $OUT_DIR",
            Base.find_package("CairoMakie") === nothing ? "  (instala CairoMakie para las figuras)" : "")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
