# comparar_residuos_013_016.jl: residuo del techo en el aula 013 frente a la 016 (diferencia de alfa por tercio y octava).
# Repite en la 013 la inversión del MC de la 016 con las mismas muestras de materiales y V, y el T30 de la 013 remuestreado.
# Lee (carpeta del script o variables de entorno): salidas del MC de la 016 (MC016_DIR), T30_posiciones_013_tercios.csv,
# materiales_013.csv y, si se da, el modelo ajustado (FIT_DIR, FIT_CASO). Escribe: mc_results_residuo_013_<fecha>/
# Variables: MODELO (fk, eyring, sabine), SIGMA_S, MAT_INTERP, CSV_* y MUESTRAS_* para cambiar rutas.
# Resultado > 0: la 013 necesita más absorción residual por m^2 de techo que la 016.

using Random, Distributions, Statistics, StatsBase, DelimitedFiles, Printf

const V0   = 354.375          # m^3  aula 016 (volumen con el que se hizo el MC de la 016)
const V013 = 724.5            # m^3 aula 013 (157,5 m^2 de planta)

const TEMP_C_013 = 20.5       # ºC
const HR_013     = 40.0       # %
const P_ATM_013  = 93700.0    # Pa
const T_AIRE_013 = 273.15 + TEMP_C_013      # K

# Superficies de la 013 (m^2); nothing = columna S_013_m2 de materiales_013.csv. Mismos valores que validacion_013_techo.jl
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

# Fitzroy-Kuttruff: superficie del material "paredes" en el eje Y (el resto, eje X)
const S_PAREDES_Y_013 = 2 * 4.5 * 10.5   # 94,5 m^2
const S_PAREDES_Y_016 = 164.37 - 94.5    # 69,87 m^2 (el MC de la 016 usa S_paredes_X = 94,5)

# Incertidumbre relativa (lognormal) de cada superficie de la 013. 0 = sin incertidumbre
const SIGMA_S = parse(Float64, get(ENV, "SIGMA_S", "0.03"))

# Condiciones y geometría de la 016: solo para el autotest de la inversión
const T_AIRE_016 = 294.65     # K (21.5 ºC)
const HR_016     = 50.0
const P_ATM_016  = 93700.0
const S016 = (techo = 64.86, suelo = 15.95, paredes = 164.37, ventanas = 13.5, puerta = 4.98,
              sillas = 48.6, tarima = 20.7, perfiles = 6.45, luminaria = 8.64)
const T30_NOM016 = [1.43, 1.50, 1.66, 1.50, 1.31, 1.18, 1.10, 0.97, 0.98, 1.07,
                    1.18, 1.21, 1.24, 1.26, 1.20, 1.16, 1.13, 1.11]      # 100-5000 Hz

const T0  = 293.15            # constantes de la ISO 9613-1 (no tocar)
const p0  = 101325.0
const T01 = 273.16

# Bandas y rutas
const BANDS  = [125, 250, 500, 1000, 2000, 4000]
const NB     = length(BANDS)
const THIRDS = [100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000,
                1250, 1600, 2000, 2500, 3150, 4000, 5000]
const NT     = length(THIRDS)
const ICT        = [2 + 3 * (k - 1) for k in 1:NB]
const OCT_THIRDS = [(i - 1):(i + 1) for i in ICT]        # los 3 tercios de cada octava
@assert THIRDS[ICT] == BANDS
a_oct(A) = hcat([vec(mean(A[:, r], dims = 2)) for r in OCT_THIRDS]...)   # N x 18 -> N x 6

const MODELO     = Symbol(get(ENV, "MODELO", "fk"))
MODELO in (:fk, :eyring, :sabine) || error("MODELO debe ser fk, eyring o sabine")
const MAT_INTERP = Symbol(get(ENV, "MAT_INTERP", "loglin"))
const APP_DIR    = normpath(joinpath(@__DIR__, "..", "..", ".."))
const MC016_DIR  = get(ENV, "MC016_DIR", joinpath(APP_DIR, "Resultados", "MonteCarloTecho",
                                                  "MonteCarloTecho_2026-11-16_20-29-07"))
mc016(n) = joinpath(MC016_DIR, "mc_residuo_016_" * n)
const CSV_POS013     = get(ENV, "CSV_POS013",     joinpath(@__DIR__, "T30_posiciones_013_tercios.csv"))
const CSV_MAT        = get(ENV, "CSV_MAT",        joinpath(@__DIR__, "materiales_013.csv"))
const CSV_RES_TERC   = get(ENV, "CSV_RES_TERC",   mc016("residuo_techo_tercios.csv"))
const CSV_RES_OCT    = get(ENV, "CSV_RES_OCT",    mc016("residuo_techo_resumen.csv"))
const MUESTRAS_TERC  = get(ENV, "MUESTRAS_TERC",  mc016("muestras_alpha_techo_tercios.csv"))
const MUESTRAS_OCT   = get(ENV, "MUESTRAS_OCT",   mc016("muestras_alpha_techo_oct.csv"))
const CSV_PARAMS     = get(ENV, "CSV_PARAMS",     mc016("muestras_parametros.csv"))
const FIT_DIR  = get(ENV, "FIT_DIR", joinpath(APP_DIR, "Resultados", "Optimizador", "ajustes", "fit_results_geometria"))
const FIT_CASO = get(ENV, "FIT_CASO", "ge_da_0_86_d2_0_5_fv_0_15_f2_0_5_p_1_0")
const OUT_DIR = joinpath(@__DIR__, "mc_results_residuo_013_" * String(MODELO))   # la carpeta antigua no se toca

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

# 4mV es lineal en V: se calcula por m^3 y se multiplica por V de cada muestra
const AIRE013_V = termino_aire(1.0, T_AIRE_013, HR_013, P_ATM_013; fs = THIRDS)
const AIRE016_V = termino_aire(1.0, T_AIRE_016, HR_016, P_ATM_016; fs = THIRDS)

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
    mats = Tuple(nombres)
    S013 = merge((techo = S[:techo],), NamedTuple{mats}(Tuple(S[m] for m in mats)))
    AL3  = NamedTuple{mats}(Tuple(mat3(AL[m]) for m in mats))
    return mats, S013, AL3
end

const MATS, S013, AL3 = carga_materiales(CSV_MAT)
const NM = length(MATS)
const K1 = NamedTuple{MATS}(ntuple(_ -> 1.0, NM))

# Modelo inverso
# Fitzroy-Kuttruff, igual que el MC de la 016 (mc_residuo_016.jl, aire contado una vez)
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

# alfa del techo que hace T_FK = T30 en cada tercio (bisección en (-0,2, 0,95), como el MC; NaN si no hay raíz)
function residuo_fk(T30, V, S, k, AL, aire, fy)
    out = fill(NaN, length(T30))
    for i in eachindex(T30)
        isnan(T30[i]) && continue
        Sw = Float64[]; alpha_w = Float64[]; Sc = Float64[]; alpha_c = Float64[]
        for m in MATS
            a = min(AL[m][i] * k[m], 1.0)
            if m == :paredes
                append!(Sw, (S[m] * (1 - fy), S[m] * fy)); append!(alpha_w, (a, a))
            elseif m in GRUPO_PAREDES
                push!(Sw, S[m]); push!(alpha_w, a)
            else
                push!(Sc, S[m]); push!(alpha_c, a)
            end
        end
        h(x) = T_fk(V, Sw, alpha_w, vcat(S.techo, Sc), vcat(x, alpha_c), aire[i]) - T30[i]
        lo, hi = -0.2, 0.95
        flo, fhi = h(lo), h(hi)
        flo * fhi > 0 && continue
        for _ in 1:40
            mid = (lo + hi) / 2
            fm = h(mid)
            if flo * fm <= 0
                hi = mid
            else
                lo = mid; flo = fm
            end
        end
        out[i] = (lo + hi) / 2
    end
    return out
end

# Misma fórmula que el MC de la 016; fy = fracción de "paredes" en el eje Y (solo Fitzroy-Kuttruff)
function residuo_inv(T30, V, S, k, AL, aireV; modelo = MODELO, fy = S_PAREDES_Y_013 / SUPERFICIES_013.paredes)
    aire = V .* aireV                                    # 4mV (m^2)
    modelo == :fk && return residuo_fk(T30, V, S, k, AL, aire, fy)
    cl(a) = min.(a, 1.0)
    Ao = zeros(length(T30))
    for m in MATS
        Ao .+= S[m] .* cl(AL[m] .* k[m])
    end
    if modelo == :eyring
        Stot = sum(S)
        X    = 0.161 .* V ./ T30 .- aire
        amed = 1 .- exp.(-X ./ Stot)
        return (Stot .* amed .- Ao) ./ S.techo
    else
        return (0.161 .* V ./ T30 .- aire .- Ao) ./ S.techo
    end
end

# Carga de datos
function carga_pos013(path)
    isfile(path) || error("No encuentro $path")
    D, h = readdlm(path, ',', header = true)
    fcs = [Int(round(parse(Float64, strip(string(x))))) for x in vec(h)]
    fcs == THIRDS || error("La cabecera de $path debe ser $(join(THIRDS, ','))")
    P  = [x isa Number ? Float64(x) : NaN for x in D]       # NaN = sin T30 en esa posición
    Pz = replace(P, NaN => 0.0)
    M  = .!isnan.(P)
    n  = vec(sum(M, dims = 1))
    any(n .== 0) && error("$path: hay una banda sin ninguna posición válida")
    return Pz, M, vec(sum(Pz, dims = 1)) ./ n, n
end

# nominal del MC de la 016 (columna nominal_eyring o nominal_sabine según MODELO)
function carga_nominal(path)
    isfile(path) || error("No encuentro $path")
    D, h = readdlm(path, ',', header = true)
    nombres = String.(strip.(string.(vec(h))))
    cn = "nominal_" * String(MODELO)
    ci = findfirst(==(cn), nombres); cf = findfirst(==("fc_Hz"), nombres)
    ci === nothing && (ci = findfirst(==("nominal"), nombres))     # CSV nuevos: una sola fórmula
    (ci === nothing || cf === nothing) && error("$path: faltan las columnas fc_Hz y $cn (o nominal)")
    cfm = findfirst(==("formula"), nombres)
    if cfm !== nothing
        fml = strip(string(D[1, cfm])); esperada = MODELO == :fk ? "fitzroy_kuttruff" : String(MODELO)
        fml == esperada || @warn "$path está hecho con $fml y este script invierte con $esperada"
    end
    return Int.(round.(Float64.(D[:, cf]))), Float64.(D[:, ci])
end

function carga_muestras()
    for f in (MUESTRAS_TERC, CSV_PARAMS)
        isfile(f) || error("No encuentro $f")
    end
    A16 = Float64.(readdlm(MUESTRAS_TERC, ','))
    size(A16, 2) == NT || error("$MUESTRAS_TERC debe tener $NT columnas (100..5000 Hz); tiene $(size(A16, 2))")
    P, h = readdlm(CSV_PARAMS, ',', header = true)
    PAR = (P = Float64.(P), hdr = String.(vec(h)))
    size(PAR.P, 1) == size(A16, 1) ||
        error("$CSV_PARAMS tiene $(size(PAR.P, 1)) filas y las muestras de alpha $(size(A16, 1)): no están emparejadas")
    if isfile(MUESTRAS_OCT)
        Ao = Float64.(readdlm(MUESTRAS_OCT, ','))
        size(Ao) == (size(A16, 1), NB) || @warn "$MUESTRAS_OCT no tiene el tamaño esperado ($(size(A16, 1)) x $NB)"
        d = size(Ao) == (size(A16, 1), NB) ? maximum(abs.(Ao .- a_oct(A16))) : NaN
        d > 1e-6 && @warn "Las octavas de $MUESTRAS_OCT no son la media de sus 3 tercios (dif máx $d)"
    end
    return A16, PAR
end

# Remuestreo de posiciones con reemplazo (mismas filas en todas las bandas); se repite si alguna banda queda sin datos
function boot_T30(rng, Pz, M)
    n = size(Pz, 1)
    while true
        idx = rand(rng, 1:n, n)
        c = vec(sum(M[idx, :], dims = 1))
        all(c .> 0) && return vec(sum(Pz[idx, :], dims = 1)) ./ c
    end
end

function columna_k(rng, PAR, m, N)
    c = findfirst(==("k_$m"), PAR.hdr)
    return c === nothing ? rand(rng, LogNormal(-0.03125, 0.25), N) : PAR.P[:, c]
end

# Autotest
function autotest()
    if !all(m -> hasproperty(S016, m), MATS)
        println("Autotest omitido: hay materiales en el CSV que no están en S016.")
        return
    end
    a = residuo_inv(T30_NOM016, V0, S016, K1, AL3, AIRE016_V; fy = S_PAREDES_Y_016 / S016.paredes)
    fcs, ref = carga_nominal(CSV_RES_TERC)
    fcs == THIRDS || (println("Autotest omitido: $CSV_RES_TERC no tiene los 18 tercios."); return)
    d = maximum(abs.(a .- ref))
    @printf("Autotest (inversión con datos de la 016 vs nominal del CSV): dif máx = %.4f  %s\n", d,
            d < 0.01 ? "(OK)" : "(REVISAR materiales/superficies/ambiente de la 016)")
end

# Monte Carlo
stats(A) = (mu = vec(mean(A, dims = 1)), sd = vec(std(A, dims = 1)),
            q05 = [quantile(A[:, b], 0.05) for b in axes(A, 2)],
            q95 = [quantile(A[:, b], 0.95) for b in axes(A, 2)])
spearman(X, A) = [corspearman(X[j, :], A[:, b]) for j in axes(X, 1), b in axes(A, 2)]

function run_mc(A16, PAR, Pz, M; seed = 1)
    rng = MersenneTwister(seed)
    N   = size(A16, 1)
    Vs  = (V013 / V0) .* PAR.P[:, findfirst(==("V"), PAR.hdr)]
    Ks  = hcat([columna_k(rng, PAR, m, N) for m in MATS]...)
    Ss  = SIGMA_S > 0 ? rand(rng, LogNormal(-0.5 * SIGMA_S^2, SIGMA_S), N, NM + 1) : ones(N, NM + 1)
    A13 = Matrix{Float64}(undef, N, NT)
    T13 = Matrix{Float64}(undef, N, NT)
    for i in 1:N
        t30 = boot_T30(rng, Pz, M)
        k   = NamedTuple{MATS}(Tuple(Ks[i, :]))
        S   = merge((techo = S013.techo * Ss[i, NM + 1],),
                    NamedTuple{MATS}(ntuple(j -> S013[MATS[j]] * Ss[i, j], NM)))
        T13[i, :] = t30
        A13[i, :] = residuo_inv(t30, Vs[i], S, k, AL3, AIRE013_V)
    end
    return (; Vs, Ks, Ss, A13, T13)
end

function resultados(fc, A16, A13, T13b, nom16, nom13, Tmed, X)
    D   = A13 .- A16
    S16 = stats(A16); S13 = stats(A13); SD = stats(D)
    rho = vcat(spearman(X, D),
             permutedims([corspearman(T13b[:, j], D[:, j]) for j in axes(D, 2)]),
             permutedims([corspearman(A16[:, j], D[:, j]) for j in axes(D, 2)]))
    pgt = [mean(D[:, j] .> 0) for j in axes(D, 2)]
    ic0 = [SD.q05[j] <= 0 <= SD.q95[j] for j in axes(D, 2)]
    return (; fc, A16, A13, D, S16, S13, SD, rho, pgt, ic0, nom16, nom13, Delta_nom = nom13 .- nom16, Tmed)
end
# alfa del modelo ajustado: caso FIT_CASO +- desviación entre los casos de FIT_DIR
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
    isfile(ref) || (@warn "No encuentro $ref: se omite la curva del modelo ajustado"; return nothing)
    a = alfa_modelo_tercios(ref)
    A = hcat((alfa_modelo_tercios(joinpath(FIT_DIR, f)) for f in readdir(FIT_DIR) if endswith(f, "_tercios.csv"))...)
    sigma_t = size(A, 2) > 1 ? vec(std(A, dims = 2)) : zeros(NT)
    Ao = vcat((permutedims([mean(A[r, c]) for r in OCT_THIRDS]) for c in axes(A, 2))...)
    sigma_o = size(A, 2) > 1 ? vec(std(Ao, dims = 1)) : zeros(NB)
    return (terc = a, sigma_terc = sigma_t, oct = [mean(a[r]) for r in OCT_THIRDS], sigma_oct = sigma_o, ncasos = size(A, 2))
end
const MOD = carga_modelo()
modelo_de(fc) = MOD === nothing ? (fill(NaN, length(fc)), fill(NaN, length(fc))) :
                length(fc) == NB ? (MOD.oct, MOD.sigma_oct) : (MOD.terc, MOD.sigma_terc)

const PN = vcat(["V"], ["k_$m" for m in MATS], ["S_$m" for m in MATS], ["S_techo"], ["T30_013"], ["alpha_techo_016"])

# Salidas
function imprime(etq, r)
    println("\n$etq  (modelo $(MODELO), n = $(size(r.D, 1)))")
    am, sigma_m = modelo_de(r.fc)
    println("   fc | T30_013 | α016_nom | α016_MC | α013_nom | α013_MC | Δα_nom |  Δα_MC |  desv  |  p05   |  p95   | P(Δ>0) | 0 en IC90 | α modelo | modelo en IC90 016 / 013")
    for j in eachindex(r.fc)
        en16 = r.S16.q05[j] <= am[j] <= r.S16.q95[j] ? "sí" : "NO"
        en13 = r.S13.q05[j] <= am[j] <= r.S13.q95[j] ? "sí" : "NO"
        @printf("%5d |  %.2f   |  %.3f   |  %.3f  |  %.3f   |  %.3f  | %+.3f | %+.3f | %.3f | %+.3f | %+.3f |  %.2f  |    %s     | %.3f±%.3f | %s / %s\n",
                r.fc[j], r.Tmed[j], r.nom16[j], r.S16.mu[j], r.nom13[j], r.S13.mu[j], r.Delta_nom[j],
                r.SD.mu[j], r.SD.sd[j], r.SD.q05[j], r.SD.q95[j], r.pgt[j], r.ic0[j] ? "sí" : "NO",
                am[j], sigma_m[j], en16, en13)
    end
end

function exporta(dir, etq, r)
    mkpath(dir)
    open(joinpath(dir, "comparacion_residuo_$(lowercase(etq)).csv"), "w") do io
        am, sigma_m = modelo_de(r.fc)
        println(io, "fc_Hz,T30_013,a016_nominal,a016_media,a016_desv,a013_nominal,a013_media,a013_desv,a013_p05,a013_p95,delta_nominal,delta_media,delta_desv,delta_p05,delta_p95,P_delta_pos,cero_en_IC90,a_modelo,a_modelo_desv_geom,modelo_en_IC90_016,modelo_en_IC90_013")
        for j in eachindex(r.fc)
            @printf(io, "%d,%.4f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.4f,%d,%.5f,%.5f,%d,%d\n",
                    r.fc[j], r.Tmed[j], r.nom16[j], r.S16.mu[j], r.S16.sd[j], r.nom13[j], r.S13.mu[j], r.S13.sd[j],
                    r.S13.q05[j], r.S13.q95[j], r.Delta_nom[j], r.SD.mu[j], r.SD.sd[j], r.SD.q05[j], r.SD.q95[j],
                    r.pgt[j], r.ic0[j] ? 1 : 0, am[j], sigma_m[j],
                    r.S16.q05[j] <= am[j] <= r.S16.q95[j] ? 1 : 0, r.S13.q05[j] <= am[j] <= r.S13.q95[j] ? 1 : 0)
        end
    end
    open(joinpath(dir, "spearman_delta_$(lowercase(etq)).csv"), "w") do io
        println(io, "parametro," * join(r.fc, ","))
        for (j, n) in enumerate(PN)
            println(io, n, ",", join(round.(r.rho[j, :], digits = 4), ","))
        end
    end
end

function figuras(dir, etq, r)
    @eval using CairoMakie
    Base.invokelatest(_figuras, dir, etq, r)
end

function _figuras(dir, etq, r)
    M   = CairoMakie
    x   = Float64.(r.fc)
    xt  = (r.fc, string.(r.fc))
    rot = startswith(etq, "TERCIOS") ? pi / 3 : 0.0

    # alfa del techo (016 y 013) y su diferencia
    fig = M.Figure(size = (1250, 480))
    ax1 = M.Axis(fig[1, 1], xlabel = "Frecuencia (Hz)", ylabel = "α del techo (residuo)", xscale = log10,
                 xticks = xt, xticklabelrotation = rot, title = "Residuo del techo: 016 vs 013 ($etq)")
    M.band!(ax1, x, r.S16.q05, r.S16.q95; color = (:steelblue, 0.3), label = "016  MC 5–95 %")
    M.lines!(ax1, x, r.S16.mu; color = :steelblue, linewidth = 2.5, label = "016  media")
    M.band!(ax1, x, r.S13.q05, r.S13.q95; color = (:darkorange, 0.3), label = "013  MC 5–95 %")
    M.lines!(ax1, x, r.S13.mu; color = :darkorange, linewidth = 2.5, label = "013  media")
    M.scatter!(ax1, x, r.nom16; color = :steelblue, marker = :diamond, markersize = 11, label = "016  nominal")
    M.scatter!(ax1, x, r.nom13; color = :darkorange, marker = :diamond, markersize = 11, label = "013  nominal")
    am, sigma_m = modelo_de(r.fc)
    if all(isfinite, am)
        M.band!(ax1, x, am .- sigma_m, am .+ sigma_m; color = (:black, 0.15), label = "modelo ajustado ± geometría")
        M.lines!(ax1, x, am; color = :black, linewidth = 2.5, label = "modelo ajustado")
    end
    M.axislegend(ax1, position = :rt, labelsize = 9, nbanks = 2)

    ax2 = M.Axis(fig[1, 2], xlabel = "Frecuencia (Hz)", ylabel = "Δα = α013 − α016", xscale = log10,
                 xticks = xt, xticklabelrotation = rot, title = "Diferencia de residuo ($etq)")
    M.band!(ax2, x, r.SD.q05, r.SD.q95; color = (:steelblue, 0.3), label = "MC 5–95 %")
    M.lines!(ax2, x, r.SD.mu; color = :steelblue, linewidth = 2.5, label = "media MC")
    M.scatter!(ax2, x, r.Delta_nom; color = :crimson, marker = :diamond, markersize = 12, label = "nominal")
    M.hlines!(ax2, [0.0]; color = :black, linestyle = :dash)
    M.axislegend(ax2, position = :lt, labelsize = 10)
    M.save(joinpath(dir, "residuo_013_vs_016_$(lowercase(etq)).png"), fig)

    # Spearman de la diferencia
    np = length(PN); nb = length(r.fc)
    fig2 = M.Figure(size = (850, 700))
    ax3 = M.Axis(fig2[1, 1], xlabel = "Banda (Hz)", ylabel = "Parámetro",
                 title = "Spearman con Δα ($etq)",
                 xticks = (1:nb, string.(r.fc)), yticks = (1:np, PN))
    hm = M.heatmap!(ax3, 1:nb, 1:np, r.rho'; colormap = :balance, colorrange = (-1, 1))
    M.Colorbar(fig2[1, 2], hm)
    M.save(joinpath(dir, "spearman_delta_$(lowercase(etq)).png"), fig2)

    # Histogramas de la diferencia por octava
    if etq == "OCTAVAS"
        figh = M.Figure(size = (1200, 650))
        for j in eachindex(r.fc)
            ax = M.Axis(figh[div(j - 1, 3) + 1, mod(j - 1, 3) + 1], xlabel = "Δα = α013 − α016",
                        ylabel = "densidad", title = "$(r.fc[j]) Hz")
            M.hist!(ax, r.D[:, j]; bins = 60, normalization = :pdf, color = (:steelblue, 0.6))
            M.vlines!(ax, [0.0]; color = :black, linestyle = :dash)
            M.vlines!(ax, [r.Delta_nom[j]]; color = :crimson, linewidth = 2)
        end
        M.save(joinpath(dir, "delta_histogramas_octavas.png"), figh)
    end
end

# Principal
function main()
    println("Modelo: $MODELO | SIGMA_S = $SIGMA_S | Ambiente 013: $(TEMP_C_013) ºC, HR = $(HR_013) %, P = $(P_ATM_013) Pa")
    println("MC de la 016: $MC016_DIR")
    MOD === nothing || println("Modelo ajustado: $FIT_CASO  (σ geométrica entre $(MOD.ncasos) casos)")
    println("V013 = $(round(V013, digits = 2)) m³ | Superficies 013 (m²): ",
            join(["$k=$(round(v, digits = 2))" for (k, v) in pairs(S013)], ", "))
    autotest()

    A16, PAR = carga_muestras()
    Pz, M, T30nom, npos = carga_pos013(CSV_POS013)
    println("Posiciones 013: $(size(Pz, 1)) | válidas por tercio: ",
            join(["$f=$n" for (f, n) in zip(THIRDS, npos)], " "))
    any(npos .< 10) && println("AVISO: tercios con pocas posiciones válidas (T30 poco fiable): ",
                              join([string(f) for (f, n) in zip(THIRDS, npos) if n < 10], ", "), " Hz")

    mc = run_mc(A16, PAR, Pz, M)
    # Fitzroy-Kuttruff puede no tener solución en (-0,2, 0,95): se descartan esas muestras, como en el MC de la 016
    ok = [!any(isnan, mc.A13[i, :]) for i in axes(mc.A13, 1)]
    if !all(ok)
        nb = vec(sum(isnan.(mc.A13), dims = 1))
        @warn "$(count(!, ok)) de $(length(ok)) muestras sin solución en la 013 (descartadas). Por tercio: " *
              join(["$f=$n" for (f, n) in zip(THIRDS, nb) if n > 0], " ")
        A16 = A16[ok, :]
        mc  = (Vs = mc.Vs[ok], Ks = mc.Ks[ok, :], Ss = mc.Ss[ok, :], A13 = mc.A13[ok, :], T13 = mc.T13[ok, :])
    end

    # nominales
    fT, nom16t = carga_nominal(CSV_RES_TERC); fT == THIRDS || error("$CSV_RES_TERC debe tener los 18 tercios")
    fO, nom16o = carga_nominal(CSV_RES_OCT);  fO == BANDS  || error("$CSV_RES_OCT debe tener las 6 octavas")
    nom13t = residuo_inv(T30nom, V013, S013, K1, AL3, AIRE013_V)
    nom13o = [mean(nom13t[r]) for r in OCT_THIRDS]
    Tmed_o = [mean(T30nom[r]) for r in OCT_THIRDS]

    X = vcat(mc.Vs', mc.Ks', mc.Ss')
    r_oct  = resultados(BANDS,  a_oct(A16), a_oct(mc.A13), a_oct(mc.T13), nom16o, nom13o, Tmed_o, X)
    r_terc = resultados(THIRDS, A16,        mc.A13,        mc.T13,        nom16t, nom13t, T30nom, X)

    for (etq, r) in (("OCTAVAS", r_oct), ("TERCIOS", r_terc))
        imprime(etq, r)
        exporta(OUT_DIR, etq, r)
        Base.find_package("CairoMakie") !== nothing && figuras(OUT_DIR, etq, r)
    end
    println("\nΔα > 0: la 013 necesita más absorción residual por m² de techo que la 016 para reproducir su T30 medido.")
    println("Resultados en $OUT_DIR",
            Base.find_package("CairoMakie") === nothing ? "  (instala CairoMakie para las figuras)" : "")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
