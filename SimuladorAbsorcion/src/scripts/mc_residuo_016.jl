# mc_residuo_016.jl: Monte Carlo del residuo de absorción del techo del aula 016 por tercios (100-5000 Hz) y octavas.
# Fórmula elegible con "formula": eyring, sabine o fitzroy_kuttruff.
# Lee: el JSON de parámetros de la GUI, el aula y el CSV de T30 (datos_dir). Escribe: Resultados/MonteCarloTecho/<carpeta>/
# Lo que lee el optimizador es <nombre>_residuo_techo_resumen.csv.

using JSON3, Distributions, QuasiMonteCarlo, Statistics, StatsBase, Random
using DelimitedFiles, Printf

isempty(ARGS) && error("Uso: julia -t auto mc_residuo_016.jl <ruta_params.json>")
const D = JSON3.read(read(ARGS[1], String))
num(k)   = Float64(D[k])
vecf(k)  = Float64.(collect(D[k]))
const SALIDA = String(D[:salida])
const NOMBRE = String(D[:nombre])

# Bandas (fijas: la estructura octava/tercios depende de ellas)
const BANDS  = [125, 250, 500, 1000, 2000, 4000]
const NB     = length(BANDS)
const THIRDS = [100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000,
                1250, 1600, 2000, 2500, 3150, 4000, 5000]
const NT     = length(THIRDS)
const ICT        = [2 + 3 * (k - 1) for k in 1:NB]
const OCT_THIRDS = [(i - 1):(i + 1) for i in ICT]
@assert THIRDS[ICT] == BANDS

a_oct(a) = [mean(a[r]) for r in OCT_THIRDS]

# Fórmula elegida (desde la GUI)
const FORMULAS = Dict("eyring" => :eyring, "sabine" => :sabine,
                      "fitzroy_kuttruff" => :fk)
const NOMBRES_FORMULA = Dict(:eyring => "Eyring", :sabine => "Sabine",
                             :fk => "Fitzroy-Kuttruff")
const FORMULA_STR = String(get(D, :formula, "eyring"))
haskey(FORMULAS, FORMULA_STR) ||
    error("formula debe ser eyring, sabine o fitzroy_kuttruff (recibido: $FORMULA_STR)")
const METODO = FORMULAS[FORMULA_STR]
const NOM_METODO = NOMBRES_FORMULA[METODO]

# true: 4m'V dentro de rho media y sumado otra vez en alfa (como en la fuente de Strutt/Arup); false: el aire cuenta una vez
const FK_AIRE_DOBLE = false

# Aire
const T_AIRE = num(:T)
const T0     = num(:T0)
const p0     = num(:p0)
const P_ATM  = num(:P)
const HR     = num(:hr)
const T01    = num(:T01)

# Aula: lista de superficies (formato nuevo "aula") o las 8 claves fijas de antes
include(joinpath(@__DIR__, "materiales_comun.jl"))
const AULA = haskey(D, :aula) ? leer_aula(D[:aula]) : aula_antigua_016(D, Float64.(BANDS))
const V0 = AULA.V

# Tabla antigua 20x6 (solo si falta el CSV de 18 tercios)
const T30_POS6 = [
    1.05 1.34 0.94 1.23 1.14 1.10;
    1.53 1.32 1.40 1.09 1.18 1.09;
    2.14 1.16 1.00 1.08 1.20 1.08;
    1.56 1.43 0.91 1.10 1.25 1.11;
    1.24 1.23 0.93 1.27 1.21 1.17;
    1.30 1.45 0.97 1.18 1.21 1.10;
    1.40 1.27 0.90 1.15 1.32 1.16;
    1.41 1.40 0.93 1.15 1.27 1.17;
    1.32 1.25 0.98 1.21 1.28 1.12;
    1.42 1.41 1.06 1.26 1.19 1.14;
    1.42 1.32 0.93 1.12 1.28 1.10;
    1.62 1.25 0.95 1.08 1.19 1.10;
    1.46 1.38 0.95 1.19 1.31 1.15;
    1.50 1.20 0.96 1.10 1.30 1.18;
    1.50 1.32 0.91 1.18 1.29 1.19;
    1.62 1.36 0.90 1.23 1.33 1.14;
    1.97 1.30 0.96 1.24 1.22 1.17;
    1.65 1.27 0.78 1.15 1.36 1.18;
    1.35 1.36 0.93 1.37 1.35 1.08;
    1.63 1.29 1.08 1.18 1.32 1.12;
]
const T30_MEDIO6  = vec(mean(T30_POS6, dims = 1))
const T30_MEDIO18 = vecf(:t30_medio18)          # media de T30 en 100...5000 Hz

# CSV 20x18: carpeta de datos + nombre, ambos desde la GUI
const T30_CSV = joinpath(String(D[:datos_dir]), String(D[:t30_csv]))

function carga_t30_posiciones()
    if isfile(T30_CSV)
        M = readdlm(T30_CSV, ',')
        any(x -> x isa AbstractString, M[1, :]) && (M = M[2:end, :])
        P = Float64.(M)
        size(P, 2) == NT || error("$T30_CSV debe tener $NT columnas (100..5000 Hz); tiene $(size(P, 2))")
        return P
    end
    @warn "No existe $T30_CSV: se usa la media de 18 tercios y la dispersión se EMULA con la " *
          "tabla antigua 20x6. Los IC son aproximados."
    return nothing
end
const T30_POS18 = carga_t30_posiciones()
const HAY_POS18 = T30_POS18 !== nothing
const T30_NOM   = HAY_POS18 ? vec(mean(T30_POS18, dims = 1)) : T30_MEDIO18

# Superficies (m^2): el techo es la incógnita; el resto, en el orden del aula
const SUP     = no_techo(AULA)
const NS      = length(SUP)
const S_TECHO = techo_de(AULA).S
const S_TOTAL = suma_izq(s.S for s in AULA.sups)

# Reparto de paredes entre plano X e Y (solo lo usa Fitzroy-Kuttruff): para el informe se
# muestra el de la primera pared que lo tenga
const PARED_XY = something(findfirst(s -> s.grupo_fk == :pared && !isnan(s.S_x), SUP), 0)
const S_PAR_X  = PARED_XY == 0 ? NaN : SUP[PARED_XY].S_x
const S_PAR_Y  = PARED_XY == 0 ? NaN : SUP[PARED_XY].S - S_PAR_X

# Coeficientes de absorción por octava (125-4000 Hz), uno por superficie
const ALPHA_OCT = [alpha_en(s, Float64.(BANDS)) for s in SUP]

# Interpolación octava -> tercios (:loglin | :escalon)
const MAT_INTERP = Symbol(D[:mat_interp])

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

const AL3 = [mat3(a) for a in ALPHA_OCT]            # alfa por tercio, uno por superficie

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

function termino_aire(V, T, hr, P; fs = THIRDS)      # 4mV por tercio (m^2)
    h   = hr * (Psat(T) / p0) / (P / p0)
    frO = FRO(h, P)
    frN = FRN(h, P, T)
    return [4 * (absorcion_aire(Float64(f), frO, frN, T, P) / 4.343) * V for f in fs]
end

# Fitzroy-Kuttruff
clamp1(a) = min(a, 1.0)

# Sw, alpha_w: paredes (X, Y, ventanas, puerta); Sc, alpha_c: superficies horizontales (techo, suelo...)
function T_fk(V, Sw, alpha_w, Sc, alpha_c, m4V)
    Swt = sum(Sw); Sct = sum(Sc); S = Swt + Sct
    Aw  = sum(Sw .* alpha_w); Ac = sum(Sc .* alpha_c)
    rho   = 1 - (Aw + Ac + m4V) / S
    rho >= 1 && return Inf                           # absorción total <= 0
    rho <= 1e-12 && return 0.0                       # absorción total: T -> 0
    rho_w  = 1 - Aw / Swt
    rho_c  = 1 - Ac / Sct
    Delta_w  = sum((1 .- alpha_w) .* ((1 .- alpha_w) .- rho_w) .* Sw .^ 2) / (rho_w * Swt)^2
    Delta_c  = sum((1 .- alpha_c) .* ((1 .- alpha_c) .- rho_c) .* Sc .^ 2) / (rho_c * Sct)^2
    L   = -log(rho)
    Awc = S^2 * (L + Delta_w) * (L + Delta_c) / (S * L + Swt * Delta_c + Sct * Delta_w)
    alpha_h  = (Awc + (FK_AIRE_DOBLE ? m4V : 0.0)) / S
    return 0.161 * V / (S * alpha_h)
end

# Grupos de Fitzroy-Kuttruff: paredes (con S_x se parten en planos X e Y) y horizontales (techo primero y luego el orden del aula)
const FK_W = [(j, S) for (j, s) in enumerate(SUP) if s.grupo_fk == :pared
                     for S in (isnan(s.S_x) ? (s.S,) : (s.S_x, s.S - s.S_x))]
const FK_C = [j for (j, s) in enumerate(SUP) if s.grupo_fk != :pared]
(isempty(FK_W) && METODO == :fk) &&
    error("Fitzroy-Kuttruff necesita al menos una superficie del grupo «pared»")

# absorción del techo (por tercio) que hace T_FK = T30
function alfa_techo_fk(V, T30, aire, k)
    out = fill(NaN, NT)
    Sw = Tuple(S for (_, S) in FK_W)
    Sc = (S_TECHO, (SUP[j].S for j in FK_C)...)
    for i in 1:NT
        isnan(T30[i]) && continue
        alpha_s = [clamp1(AL3[j][i] * k[j]) for j in 1:NS]
        alpha_w = Tuple(alpha_s[j] for (j, _) in FK_W)
        alpha_resto = Tuple(alpha_s[j] for j in FK_C)
        m4V = aire[i]
        h(x) = T_fk(V, Sw, alpha_w, Sc, (x, alpha_resto...), m4V) - T30[i]
        lo, hi = -0.2, 0.95
        flo, fhi = h(lo), h(hi)
        flo * fhi > 0 && continue                  # sin solución en (-0.2, 0.95): NaN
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

# Residuo del techo (por tercio)
const K_NOMINAL = ones(NS)                           # factor de cada superficie

function residuo(; V = V0, T30 = T30_NOM, k = K_NOMINAL, T = T_AIRE, hr = HR, P = P_ATM,
                 con_fk = true)
    aire = termino_aire(V, T, hr, P)
    cl(a) = min.(a, 1.0)
    A_otros = SUP[1].S .* cl(AL3[1] .* k[1])          # sumadas en el orden del aula
    for j in 2:NS
        A_otros = A_otros .+ SUP[j].S .* cl(AL3[j] .* k[j])
    end
    X_eyr  = 0.161 .* V ./ T30 .- aire
    a_med  = 1 .- exp.(-X_eyr ./ S_TOTAL)
    eyring = (S_TOTAL .* a_med .- A_otros) ./ S_TECHO
    sabine = (0.161 .* V ./ T30 .- aire .- A_otros) ./ S_TECHO
    fk     = con_fk ? alfa_techo_fk(V, T30, aire, k) : fill(NaN, NT)
    return (; eyring, sabine, fk, A_otros, aire)
end

const NOM          = residuo()                      # nominal de las tres fórmulas
const RESIDUO_TERC = NOM[METODO]                    # fórmula elegida
const RESIDUO_OCT  = a_oct(RESIDUO_TERC)
const EYRING_OCT   = a_oct(NOM.eyring)
const SABINE_OCT   = a_oct(NOM.sabine)
const FK_OCT       = a_oct(NOM.fk)
const RESIDUO_ANTERIOR = [0.279, 0.311, 0.537, 0.382, 0.299, 0.291]

# Priors de incertidumbre (desde la GUI)
# :media -> T30 = media de 20 posiciones remuestreadas
#   :posicion -> T30 = una posición al azar
const T30_MODO = Symbol(D[:t30_modo])
const K_SIGMA  = num(:k_sigma)
const KP       = LogNormal(-K_SIGMA^2 / 2, K_SIGMA)     # media 1
const PRIORS = vcat(
    [:V => truncated(Normal(V0, num(:V_sigma_rel) * V0), 0.9 * V0, 1.1 * V0)],
    [Symbol("k_", s.id) => KP for s in SUP]          # un factor por superficie
)
const PNAMES_PRI = first.(PRIORS)
const PNAMES = vcat(PNAMES_PRI, [Symbol("t30_oct_$(f)") for f in BANDS])

function muestrea_t30(rng; modo = T30_MODO)
    if HAY_POS18
        n = size(T30_POS18, 1)
        return modo == :media ? vec(mean(T30_POS18[rand(rng, 1:n, n), :], dims = 1)) :
                                vec(T30_POS18[rand(rng, 1:n), :])
    else
        n   = size(T30_POS6, 1)
        idx = modo == :media ? rand(rng, 1:n, n) : [rand(rng, 1:n)]
        r6  = vec(mean(T30_POS6[idx, :], dims = 1)) ./ T30_MEDIO6
        return T30_MEDIO18 .* a_tercio(r6)
    end
end

function simulate(x, t30)
    p = NamedTuple{Tuple(PNAMES_PRI)}(Tuple(x))
    k = [p[Symbol("k_", s.id)] for s in SUP]
    return residuo(; V = p.V, T30 = t30, k = k, con_fk = (METODO == :fk))[METODO]
end

function run_mc(N; seed = 1, modo = T30_MODO)
    Random.seed!(seed)
    Dm = length(PRIORS)
    u = QuasiMonteCarlo.sample(N, zeros(Dm), ones(Dm), LatinHypercubeSample())
    Xp = Float64[quantile(last(PRIORS[j]), u[j, i]) for j in 1:Dm, i in 1:N]
    TT = fill(NaN, NT, N)
    A3 = fill(NaN, N, NT)
    Threads.@threads for i in 1:N
        try
            rng = MersenneTwister(seed * 1_000_003 + i)
            t30 = muestrea_t30(rng; modo = modo)
            TT[:, i] = t30
            A3[i, :] = simulate(Xp[:, i], t30)
        catch
        end
    end
    ok = [!any(isnan, A3[i, :]) for i in 1:N]
    ndrop = N - count(ok)
    ndrop > 0 && @warn "$ndrop muestras descartadas (NaN o error numérico)"
    Xp, TT, A3 = Xp[:, ok], TT[:, ok], A3[ok, :]
    Ao = hcat([vec(mean(A3[:, r], dims = 2)) for r in OCT_THIRDS]...)
    TToct = vcat([mean(TT[r, :], dims = 1) for r in OCT_THIRDS]...)
    return vcat(Xp, TToct), A3, Ao
end

# Estadísticos
function stats(A)
    mu   = vec(mean(A, dims = 1))
    sd  = vec(std(A, dims = 1))
    q05 = [quantile(A[:, b], 0.05) for b in axes(A, 2)]
    q95 = [quantile(A[:, b], 0.95) for b in axes(A, 2)]
    return (; mu, sd, q05, q95)
end
spearman(X, A) = [corspearman(X[j, :], A[:, b]) for j in axes(X, 1), b in axes(A, 2)]

function convergence(A, b; step = max(1, div(size(A, 1), 20)))
    ns = step:step:size(A, 1)
    return collect(ns), [mean(A[1:n, b]) for n in ns], [std(A[1:n, b]) for n in ns]
end

# Salidas (todo con prefijo NOMBRE_ dentro de SALIDA)
out(f) = joinpath(SALIDA, NOMBRE * "_" * f)

# Todas las fórmulas: los tres nominales + estadísticos del MC de la fórmula elegida
function write_todo(path, fcs, nom_eyr, nom_sab, nom_fk, S)
    open(path, "w") do io
        println(io, "fc_Hz,nominal_eyring,nominal_sabine,nominal_fk,media,desv,p05,p95,formula_mc")
        for b in eachindex(fcs)
            @printf(io, "%d,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%s\n", fcs[b],
                    nom_eyr[b], nom_sab[b], nom_fk[b],
                    S.mu[b], S.sd[b], S.q05[b], S.q95[b], FORMULA_STR)
        end
    end
end

# Solo la fórmula elegida
function write_elegida(path, fcs, nom_sel, S)
    open(path, "w") do io
        println(io, "fc_Hz,nominal,media,desv,p05,p95,formula")
        for b in eachindex(fcs)
            @printf(io, "%d,%.5f,%.5f,%.5f,%.5f,%.5f,%s\n", fcs[b],
                    nom_sel[b], S.mu[b], S.sd[b], S.q05[b], S.q95[b], FORMULA_STR)
        end
    end
end

function export_csv(So, S3, Ao, A3, rho, Xs)
    mkpath(SALIDA)
    # Solo la fórmula elegida (_residuo_techo_resumen.csv y _residuo_techo_tercios.csv)
    write_elegida(out("residuo_techo_resumen.csv"), BANDS,  RESIDUO_OCT,  So)
    write_elegida(out("residuo_techo_tercios.csv"), THIRDS, RESIDUO_TERC, S3)
    # Todas (los tres nominales)
    write_todo(out("residuo_techo_resumen_todas.csv"), BANDS,  EYRING_OCT, SABINE_OCT, FK_OCT, So)
    write_todo(out("residuo_techo_tercios_todas.csv"), THIRDS, NOM.eyring, NOM.sabine, NOM.fk, S3)
    open(out("spearman.csv"), "w") do io
        println(io, "parametro," * join(BANDS, ","))
        for (j, n) in enumerate(PNAMES)
            println(io, string(n), ",", join(round.(rho[j, :], digits = 4), ","))
        end
    end
    writedlm(out("muestras_alpha_techo_oct.csv"), Ao, ',')
    writedlm(out("muestras_alpha_techo_tercios.csv"), A3, ',')
    open(out("muestras_parametros.csv"), "w") do io
        println(io, join(string.(PNAMES), ","))
        writedlm(io, Xs', ',')
    end
    open(out("t30_usado_tercios.csv"), "w") do io
        println(io, "f_Hz,T30_nominal_s")
        for i in 1:NT
            println(io, THIRDS[i], ",", T30_NOM[i])
        end
    end
    open(out("formula_usada.txt"), "w") do io
        println(io, "formula = ", FORMULA_STR)
        METODO == :fk && println(io, "FK_AIRE_DOBLE = ", FK_AIRE_DOBLE,
                                 "  S_paredes_X = ", S_PAR_X, "  S_paredes_Y = ", S_PAR_Y)
    end
end

const ETIQUETA_MODO = Dict(:media => "incertidumbre de la media (20 posiciones)",
                           :posicion => "dispersión entre posiciones")

function make_figures(So, S3, Ao, rho, Ao_alt, modo_alt)
    @eval using CairoMakie
    Base.invokelatest(_plot, So, S3, Ao, rho, Ao_alt, modo_alt)
end

function _plot(So, S3, Ao, rho, Ao_alt, modo_alt)
    M = CairoMakie
    xo = Float64.(BANDS); x3 = Float64.(THIRDS)
    xt_o = (BANDS, ["125", "250", "500", "1k", "2k", "4k"])
    xt_3 = (THIRDS, string.(THIRDS))

    fig = M.Figure(size = (1250, 480))
    ax1 = M.Axis(fig[1, 1], xlabel = "Frecuencia (Hz)", ylabel = "α del techo", xscale = log10,
                 xticks = xt_o, title = "Residuo por octavas (media de 3 tercios) — $NOM_METODO")
    M.band!(ax1, xo, So.q05, So.q95; color = (:steelblue, 0.3), label = "5–95 %")
    M.lines!(ax1, xo, So.mu; color = :steelblue, linewidth = 2.5, label = "media MC")
    M.scatter!(ax1, xo, RESIDUO_OCT; color = :crimson, marker = :diamond, markersize = 14, label = "nominal")
    M.axislegend(ax1, position = :rt, labelsize = 10)
    ax2 = M.Axis(fig[1, 2], xlabel = "Frecuencia (Hz)", ylabel = "α del techo", xscale = log10,
                 xticks = xt_3, xticklabelrotation = pi / 3, title = "Residuo por tercios — $NOM_METODO")
    M.band!(ax2, x3, S3.q05, S3.q95; color = (:steelblue, 0.3), label = "5–95 %")
    M.lines!(ax2, x3, S3.mu; color = :steelblue, linewidth = 2.5, label = "media MC")
    M.scatter!(ax2, x3, RESIDUO_TERC; color = :crimson, marker = :diamond, markersize = 10, label = "nominal")
    M.axislegend(ax2, position = :rt, labelsize = 10)
    M.save(out("alpha_techo_residuo_incertidumbre.png"), fig)

    fig0 = M.Figure(size = (900, 460))
    ax0 = M.Axis(fig0[1, 1], xlabel = "Frecuencia (Hz)", ylabel = "T30 (s)", xscale = log10,
                 xticks = xt_3, xticklabelrotation = pi / 3,
                 title = HAY_POS18 ? "T30 por posición (gris) y media (rojo)" : "T30 medio (tercios)")
    if HAY_POS18
        for i in 1:size(T30_POS18, 1)
            M.lines!(ax0, x3, T30_POS18[i, :]; color = (:gray, 0.35), linewidth = 1)
        end
    end
    M.lines!(ax0, x3, T30_NOM; color = :crimson, linewidth = 3)
    M.save(out("t30_tercios.png"), fig0)

    fig2 = M.Figure(size = (800, 650))
    ax3 = M.Axis(fig2[1, 1], xlabel = "Banda de octava (Hz)", ylabel = "Parámetro",
                 title = "Correlación de Spearman con α del techo (octava) — $NOM_METODO",
                 xticks = (1:NB, string.(BANDS)), yticks = (1:length(PNAMES), string.(PNAMES)))
    hm = M.heatmap!(ax3, 1:NB, 1:length(PNAMES), rho'; colormap = :balance, colorrange = (-1, 1))
    M.Colorbar(fig2[1, 2], hm)
    M.save(out("spearman_residuo_heatmap.png"), fig2)

    ns, cm, cs = convergence(Ao, findfirst(==(500), BANDS))
    fig3 = M.Figure(size = (800, 420))
    a1 = M.Axis(fig3[1, 1], xlabel = "N", ylabel = "media α (octava 500 Hz)", title = "Convergencia")
    a2 = M.Axis(fig3[1, 2], xlabel = "N", ylabel = "desv. α (octava 500 Hz)")
    M.lines!(a1, ns, cm); M.lines!(a2, ns, cs)
    M.save(out("convergencia_residuo_500Hz.png"), fig3)

    fig4 = M.Figure(size = (900, 430))
    b2 = M.Axis(fig4[1, 1], xlabel = "α del techo, octava 125 Hz", ylabel = "densidad",
                title = "α del techo a 125 Hz (octava) — $NOM_METODO")
    M.hist!(b2, Ao[:, 1]; bins = 60, normalization = :pdf, color = (:steelblue, 0.55),
            label = ETIQUETA_MODO[T30_MODO])
    M.hist!(b2, Ao_alt[:, 1]; bins = 60, normalization = :pdf, color = (:darkorange, 0.5),
            label = ETIQUETA_MODO[modo_alt])
    M.vlines!(b2, [RESIDUO_OCT[1]]; color = :crimson, linewidth = 2, label = "nominal")
    M.ylims!(b2, 0, 1.65 / (std(Ao[:, 1]) * sqrt(2pi)))
    M.axislegend(b2, position = :rt, labelsize = 9)
    M.save(out("detalle_125Hz.png"), fig4)
end

function main()
    N    = Int(num(:N))
    seed = Int(num(:seed))
    println("Hilos: ", Threads.nthreads(), "  |  N = ", N, "  |  semilla = ", seed,
            "  |  materiales: ", MAT_INTERP, "  |  FÓRMULA: ", NOM_METODO,
            "  |  T30: ", HAY_POS18 ? "20 posiciones x 18 tercios ($T30_CSV)" :
                                      "media de 18 tercios + dispersión emulada")
    METODO == :fk && @printf("Fitzroy-Kuttruff: S_paredes_X = %.3f, S_paredes_Y = %.3f, aire doble = %s\n",
                             S_PAR_X, S_PAR_Y, FK_AIRE_DOBLE)

    if HAY_POS18
        @printf("Comprobación: |media CSV − media dada| máx = %.3f s\n", maximum(abs.(T30_NOM .- T30_MEDIO18)))
    end

    println("\nResiduo NOMINAL por tercios (elegida: $NOM_METODO):")
    println("  f(Hz)  T30(s)  elegida   Eyring   Sabine   F-Kuttruff")
    for i in 1:NT
        @printf("  %5d  %.2f    %.3f    %.3f    %.3f    %.3f\n", THIRDS[i], T30_NOM[i],
                RESIDUO_TERC[i], NOM.eyring[i], NOM.sabine[i], NOM.fk[i])
    end
    println("\nResiduo NOMINAL por octavas ($NOM_METODO, media de 3 tercios) vs MC anterior (tercio central):")
    for b in 1:NB
        @printf("  %5d Hz | octava %.3f | anterior %.3f | dif %+.3f | Eyring %.3f | Sabine %.3f | FK %.3f\n",
                BANDS[b], RESIDUO_OCT[b], RESIDUO_ANTERIOR[b], RESIDUO_OCT[b] - RESIDUO_ANTERIOR[b],
                EYRING_OCT[b], SABINE_OCT[b], FK_OCT[b])
    end

    Xs, A3, Ao = run_mc(N; seed = seed)
    modo_alt = T30_MODO == :media ? :posicion : :media
    _, _, Ao_alt = run_mc(N; seed = seed, modo = modo_alt)
    println("\nMuestras válidas: ", size(Xs, 2))

    So, S3 = stats(Ao), stats(A3)
    rho = spearman(Xs, Ao)

    println("\nOCTAVAS ($NOM_METODO) | nominal |  media  |  desv  |  p05   |  p95   | tol(IC90) | fuera de [0,1]")
    for b in 1:NB
        fuera = 100 * count(a -> a < 0 || a > 1, Ao[:, b]) / size(Ao, 1)
        @printf("  %5d | %.3f   | %.4f | %.4f | %.4f | %.4f | %.4f    | %.1f %%\n", BANDS[b],
                RESIDUO_OCT[b], So.mu[b], So.sd[b], So.q05[b], So.q95[b], (So.q95[b] - So.q05[b]) / 2, fuera)
    end
    println("\nTERCIOS ($NOM_METODO) | nominal |  media  |  desv  |  p05   |  p95")
    for i in 1:NT
        @printf("  %5d | %.3f   | %.4f | %.4f | %.4f | %.4f\n", THIRDS[i], RESIDUO_TERC[i],
                S3.mu[i], S3.sd[i], S3.q05[i], S3.q95[i])
    end

    println("\nParámetro dominante por octava (|Spearman| máximo):")
    for b in 1:NB
        j = argmax(abs.(rho[:, b]))
        @printf("  %5d Hz -> %-12s (ρ = %+.2f)\n", BANDS[b], PNAMES[j], rho[j, b])
    end

    fs = 2000 * sqrt(mean(T30_NOM[1:3]) / V0)
    @printf("\n125 Hz: f_Schroeder ≈ %.0f Hz. Los tercios 100-125-160 están en o bajo ese límite: poco fiables.\n", fs)

    export_csv(So, S3, Ao, A3, rho, Xs)
    if get(D, :figuras, true) === true && Base.find_package("CairoMakie") !== nothing
        make_figures(So, S3, Ao, rho, Ao_alt, modo_alt)
        println("\nFiguras y CSV en ", SALIDA)
    else
        println("\nCSV en ", SALIDA, " (sin figuras)")
    end
    println("Para el ajuste:  MC_CSV=", out("residuo_techo_resumen.csv"), "  (octavas, solo la fórmula elegida)")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
