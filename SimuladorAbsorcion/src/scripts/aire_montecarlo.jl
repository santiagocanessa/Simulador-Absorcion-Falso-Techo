# aire_montecarlo.jl: absorción del aire (ISO 9613-1) con Monte Carlo de T, P y HR, índices de Sobol y Spearman.
# Lee: el JSON de parámetros de la GUI (o los valores por defecto). Escribe: Resultados/MonteCarloAire/<carpeta>/

using Distributions, QuasiMonteCarlo, Statistics, StatsBase, Random
using DelimitedFiles, Printf, JSON3, Dates

# Constantes físicas
const T0  = 293.15      # Temperatura de referencia (20 ºC) [K]
const p0  = 101325.0    # Presión de referencia [Pa]
const T01 = 273.16      # Punto triple del agua [K]

const PARAMS_DEF = Dict{Symbol,Any}(
    :N => 20000, :seed => 1,
    :hacer_sobol => true, :sobol_exp => 13, :nboot => 200, :figuras => true,
    :T_min => 288.15, :T_max => 300.15,          # Uniform [K]
    :P_med => 93700.0, :P_sigma => 0.03,         # LogNormal(log(P_med), P_sigma) [Pa]
    :hr_min => 20.0, :hr_max => 60.0,            # Uniform [%]
    :f_min => 220.0, :f_paso => 10.0, :f_max => 4500.0,
    :bandas => [250.0, 315.0, 400.0, 500.0, 630.0, 800.0, 1000.0, 1250.0,
                1600.0, 2000.0, 2500.0, 3150.0, 4000.0],
    :salida => normpath(joinpath(@__DIR__, "..", "..", "Resultados", "MonteCarloAire")),
    :nombre => "aire_montecarlo",
)

function leer_params(args)
    p = copy(PARAMS_DEF)
    if !isempty(args) && isfile(args[1])
        d = JSON3.read(read(args[1], String))
        for (k, v) in pairs(d)
            p[Symbol(k)] = v isa Bool            ? v :
                           v isa JSON3.Array     ? Float64.(collect(v)) :
                           v isa Real            ? Float64(v) :
                           v isa AbstractString  ? String(v) : v
        end
    end
    return p
end

etiq(f) = isinteger(f) ? string(Int(round(f))) : string(f)

# Física del aire
Psat(T) = p0 * 10.0^(-6.8346 * (T01 / T)^1.261 + 4.6151)
FRO(h, P)    = (P / p0) * (24.0 + 4.04e4 * h * (0.02 + h) / (0.391 + h))
FRN(h, P, T) = (P / p0) * (T / T0)^(-0.5) *
               (9.0 + 280.0 * h * exp(-4.17 * ((T / T0)^(-1/3) - 1.0)))

# ISO 9613-1 (dB/m)
function absorcion_aire(f, T, P, hr)
    psat = Psat(T)
    h    = hr * (psat / p0) / (P / p0)
    frO, frN = FRO(h, P), FRN(h, P, T)
    termo_clasico = 1.84e-11 * (P/p0)^(-1) * (T/T0)^0.5
    termo_relax   = (T/T0)^(-5/2) * (0.01275 * exp(-2239.1/T) / (frO + f^2/frO) +
                                     0.1068  * exp(-3352.0/T) / (frN + f^2/frN))
    return 8.686 * f^2 * (termo_clasico + termo_relax)
end

# Promedio por bandas de 1/3 de octava
function third_octave(f, alpha; fcs)
    fc_out = Float64[]; a_out = Float64[]
    for fc in fcs
        lo, hi = fc * 2^(-1/6), fc * 2^(1/6)
        idx = findall(x -> lo <= x < hi, f)
        isempty(idx) && continue
        push!(fc_out, fc)
        push!(a_out, sum(alpha[idx]) / length(idx))
    end
    return fc_out, a_out
end

# Simulación y muestreo
function simulate_bands(p, f, bands)
    aire = absorcion_aire.(f, p.T, p.P, p.hr)
    _, ab = third_octave(f, aire; fcs = bands)
    length(ab) == length(bands) || error("banda sin muestras")
    return ab
end

function run_mc(N, priors, f, bands; seed = 1)
    Random.seed!(seed)
    names = keys(priors); D = length(priors)
    u = QuasiMonteCarlo.sample(N, zeros(D), ones(D), LatinHypercubeSample())
    X = [quantile(priors[j], u[j, i]) for j in 1:D, i in 1:N]
    A = fill(NaN, N, length(bands))
    Threads.@threads for i in 1:N
        p = NamedTuple{names}(Tuple(X[:, i]))
        try
            A[i, :] = simulate_bands(p, f, bands)
        catch
        end
    end
    ok = [!any(isnan, A[i, :]) for i in 1:N]
    ndrop = N - count(ok)
    ndrop > 0 && @warn "$ndrop muestras descartadas (NaN o error numérico)"
    return X[:, ok], A[ok, :], collect(names)
end

function summarize(X, A)
    mu   = vec(mean(A, dims = 1))
    sd  = vec(std(A, dims = 1))
    q05 = [quantile(A[:, b], 0.05) for b in axes(A, 2)]
    q95 = [quantile(A[:, b], 0.95) for b in axes(A, 2)]
    rho = [corspearman(X[j, :], A[:, b]) for j in axes(X, 1), b in axes(A, 2)]
    return (; mu, sd, q05, q95, rho)
end

# Sobol (Saltelli)
function _sobol_est(yA, yB, yC, idx)
    V  = var(vcat(yA[idx], yB[idx]))
    S1 = mean(yB[idx] .* (yC[idx] .- yA[idx])) / V
    ST = 0.5 * mean((yA[idx] .- yC[idx]).^2) / V
    return S1, ST
end

function run_sobol(N, priors, f, bands; seed = 1, nboot = 200)
    Random.seed!(seed)
    names = keys(priors); D = length(priors); nb = length(bands)

    u = QuasiMonteCarlo.sample(N, zeros(2D), ones(2D), SobolSample())
    u = clamp.(u, 1e-9, 1 - 1e-9)
    toX(U) = [quantile(priors[j], U[j, i]) for j in 1:D, i in 1:size(U, 2)]
    XA, XB = toX(u[1:D, :]), toX(u[D+1:2D, :])

    function evalset(X)
        Y = Matrix{Float64}(undef, size(X, 2), nb)
        Threads.@threads for i in axes(X, 2)
            Y[i, :] = simulate_bands(NamedTuple{names}(Tuple(X[:, i])), f, bands)
        end
        return Y
    end

    YA, YB = evalset(XA), evalset(XB)
    S1 = zeros(D, nb); ST = zeros(D, nb)
    S1ci = zeros(D, nb, 2); STci = zeros(D, nb, 2)

    for j in 1:D
        XC = copy(XA); XC[j, :] = XB[j, :]
        YC = evalset(XC)
        for b in 1:nb
            yA, yB, yC = YA[:, b], YB[:, b], YC[:, b]
            S1[j, b], ST[j, b] = _sobol_est(yA, yB, yC, 1:N)
            bs = [_sobol_est(yA, yB, yC, rand(1:N, N)) for _ in 1:nboot]
            s1s, sts = first.(bs), last.(bs)
            S1ci[j, b, :] = quantile(s1s, [0.025, 0.975])
            STci[j, b, :] = quantile(sts, [0.025, 0.975])
        end
    end
    return (; S1, ST, S1ci, STci, names = collect(names))
end

# Salidas CSV
function export_csv(dir, S, names, A, X, bands)
    mkpath(dir)
    open(joinpath(dir, "bandas_absorcion_aire.csv"), "w") do io
        println(io, "fc_Hz,media,desv,p05,p95")
        for b in eachindex(bands)
            @printf(io, "%s,%.5f,%.5f,%.5f,%.5f\n", etiq(bands[b]), S.mu[b], S.sd[b], S.q05[b], S.q95[b])
        end
    end
    open(joinpath(dir, "spearman_absorcion.csv"), "w") do io
        println(io, "parametro," * join(etiq.(bands), ","))
        for (j, n) in enumerate(names)
            println(io, string(n), ",", join(round.(S.rho[j, :], digits = 4), ","))
        end
    end
    writedlm(joinpath(dir, "muestras_alpha.csv"), A, ',')
    writedlm(joinpath(dir, "muestras_parametros.csv"), X', ',')
end

function export_sobol(dir, SB, bands)
    mkpath(dir)
    open(joinpath(dir, "sobol_absorcion.csv"), "w") do io
        println(io, "parametro,fc_Hz,S1,S1_lo,S1_hi,ST,ST_lo,ST_hi")
        for (j, n) in enumerate(SB.names), b in eachindex(bands)
            @printf(io, "%s,%s,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f\n", n, etiq(bands[b]),
                    SB.S1[j,b], SB.S1ci[j,b,1], SB.S1ci[j,b,2],
                    SB.ST[j,b], SB.STci[j,b,1], SB.STci[j,b,2])
        end
    end
end

# Figuras (solo si CairoMakie está instalado)
function make_figures(dir, S, names, A, bands)
    @eval using CairoMakie
    Base.invokelatest(_plot, dir, S, names, A, bands)
end

function make_figures_sobol(dir, SB, bands)
    @eval using CairoMakie
    Base.invokelatest(_plot_sobol, dir, SB, bands)
end

function _plot(dir, S, names, A, bands)
    M = CairoMakie
    fc = Float64.(bands)
    fig = M.Figure(size = (800, 480))
    ax = M.Axis(fig[1, 1], xlabel = "Frecuencia (Hz)", ylabel = "α (dB/m)",
                xscale = log10, title = "Monte Carlo: media y banda 5–95 %",
                xticks = ([250, 500, 1000, 2000, 4000], ["250", "500", "1k", "2k", "4k"]))
    M.band!(ax, fc, S.q05, S.q95; color = (:steelblue, 0.3), label = "5–95 %")
    M.lines!(ax, fc, S.mu; color = :steelblue, linewidth = 2.5, label = "media")
    M.save(joinpath(dir, "bandas_absorcion_aire.png"), fig)

    fig2 = M.Figure(size = (900, 560))
    ax2 = M.Axis(fig2[1, 1], xlabel = "Banda de 1/3 de octava (Hz)", ylabel = "Parámetro",
                 title = "Correlación de Spearman con α",
                 xticks = (1:length(bands), etiq.(bands)),
                 yticks = (1:length(names), string.(names)))
    hm = M.heatmap!(ax2, 1:length(bands), 1:length(names), S.rho'; colormap = :balance, colorrange = (-1, 1))
    M.Colorbar(fig2[1, 2], hm)
    M.save(joinpath(dir, "spearman_absorcion.png"), fig2)
end

function _plot_sobol(dir, SB, bands)
    M    = CairoMakie
    fc   = Float64.(bands)
    cols = M.Makie.wong_colors()
    ticks = ([250, 500, 1000, 2000, 4000], ["250", "500", "1k", "2k", "4k"])

    fig = M.Figure(size = (900, 700))
    ax1 = M.Axis(fig[1, 1], ylabel = "S1 (efecto individual)", xscale = log10,
                 xticks = ticks, title = "Índices de Sobol de α por banda")
    ax2 = M.Axis(fig[2, 1], xlabel = "Frecuencia (Hz)", ylabel = "ST (efecto total)",
                 xscale = log10, xticks = ticks)

    for (j, n) in enumerate(SB.names)
        c = cols[j]
        M.band!(ax1, fc, SB.S1ci[j, :, 1], SB.S1ci[j, :, 2]; color = (c, 0.25))
        M.lines!(ax1, fc, SB.S1[j, :]; color = c, linewidth = 2.5, label = string(n))
        M.band!(ax2, fc, SB.STci[j, :, 1], SB.STci[j, :, 2]; color = (c, 0.25))
        M.lines!(ax2, fc, SB.ST[j, :]; color = c, linewidth = 2.5, label = string(n))
    end
    M.lines!(ax1, fc, vec(sum(SB.S1, dims = 1)); color = :black, linestyle = :dash,
             linewidth = 1.5, label = "ΣS1")

    M.ylims!(ax1, -0.05, 1.1); M.ylims!(ax2, -0.05, 1.1)
    M.linkxaxes!(ax1, ax2)
    M.hidexdecorations!(ax1, grid = false)
    M.axislegend(ax1, position = :rc)
    M.save(joinpath(dir, "sobol_absorcion.png"), fig)
end

# Principal
function main(args = ARGS)
    p     = leer_params(args)
    N     = Int(round(p[:N]));  seed = Int(round(p[:seed]))
    bands = Float64.(p[:bandas])
    f     = collect(p[:f_min]:p[:f_paso]:p[:f_max])
    priors = (T  = Uniform(p[:T_min], p[:T_max]),
              P  = LogNormal(log(p[:P_med]), p[:P_sigma]),
              hr = Uniform(p[:hr_min], p[:hr_max]))
    dir = String(p[:salida]); mkpath(dir)
    println("Hilos: ", Threads.nthreads(), "  |  N = ", N, "  |  semilla = ", seed)

    pmed = NamedTuple{keys(priors)}(Tuple(mean(d) for d in values(priors)))
    simulate_bands(pmed, f, bands)                       # primera llamada para compilar
    t = @elapsed simulate_bands(pmed, f, bands)
    @printf("Tiempo por muestra: %.3f s  ->  estimado total: %.1f min\n",
            t, t * N / Threads.nthreads() / 60)

    X, A, names = run_mc(N, priors, f, bands; seed = seed)
    S = summarize(X, A)

    println("\nBanda (Hz) |  media  |  desv  |  p05   |  p95")
    for b in eachindex(bands)
        @printf("%10s | %.4f | %.4f | %.4f | %.4f\n", etiq(bands[b]), S.mu[b], S.sd[b], S.q05[b], S.q95[b])
    end

    println("\nParámetro dominante por banda (|Spearman| máximo):")
    for b in eachindex(bands)
        j = argmax(abs.(S.rho[:, b]))
        @printf("  %5s Hz -> %-7s (ρ = %+.2f)\n", etiq(bands[b]), names[j], S.rho[j, b])
    end

    export_csv(dir, S, names, A, X, bands)
    hay_figs = p[:figuras] === true && Base.find_package("CairoMakie") !== nothing
    hay_figs && make_figures(dir, S, names, A, bands)

    if p[:hacer_sobol] === true
        SB = run_sobol(2^Int(round(p[:sobol_exp])), priors, f, bands;
                       seed = seed, nboot = Int(round(p[:nboot])))
        println("\nSobol (S1 / ST) por banda:")
        for b in eachindex(bands)
            println(etiq(bands[b]), " Hz: ",
                join([@sprintf("%s S1=%.2f ST=%.2f", n, SB.S1[j,b], SB.ST[j,b])
                      for (j, n) in enumerate(SB.names)], " | "))
        end
        export_sobol(dir, SB, bands)
        hay_figs && make_figures_sobol(dir, SB, bands)
    end
    println("\nGuardado en: ", dir, hay_figs ? "" : "  (sin figuras)")
end

const ESTE_ARCHIVO = @__FILE__()
if !isempty(PROGRAM_FILE) && normpath(abspath(PROGRAM_FILE)) == normpath(ESTE_ARCHIVO)
    main()
end
