# mc_residuo_dos_aulas.jl: Monte Carlo del residuo de absorción del techo con las aulas 016 y 013 a la vez.
# Lee: el JSON de parámetros de la GUI (salida, nombre, datos_dir...). Escribe: Resultados/MonteCarloResiduoTecho/

using Distributions, Statistics, Random, DelimitedFiles, Printf, JSON3

include(joinpath(@__DIR__, "materiales_comun.jl"))

const AULAS = ["016", "013"]

# Lectura de parámetros
function leer_params(ruta)
    d  = JSON3.read(read(ruta, String))
    f(k) = Float64(d[k])
    v(k) = Float64.(collect(d[k]))
    bandas = v(:bandas)
    # Aulas: lista de superficies ("aulas": {"016": {...}, "013": {...}}) o claves fijas
    aulas = Dict(a => (haskey(d, :aulas) ? leer_aula(d[:aulas][Symbol(a)]) :
                                           aula_antigua_dos(d, a, bandas)) for a in AULAS)
    sup   = Dict(a => no_techo(aulas[a]) for a in AULAS)
    # El factor aleatorio de cada material se comparte entre aulas (error sistemático); orden de primera aparición
    mats = String[]
    for a in AULAS, s in sup[a]
        s.material in mats || push!(mats, s.material)
    end
    alpha = Dict{String,Vector{Float64}}()
    for a in AULAS, s in sup[a]
        al = alpha_en(s, bandas)
        haskey(alpha, s.material) && alpha[s.material] != al &&
            error("El material «$(s.material)» tiene α distintos en las dos aulas")
        alpha[s.material] = al
    end
    return (
        N      = Int(round(f(:N))),
        seed   = Int(round(f(:seed))),
        bandas = bandas,
        nb     = length(bandas),
        k_sabine    = f(:k_sabine),
        T30_rel_sd  = f(:T30_rel_sd),
        V_rel_sd    = f(:V_rel_sd),
        S_rel_sd    = f(:S_rel_sd),
        alpha_rel   = f(:alpha_rel),
        T_K  = Uniform(f(:T_min), f(:T_max)),
        P_PA = Normal(f(:P_med), f(:P_sd)),
        HR   = Uniform(f(:hr_min), f(:hr_max)),
        T30  = Dict(a => v(Symbol("T30_", a)) for a in AULAS),
        VOL   = Dict(a => aulas[a].V for a in AULAS),
        SUP   = sup,                                         # superficies sin el techo
        STECH = Dict(a => techo_de(aulas[a]).S for a in AULAS),
        MATS  = mats,
        ALPHA = alpha,
        datos_dir   = String(d[:datos_dir]),
        csv_resumen = String(d[:csv_resumen]),
        csv_muestras = String(d[:csv_muestras]),
        figuras = d[:figuras] === true,
        salida  = String(d[:salida]),
        nombre  = String(d[:nombre]),
    )
end

# Absorción del aire (ISO 9613-1), dB/m
function air_alpha_dBm(f, T, P, hr)
    T0 = 293.15; T01 = 273.16; pr = 101325.0
    C = -6.8346 * (T01/T)^1.261 + 4.6151
    h = hr * 10^C / (P/pr)
    frO = (P/pr) * (24 + 4.04e4*h*(0.02 + h)/(0.391 + h))
    frN = (P/pr) * (T/T0)^(-0.5) *
          (9 + 280*h*exp(-4.170*((T/T0)^(-1/3) - 1)))
    return 8.686 * f^2 * (
        1.84e-11 * (pr/P) * (T/T0)^0.5 +
        (T/T0)^(-2.5) * (0.01275*exp(-2239.1/T)/(frO + f^2/frO) +
                         0.1068*exp(-3352.0/T)/(frN + f^2/frN)))
end

# Monte Carlo
function run_mc(p)
    Random.seed!(p.seed)
    N, NB = p.N, p.nb
    num   = Dict(a => zeros(N, NB) for a in AULAS)
    stech = Dict(a => zeros(N)     for a in AULAS)

    for i in 1:N
        # factor por material y banda, compartido entre aulas (error sistemático)
        k_alpha = Dict(m => 1 .+ p.alpha_rel .* (2 .* rand(NB) .- 1) for m in p.MATS)

        for a in AULAS
            V  = p.VOL[a] * (1 + p.V_rel_sd * randn())
            S  = [s.S * (1 + p.S_rel_sd * randn()) for s in p.SUP[a]]
            St = p.STECH[a] * (1 + p.S_rel_sd * randn())
            T, P, hr = rand(p.T_K), rand(p.P_PA), rand(p.HR)
            stech[a][i] = St

            for b in 1:NB
                T30s  = p.T30[a][b] * (1 + p.T30_rel_sd * randn())
                Atot  = p.k_sabine * V / T30s
                m_air = air_alpha_dBm(p.bandas[b], T, P, hr) / (10*log10(Base.MathConstants.e))  # Np/m
                Aair  = 4 * m_air * V
                Amat  = sum(p.ALPHA[s.material][b] * k_alpha[s.material][b] * S[j]
                            for (j, s) in enumerate(p.SUP[a]))
                num[a][i, b] = Atot - Aair - Amat
            end
        end
    end

    res = Dict{Symbol,Matrix{Float64}}(Symbol("a", a) => num[a] ./ stech[a] for a in AULAS)
    res[:pool] = (num["016"] .+ num["013"]) ./ (stech["016"] .+ stech["013"])
    return res
end

# Resumen y comparación con el modelo
stats(x) = (mu=mean(x), sd=std(x), q05=quantile(x, 0.05), q95=quantile(x, 0.95))

function overlap(x, y; nb=60)
    lo, hi = min(minimum(x), minimum(y)), max(maximum(x), maximum(y))
    function hist(v)
        h = zeros(nb)
        for t in v
            k = clamp(floor(Int, (t - lo)/(hi - lo)*nb) + 1, 1, nb)
            h[k] += 1
        end
        h ./ length(v)
    end
    return sum(min.(hist(x), hist(y)))
end

function cargar_modelo(p)
    fmod = joinpath(p.datos_dir, p.csv_resumen)
    fsam = joinpath(p.datos_dir, p.csv_muestras)
    if !(isfile(fmod) && isfile(fsam))
        println("[AVISO] No encuentro ", fmod, " y/o ", fsam,
                ". Se omite la comparación con el modelo (ejecuta antes mc_modelo_biot.jl).")
        return nothing
    end
    M    = readdlm(fmod, ',', skipstart=1)           # fc, media, desv, p05, p95
    samp = readdlm(fsam, ',')                        # N x número de tercios
    fcs  = Int.(round.(M[:, 1]))
    idx  = [findfirst(==(Int(round(f))), fcs) for f in p.bandas]
    if any(isnothing, idx)
        println("[AVISO] Alguna banda no está en ", p.csv_resumen, ": se omite la comparación.")
        return nothing
    end
    println("Modelo cargado desde ", p.datos_dir)
    return (q05=M[idx, 4], q95=M[idx, 5], mu=M[idx, 2], samp=samp[:, idx])
end

function main()
    isempty(ARGS) && error("Uso: julia mc_residuo_dos_aulas.jl <params.json>")
    p = leer_params(ARGS[1])
    println("N = ", p.N, "   semilla = ", p.seed)
    mkpath(p.salida)
    res = run_mc(p)

    labels = Dict(:a016 => "aula 016", :a013 => "aula 013", :pool => "combinado")
    ruta_csv = joinpath(p.salida, p.nombre * "_residuo_techo.csv")

    println("\nResiduo del techo (media ± desv | p05–p95)")
    open(ruta_csv, "w") do io
        println(io, "aula,fc_Hz,media,desv,p05,p95")
        for k in (:a016, :a013, :pool), b in 1:p.nb
            s = stats(res[k][:, b])
            @printf(io, "%s,%d,%.5f,%.5f,%.5f,%.5f\n", labels[k], round(Int, p.bandas[b]),
                    s.mu, s.sd, s.q05, s.q95)
        end
    end
    for b in 1:p.nb
        s = stats(res[:pool][:, b])
        @printf("  %5d Hz  combinado: %.3f ± %.3f | %.3f – %.3f\n",
                round(Int, p.bandas[b]), s.mu, s.sd, s.q05, s.q95)
    end
    println("CSV: ", ruta_csv)

    model = cargar_modelo(p)
    if model !== nothing
        println("\nCompatibilidad residuo (combinado) vs modelo")
        println("  Banda | residuo dentro de p05–p95 del modelo | solapamiento")
        ruta_cmp = joinpath(p.salida, p.nombre * "_compatibilidad.csv")
        open(ruta_cmp, "w") do io
            println(io, "fc_Hz,pct_dentro_p05_p95,solapamiento")
            for b in 1:p.nb
                r   = res[:pool][:, b]
                pin = mean((r .>= model.q05[b]) .& (r .<= model.q95[b]))
                ov  = overlap(r, model.samp[:, b])
                @printf("  %5d |            %5.1f %%                  |   %.2f\n",
                        round(Int, p.bandas[b]), 100*pin, ov)
                @printf(io, "%d,%.2f,%.4f\n", round(Int, p.bandas[b]), 100*pin, ov)
            end
        end
    end

    if p.figuras
        if Base.find_package("CairoMakie") !== nothing
            @eval using CairoMakie
            ruta_png = joinpath(p.salida, p.nombre * "_modelo_vs_residuo.png")
            Base.invokelatest(_plot, p, res, model, ruta_png)
            println("Figura: ", ruta_png)
        else
            println("[AVISO] CairoMakie no está instalado: sin figuras.")
        end
    end
end

function _plot(p, res, model, ruta_png)
    M = CairoMakie
    fig = M.Figure(size=(850, 500))
    xt = p.bandas
    ax = M.Axis(fig[1, 1], xlabel="Frecuencia (Hz)", ylabel="Coeficiente de absorción α",
                xscale=log10, title="Techo: modelo JCAL+Biot vs residuo (Monte Carlo, 5–95 %)",
                xticks=(xt, [x >= 1000 ? string(round(x/1000, digits=2)) * "k" : string(Int(round(x))) for x in xt]))
    x = Float64.(p.bandas)
    if model !== nothing
        M.band!(ax, x, model.q05, model.q95; color=(:steelblue, 0.3), label="modelo 5–95 %")
        M.lines!(ax, x, model.mu; color=:steelblue, linewidth=2.5, label="modelo (media)")
    end
    st = [stats(res[:pool][:, b]) for b in 1:p.nb]
    M.rangebars!(ax, x, [s.q05 for s in st], [s.q95 for s in st]; color=:crimson,
                 linewidth=3, whiskerwidth=10)
    M.scatter!(ax, x, [s.mu for s in st]; color=:crimson, markersize=11, label="residuo combinado")
    for (k, c, mk, off, lab) in ((:a016, :darkorange, :utriangle, 0.96, "residuo 016"),
                                 (:a013, :seagreen,   :dtriangle, 1.04, "residuo 013"))
        M.scatter!(ax, x .* off, [mean(res[k][:, b]) for b in 1:p.nb];
                   color=c, marker=mk, markersize=9, label=lab)
    end
    M.ylims!(ax, 0, 1)
    M.axislegend(ax, position=:rt)
    M.save(ruta_png, fig)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
