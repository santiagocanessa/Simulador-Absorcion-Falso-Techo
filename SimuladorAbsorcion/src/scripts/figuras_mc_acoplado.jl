# figuras_mc_acoplado.jl: figuras del TFG del MC del modelo acoplado frente al residuo del techo.
# Argumentos: <mc_dir> <residuo_dir> <ajuste_tercios.csv> [salida]. Necesita CairoMakie.
# mc_dir: carpeta MonteCarloAcoplado_... ; residuo_dir: carpeta MonteCarloTecho_... ;
# ajuste: <slug>_tercios.csv del optimizador (columna residuo_modelo). Salida por defecto: mc_dir.

using CairoMakie, DelimitedFiles, Statistics, Printf

const T3   = [125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000]
const OCT  = [125, 250, 500, 1000, 2000, 4000]
const T3_RES = [100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600, 2000,
                2500, 3150, 4000, 5000]                 # columnas de las muestras del residuo
const C_RES  = colorant"#e8590c"     # residuo: naranja
const C_MOD  = colorant"#1c5fc4"     # modelo: azul
const PX = 2.5                       # px_per_unit de los PNG

function buscar(dir, sufijo)
    fs = filter(f -> endswith(f, sufijo), readdir(dir))
    isempty(fs) && error("no encuentro *$sufijo en $dir")
    return joinpath(dir, first(fs))
end

leer_num(path) = Float64.(readdlm(path, ','))

function leer_tabla(path)
    M, h = readdlm(path, ','; header = true)
    return M, lowercase.(strip.(string.(vec(h))))
end

col(M, h, n) = Float64.(M[:, findfirst(==(n), h)])

# Percentiles por columna ignorando NaN
function estad(A)
    mu = Float64[]; lo = Float64[]; hi = Float64[]
    for j in axes(A, 2)
        x = filter(isfinite, A[:, j])
        push!(mu, mean(x)); push!(lo, quantile(x, 0.05)); push!(hi, quantile(x, 0.95))
    end
    return (; mu, lo, hi)
end

function cargar(mc_dir, res_dir, ajuste_csv)
    # Modelo (MC)
    A3 = leer_num(buscar(mc_dir, "muestras_alpha_tercios.csv"))
    AO = leer_num(buscar(mc_dir, "muestras_alpha_octavas.csv"))
    size(A3, 2) == length(T3)  || error("el MC tiene $(size(A3, 2)) tercios; se esperan 125–4000 ($(length(T3)))")
    size(AO, 2) == length(OCT) || error("el MC tiene $(size(AO, 2)) octavas; se esperan 125–4000")

    # Residuo (MC Fitzroy-Kuttruff): muestras y valor nominal
    R3 = leer_num(buscar(res_dir, "muestras_alpha_techo_tercios.csv"))
    RO = leer_num(buscar(res_dir, "muestras_alpha_techo_oct.csv"))
    i3 = [findfirst(==(f), T3_RES) for f in T3]
    R3 = R3[:, i3]
    M, h = leer_tabla(buscar(res_dir, "residuo_techo_tercios_todas.csv"))
    fc = col(M, h, "fc_hz"); nf = col(M, h, "nominal_fk")
    nom3 = [nf[findfirst(==(f), fc)] for f in T3]
    M, h = leer_tabla(buscar(res_dir, "residuo_techo_resumen_todas.csv"))
    fc = col(M, h, "fc_hz"); nf = col(M, h, "nominal_fk")
    nomO = [nf[findfirst(==(f), fc)] for f in OCT]

    # Caso final (punto fijo del optimizador)
    M, h = leer_tabla(ajuste_csv)
    fc = col(M, h, "fc_hz"); rm = col(M, h, "residuo_modelo")
    fijo_t(f) = rm[findfirst(==(f), fc)]
    fijo3 = fijo_t.(T3)
    todos = Dict(Int(f) => v for (f, v) in zip(fc, rm))
    fijoO = [mean(todos[f] for f in T3_RES[findfirst(==(fo), T3_RES) .+ (-1:1)]) for fo in OCT]

    sp = nothing
    try
        Ms, hs = readdlm(buscar(mc_dir, "spearman_octavas.csv"), ','; header = true)
        sp = (nombres = String.(strip.(string.(Ms[:, 1]))),
              bandas = parse.(Int, strip.(string.(vec(hs)[2:end]))),
              rho = Float64.(Ms[:, 2:end]))
    catch e
        @warn "sin Spearman" e
    end
    return (m3 = estad(A3), mo = estad(AO), r3 = estad(R3), ro = estad(RO),
            nom3, nomO, fijo3, fijoO, n_mod = size(A3, 1),
            n_res = count(r -> all(isfinite, r), eachrow(RO)), sp)
end

function eje!(fig, pos, bandas; titulo, ylabel = "α del techo", rot = 0.0)
    Axis(fig[pos...]; title = titulo, xlabel = "Frecuencia (Hz)", ylabel,
         xticks = (log2.(bandas), string.(bandas)), xticklabelrotation = rot)
end

function fig_bandas(bandas, m, r, nom, titulo, archivo, out; rot = 0.0, size = (760, 470))
    x = log2.(bandas)
    fig = Figure(; size)
    ax = eje!(fig, (1, 1), bandas; titulo, rot)
    ax.yticks = 0:0.1:1
    band!(ax, x, r.lo, r.hi; color = (C_RES, 0.20))
    lines!(ax, x, m.lo; color = C_MOD, linewidth = 1.5, linestyle = :dash)
    lines!(ax, x, m.hi; color = C_MOD, linewidth = 1.5, linestyle = :dash)
    scatterlines!(ax, x, nom; color = C_RES, linewidth = 2.5, marker = :diamond, markersize = 11)
    scatterlines!(ax, x, m.mu; color = C_MOD, linewidth = 2.5, marker = :circle, markersize = 10)
    ylims!(ax, 0, nothing)
    el_res = [PolyElement(color = (C_RES, 0.20)), LineElement(color = C_RES, linewidth = 2.5),
              MarkerElement(color = C_RES, marker = :diamond, markersize = 11)]
    el_mod = [LineElement(color = C_MOD, linewidth = 1.5, linestyle = :dash,
                          points = Point2f[(0, 0.05), (1, 0.05)]),
              LineElement(color = C_MOD, linewidth = 1.5, linestyle = :dash,
                          points = Point2f[(0, 0.95), (1, 0.95)]),
              LineElement(color = C_MOD, linewidth = 2.5),
              MarkerElement(color = C_MOD, marker = :circle, markersize = 10)]
    axislegend(ax, [el_res, el_mod],
               ["residuo 016 (FK) y tolerancia 5–95 %", "modelo: media MC e IC90 (discontinua)"];
               position = :rt)
    save(joinpath(out, archivo * ".pdf"), fig)
    save(joinpath(out, archivo * ".png"), fig; px_per_unit = PX)
end

fig_octavas(D, out) = fig_bandas(OCT, D.mo, D.ro, D.nomO,
    "Caso final: modelo (MC) vs residuo (OCTAVAS)", "mc_casofinal_octavas", out)
fig_tercios(D, out) = fig_bandas(T3, D.m3, D.r3, D.nom3,
    "Caso final: modelo (MC) vs residuo (TERCIOS)", "mc_casofinal_tercios", out; rot = pi / 3)

# Spearman por octava, escala de -1 a 1
function fig_spearman(D, out)
    D.sp === nothing && return
    rho = D.sp.rho; bandas = D.sp.bandas; nombres = D.sp.nombres
    np, nb = size(rho)
    fig = Figure(size = (850, 120 + 48 * np))
    ax = Axis(fig[1, 1]; title = "Spearman con α del techo, caso final (OCTAVAS)",
              xlabel = "Banda (Hz)", ylabel = "Parámetro",
              xticks = (1:nb, string.(bandas)), yticks = (1:np, nombres), yreversed = true)
    hm = heatmap!(ax, 1:nb, 1:np, rho'; colormap = :balance, colorrange = (-1, 1))
    Colorbar(fig[1, 2], hm)
    save(joinpath(out, "mc_casofinal_spearman.pdf"), fig)
    save(joinpath(out, "mc_casofinal_spearman.png"), fig; px_per_unit = PX)
end

function tabla(D, out)
    open(joinpath(out, "mc_casofinal_ic90.csv"), "w") do io
        println(io, "escala,fc_Hz,modelo_media,modelo_p05,modelo_p95,caso_final,residuo_nominal_fk,residuo_media,residuo_p05,residuo_p95,dentro_IC90_residuo,solapan_IC90")
        for (esc, bs, m, r, nom, fijo) in (("octava", OCT, D.mo, D.ro, D.nomO, D.fijoO),
                                           ("tercio", T3, D.m3, D.r3, D.nom3, D.fijo3))
            for (i, f) in enumerate(bs)
                dentro = r.lo[i] <= m.mu[i] <= r.hi[i]
                solapa = m.lo[i] <= r.hi[i] && r.lo[i] <= m.hi[i]
                @printf(io, "%s,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%s,%s\n", esc, f,
                        m.mu[i], m.lo[i], m.hi[i], fijo[i], nom[i], r.mu[i], r.lo[i], r.hi[i],
                        dentro ? "si" : "no", solapa ? "si" : "no")
            end
        end
    end
end

function main()
    length(ARGS) >= 3 || error("uso: figuras_mc_acoplado.jl <mc_dir> <residuo_dir> <ajuste_tercios.csv> [salida]")
    mc_dir, res_dir, ajuste = ARGS[1:3]
    out = length(ARGS) >= 4 ? ARGS[4] : mc_dir
    mkpath(out)
    D = cargar(mc_dir, res_dir, ajuste)
    @printf("Modelo: %d muestras  |  residuo: %d muestras\n", D.n_mod, D.n_res)
    fig_octavas(D, out); fig_tercios(D, out); fig_spearman(D, out)
    tabla(D, out)
    println("Figuras y tabla en ", out)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
