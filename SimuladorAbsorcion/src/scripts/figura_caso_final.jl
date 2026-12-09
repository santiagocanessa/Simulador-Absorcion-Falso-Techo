# figura_caso_final.jl: figura del TFG con el caso final (ficha del Tatra y aula por tercios).
# Lee: Resultados/MonteCarloTecho y Resultados/Optimizador/ajustes/fit_results_geometria.
# Escribe: Documentos Latex/TFG/Imagenes/caso_final.pdf

using Plots, DelimitedFiles, Statistics

const RAIZ   = normpath(joinpath(@__DIR__, "..", ".."))
const AJ     = joinpath(RAIZ, "Resultados", "Optimizador", "ajustes", "fit_results_geometria")
const FINAL  = "ge_da_0_86_d2_0_5_fv_0_15_f2_0_5_p_1_0"
const SALIDA = normpath(joinpath(RAIZ, "..", "Documentos Latex", "TFG", "Imagenes", "caso_final.pdf"))

leer(f) = (d = readdlm(f, ',', Any; header = true); (d[1], vec(String.(d[2]))))
col(t, h, nombre) = Float64.(t[:, findfirst(==(nombre), h)])

# Residuo de Fitzroy-Kuttruff por tercios (el MC del residuo más reciente)
mcdir = joinpath(RAIZ, "Resultados", "MonteCarloTecho")
ult = sort(filter(d -> isfile(joinpath(mcdir, d, "mc_residuo_016_residuo_techo_tercios.csv")), readdir(mcdir)))[end]
tr, hr = leer(joinpath(mcdir, ult, "mc_residuo_016_residuo_techo_tercios.csv"))
fr = col(tr, hr, "fc_Hz")

# Caso final y las otras tres finalistas
tf, hf = leer(joinpath(AJ, FINAL * "_tercios.csv"))
fm = col(tf, hf, "fc_Hz")
casos = [replace(f, "_tercios.csv" => "") for f in readdir(AJ) if endswith(f, "_tercios.csv")]
mods = [begin t, h = leer(joinpath(AJ, c * "_tercios.csv")); col(t, h, "residuo_modelo") end for c in casos]

bandas = [125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000]
ir = [findfirst(==(b), fr) for b in bandas]; im = [findfirst(==(b), fm) for b in bandas]
res  = col(tr, hr, "nominal")[ir]
p05  = col(tr, hr, "p05")[ir]; p95 = col(tr, hr, "p95")[ir]
modf = col(tf, hf, "residuo_modelo")[im]
gmin = [minimum(m[i] for m in mods) for i in im]
gmax = [maximum(m[i] for m in mods) for i in im]

# Ficha
tk, hk = leer(joinpath(AJ, FINAL * "_ficha_octavas.csv"))
fobj = col(tk, hk, "ficha_objetivo"); fmod = col(tk, hk, "ficha_modelo")

gr()
comun = (framestyle = :box, grid = true, gridalpha = 0.1, ylims = (0, 1.0), yticks = 0:0.2:1,
         xlabel = "Frecuencia (Hz)", ylabel = "Coeficiente de absorción α",
         titlefontsize = 18, guidefontsize = 15, tickfontsize = 12, legendfontsize = 11)

xo = 1:6
p1 = plot(xo, 0.93 .* fobj; fillrange = 1.07 .* fobj, fillcolor = :gray, fillalpha = 0.18, linealpha = 0,
          label = "Rango admitido (±7 %)", title = "Ficha (Tatra, E-600)", legend = :bottomright,
          xticks = (xo, string.([125, 250, 500, 1000, 2000, 4000])), xlims = (0.75, 6.25), comun...)
plot!(p1, xo, fobj; color = :black, linewidth = 2, marker = :circle, markersize = 4,
      markerstrokewidth = 0, label = "Ficha del fabricante")
plot!(p1, xo, fmod; color = :firebrick, linewidth = 2, linestyle = :dash, marker = :rect, markersize = 4,
      markerstrokecolor = :black, markerstrokewidth = 0.5, label = "Modelo (cara de fábrica)")

x = 1:length(bandas)
oct = findall(b -> b in (125, 250, 500, 1000, 2000, 4000), bandas)
p2 = plot(; title = "Aula 016 por tercios", legend = :topright,
          xticks = (oct, string.(bandas[oct])), xlims = (0.5, length(bandas) + 0.5), comun...)
vspan!(p2, [findfirst(==(500), bandas) - 0.5, findfirst(==(630), bandas) + 0.5]; color = :purple,
       alpha = 0.08, label = "Ventana del T30")
plot!(p2, x, p05; fillrange = p95, fillcolor = :gray, fillalpha = 0.18, linealpha = 0,
      label = "Residuo: IC 5–95 %")
plot!(p2, x, gmin; fillrange = gmax, fillcolor = :firebrick, fillalpha = 0.15, linealpha = 0,
      label = "Cuatro geometrías finalistas")
plot!(p2, x, res; color = :black, linewidth = 2, marker = :circle, markersize = 4,
      markerstrokewidth = 0, label = "Residuo (Fitzroy–Kuttruff)")
plot!(p2, x, modf; color = :firebrick, linewidth = 2, linestyle = :dash, marker = :rect, markersize = 4,
      markerstrokecolor = :black, markerstrokewidth = 0.5, label = "Modelo (caso final)")

fig = plot(p1, p2; layout = (1, 2), size = (1100, 460), left_margin = 6Plots.mm,
           bottom_margin = 6Plots.mm, top_margin = 2Plots.mm)
savefig(fig, SALIDA)
println("Residuo: ", ult, "  finalistas: ", length(casos))
println("tol 250 Hz = ", round((p95[4] - p05[4]) / 2, digits = 3), "  modelo 500 Hz = ", modf[7])
println("Figura en ", SALIDA)
