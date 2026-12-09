# figura_fichas.jl: figura del TFG con las fichas ISO 354 (Tatra y feinFresko) y el rango admitido del ajuste.
# Lee: Datos/materiales/fichas.json. Escribe: Documentos Latex/TFG/Imagenes/fichas_tecnicas.pdf

using Plots, JSON3

const RAIZ   = normpath(joinpath(@__DIR__, "..", ".."))
const SALIDA = normpath(joinpath(RAIZ, "..", "Documentos Latex", "TFG", "Imagenes", "fichas_tecnicas.pdf"))

fichas = JSON3.read(read(joinpath(RAIZ, "Datos", "materiales", "fichas.json"), String))
tatra  = Float64.(fichas[findfirst(f -> f["producto"] == "Tatra", fichas)]["alpha"])
therma = Float64.(fichas[findfirst(f -> f["producto"] == "Thermatex", fichas)]["alpha"])

bandas = ["125", "250", "500", "1000", "2000", "4000"]
x = 1:6
amin = 0.8 .* min.(tatra, therma)          # rango admitido: envolvente +-20 %
amax = 1.2 .* max.(tatra, therma)
amed = (tatra .+ therma) ./ 2

gr()
comun = (framestyle = :box, grid = true, gridalpha = 0.1, ylims = (0, 1.05),
         xticks = (x, bandas), xlims = (0.75, 6.25), yticks = 0:0.2:1,
         xlabel = "Frecuencia (Hz)", ylabel = "αₚ", legend = :bottomright,
         titlefontsize = 18, guidefontsize = 15, tickfontsize = 12, legendfontsize = 12)

p1 = plot(x, amin; fillrange = amax, fillcolor = :gray, fillalpha = 0.18, linealpha = 0,
          label = "Rango admitido (±20 %)", title = "Etapas 1 y 2", comun...)
plot!(p1, x, amed; color = :gray45, linestyle = :dot, linewidth = 1.5, label = "Objetivo (media)")
plot!(p1, x, tatra; color = :black, linewidth = 2, marker = :circle, markersize = 4,
      markerstrokewidth = 0, label = "Armstrong Tatra")
plot!(p1, x, therma; color = :firebrick, linewidth = 2, linestyle = :dash, marker = :rect,
      markersize = 4, markerstrokecolor = :black, markerstrokewidth = 0.5,
      label = "AMF Thermatex feinFresko")

p2 = plot(x, 0.93 .* tatra; fillrange = 1.07 .* tatra, fillcolor = :gray, fillalpha = 0.18,
          linealpha = 0, label = "Rango admitido (±7 %)", title = "Etapa 3", comun...)
plot!(p2, x, tatra; color = :black, linewidth = 2, marker = :circle, markersize = 4,
      markerstrokewidth = 0, label = "Armstrong Tatra")

fig = plot(p1, p2; layout = (1, 2), size = (1100, 460), left_margin = 5Plots.mm,
           bottom_margin = 6Plots.mm, top_margin = 2Plots.mm)
savefig(fig, SALIDA)
println("Figura en ", SALIDA)
