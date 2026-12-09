# galeria.jl: figuras de la portada (primer cálculo y miniaturas de la galería de ejemplos), calculadas con AbsorcionCore.
# Lo incluye make.jl antes de makedocs. Escribe docs/src/assets/galeria/*.png (se regeneran en cada construcción, no van a git).
module Galeria

using Main.AbsorcionCore, CairoMakie

const DIR = joinpath(@__DIR__, "src", "assets", "galeria")
const BASE = merge(default_params(), (sim_mode = "Logaritmica", fmin = 50.0, nPun = 12.0))
const TICKS = ([125, 250, 500, 1000, 2000, 4000], ["125", "250", "500", "1k", "2k", "4k"])

# Código del primer cálculo de la portada: index.md lo muestra tal cual (make.jl comprueba que coincide)
const PRIMER = """
p = merge(default_params(),
          (sim_mode = "Logaritmica", fmin = 50.0, nPun = 12.0))
r = compute_alpha(p)   # placa de 15 mm sobre el forjado

fig = Figure(size = (560, 340))
ax = Axis(fig[1, 1]; xscale = log10,
          xticks = [125, 250, 500, 1000, 2000, 4000],
          xlabel = "Frecuencia (Hz)", ylabel = "α")
lines!(ax, r.f, r.alpha; color = :gray60, label = "α(f)")
scatterlines!(ax, r.fb, r.ab; color = :black,
              label = "tercios de octava")
axislegend(ax; position = :rb)
fig"""

# Miniatura: una curva por caso, sin leyenda (el pie de la tarjeta explica los casos)
function miniatura(nombre, curvas; ylabel = "α", limites = (0, 1))
    fig = Figure(size = (420, 250), fontsize = 13, figure_padding = 6)
    ax = Axis(fig[1, 1]; xscale = log10, xticks = TICKS, ylabel, limits = (nothing, limites),
              xgridvisible = false)
    for (x, y) in curvas
        scatterlines!(ax, x, y; markersize = 5)
    end
    save(joinpath(DIR, nombre * ".png"), fig)
end

bandas(p) = (r = compute_alpha(p); (r.fb, r.ab))

function generar()
    mkpath(DIR)
    fig = include_string(@__MODULE__, PRIMER)
    save(joinpath(DIR, "primer_calculo.png"), fig)

    miniatura("plenum", [bandas(merge(BASE, (d_air = d, fv = 0.0, f2 = 0.0))) for d in (200.0, 500.0, 846.0)])
    miniatura("forjado", [bandas(merge(BASE, (fv = 0.0, f2 = 0.0))), bandas(BASE)])
    miniatura("incidencia", [bandas(merge(BASE, (incidence = i,))) for i in (:normal, :ponderada, :difusa)])
    miniatura("pelicula", [bandas(merge(BASE, (Rf = 0.0, ms = 0.0))),
                           bandas(merge(BASE, (Rf = 0.0, ms = 150.0, film_par = 0.0))),
                           bandas(merge(BASE, (Rf = 400.0, ms = 150.0, film_par = 1.0)))])
    miniatura("cavidad", [bandas(BASE), bandas(merge(BASE, (cav_on = 1.0, cav_Lp = 400.0)))])

    # cara por áreas: |Zf|/(rho0 c0) de la cara de fábrica y de la repintada
    air = air_properties(20.0, 101325.0)
    f = exp10.(range(log10(100), log10(5000); length = 60))
    z0 = air.rho0 * air.c0
    caras = (cara_areas(0.60, 22.6e-6, 2.0e-3, 0.0634, air),
             cara_areas(0.60 * 0.189, 22.6e-6, 2.0e-3 + 0.146 / 1400, 0.0634 + 0.146, air))
    miniatura("cara", [(f, abs.(cara_impedance.(Ref(c), 2pi .* f)) ./ z0) for c in caras];
              ylabel = "|Z_f| / ρ₀c₀", limites = (0, nothing))
    return nothing
end

end
