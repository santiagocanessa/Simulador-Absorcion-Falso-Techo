# graficas.jl: gráficas de la documentación técnica (pesos angulares, aire, JCAL, impedancia de la cara, perfil del plenum).
# Lo incluye make.jl después de AbsorcionCore. Lee Datos/materiales/aulas.json; escribe docs/src/assets/graficas/*.png (no van a git).
module Graficas

using Main.AbsorcionCore, CairoMakie, Printf

const DIR = joinpath(@__DIR__, "src", "assets", "graficas")
const AULAS = normpath(joinpath(@__DIR__, "..", "Datos", "materiales", "aulas.json"))
const AZUL, ROJO, VERDE, GRIS = Makie.RGBf(0.12, 0.37, 0.66), Makie.RGBf(0.75, 0.22, 0.17), Makie.RGBf(0.18, 0.55, 0.34), Makie.RGBf(0.42, 0.45, 0.50)
const TERCIOS = [100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000, 5000]
const TICKS = ([125, 250, 500, 1000, 2000, 4000], ["125", "250", "500", "1k", "2k", "4k"])

# Marcas con coma decimal y los decimales justos para distinguirlas
function coma(vs)
    d = findfirst(d -> all(v -> abs(round(v; digits = d) - v) < 1e-9 * max(1, abs(v)), vs), 0:6)
    d = d === nothing ? 6 : d - 1
    [replace(@sprintf("%.*f", d, v), "." => ",") for v in vs]
end
tema() = Theme(fontsize = 15, Axis = (ytickformat = coma, xgridcolor = (:black, 0.07), ygridcolor = (:black, 0.07),
                                       topspinevisible = false, rightspinevisible = false),
               Legend = (framecolor = (:black, 0.15), labelsize = 14))
S(x) = subscript(x)
guardar(nombre, fig) = save(joinpath(DIR, nombre * ".png"), fig; px_per_unit = 2)

# ---------------------------------------------------------------- capítulo 2: pesos angulares
# Histogramas del trazado de rayos del aula 016 (densidad por grado, bins de 2°)
const RAYOS_500 = [0.00049, 0.00137, 0.00225, 0.00306, 0.00381, 0.00515, 0.00585, 0.00756, 0.00675, 0.00871, 0.00958,
    0.01050, 0.01091, 0.01231, 0.01297, 0.01410, 0.01440, 0.01507, 0.01534, 0.01608, 0.01598, 0.01778, 0.01589, 0.01776,
    0.01603, 0.01624, 0.01895, 0.01852, 0.01837, 0.01682, 0.01767, 0.01441, 0.01543, 0.01403, 0.01416, 0.01387, 0.01139,
    0.01072, 0.00943, 0.00856, 0.00766, 0.00685, 0.00408, 0.00236, 0.00078]
const RAYOS_1000 = [0.00074, 0.00093, 0.00188, 0.00337, 0.00458, 0.00484, 0.00587, 0.00684, 0.00833, 0.00788, 0.00792,
    0.00950, 0.00972, 0.01114, 0.01231, 0.01308, 0.01355, 0.01535, 0.01509, 0.01468, 0.01544, 0.01638, 0.01774, 0.01899,
    0.01762, 0.01617, 0.01683, 0.01928, 0.01673, 0.01840, 0.01578, 0.01624, 0.01436, 0.01594, 0.01450, 0.01395, 0.01379,
    0.01248, 0.01035, 0.00893, 0.00744, 0.00593, 0.00490, 0.00379, 0.00049]

function pesos_angulares()
    fig = Figure(size = (760, 420))
    ax = Axis(fig[1, 1]; xlabel = "ángulo de incidencia en el techo θ (°)", ylabel = "densidad (1/°)",
              xticks = 0:15:90, limits = ((0, 90), (0, 0.052)))
    barplot!(ax, 1:2:89, RAYOS_500; width = 2, gap = 0, color = (GRIS, 0.22), strokecolor = (GRIS, 0.5), strokewidth = 0.6,
             label = "trazado de rayos, 500 Hz (ventana del T₃₀)")
    lines!(ax, 1:2:89, RAYOS_1000; color = VERDE, linewidth = 1.6, label = "trazado de rayos, 1000 Hz")
    th = range(0, 78; length = 200)
    paris = sind.(th) .* cosd.(th) ./ (sind(78)^2 / 2) .* (pi / 180)
    lines!(ax, [th; 78; 78], [paris; paris[end]; 0]; color = AZUL, linewidth = 2.6, label = "Paris, sin θ cos θ en [0°, 78°]")
    tg = range(30, 53; length = 120)
    gauss = exp.(-(tg .- 45) .^ 2 ./ (2 * 16^2)) ./ 20.743
    lines!(ax, [30; tg; 53], [0; gauss; 0]; color = ROJO, linewidth = 2.2, linestyle = :dash,
           label = "gaussiano antiguo: θ₀ = 45°, σ = 16°, [30°, 53°]")
    Legend(fig[2, 1], ax; orientation = :horizontal, nbanks = 2, framevisible = false, tellheight = true)
    guardar("pesos_angulares", fig)
end

# ---------------------------------------------------------------- capítulo 3: absorción del aire
function iso9613(f, T_C, hr, P)
    T, T0, T01, p0 = T_C + 273.15, 293.15, 273.16, 101325.0
    h = hr * (p0 * 10^(-6.8346 * (T01 / T)^1.261 + 4.6151) / p0) / (P / p0)
    frO = (P / p0) * (24 + 4.04e4 * h * (0.02 + h) / (0.391 + h))
    frN = (P / p0) * (T / T0)^(-0.5) * (9 + 280h * exp(-4.17 * ((T / T0)^(-1 / 3) - 1)))
    8.686f^2 * (1.84e-11 * (P / p0)^(-1) * (T / T0)^0.5 +
                (T / T0)^(-5 / 2) * (0.01275 * exp(-2239.1 / T) / (frO + f^2 / frO) + 0.1068 * exp(-3352 / T) / (frN + f^2 / frN)))
end

# Datos de aire y volumen de cada aula del catálogo (sin dependencias de JSON)
function aulas()
    txt = read(AULAS, String)
    out = NamedTuple[]
    for m in eachmatch(r"\{[^{}]*?\"HR\":\s*([\d.]+)[^{}]*?\"P\":\s*([\d.]+)[^{}]*?\"T_C\":\s*([\d.]+)[^{}]*?\"nombre\":\s*\"([^\"]+)\"[^{}]*?\"V\":\s*([\d.]+)"s, txt)
        push!(out, (nombre = m[4], hr = parse(Float64, m[1]), P = parse(Float64, m[2]), T = parse(Float64, m[3]), V = parse(Float64, m[5])))
    end
    out
end

function aire()
    fig = Figure(size = (760, 380))
    ax = Axis(fig[1, 1]; xscale = log10, xticks = TICKS, xlabel = "frecuencia (Hz)",
              ylabel = rich("A", S("aire"), " = 4mV (m²)"), limits = ((90, 5600), (0, nothing)))
    for (a, c) in zip(aulas(), (AZUL, ROJO))
        A = [4 * iso9613(f, a.T, a.hr, a.P) / 4.343 * a.V for f in TERCIOS]
        scatterlines!(ax, TERCIOS, A; color = c, markersize = 7, linewidth = 2,
                      label = replace("$(a.nombre): V = $(round(a.V; digits = 1)) m³, $(a.T) °C, HR $(Int(a.hr)) %", "." => ","))
    end
    axislegend(ax; position = :lt)
    guardar("aire", fig)
end

# ---------------------------------------------------------------- capítulo 4: fluido equivalente JCAL
function jcal()
    p = default_params()
    air = air_properties(21.5, 93700.0)
    f = exp10.(range(log10(20), log10(10000); length = 300))
    om = 2pi .* f
    rho = AbsorcionCore.jcal_rho(om, p.sigma, p.phi, p.alpha, p.lambda * 1e-6, air)
    K = AbsorcionCore.jcal_K(om, p.phi, p.k0p * 1e-10, p.lamp * 1e-6, air)
    fig = Figure(size = (760, 380))
    ax1 = Axis(fig[1, 1]; xscale = log10, xlabel = "frecuencia (Hz)", ylabel = rich("φ ρ", S("eq"), " / ρ₀"), title = "densidad efectiva", yscale = log10,
               xticks = ([20, 100, 1000, 10000], ["20", "100", "1k", "10k"]))
    lines!(ax1, f, real.(rho) .* p.phi ./ air.rho0; color = AZUL, linewidth = 2.2, label = "Re")
    lines!(ax1, f, -imag.(rho) .* p.phi ./ air.rho0; color = ROJO, linewidth = 2.2, linestyle = :dash, label = "−Im")
    hlines!(ax1, [p.alpha]; color = GRIS, linestyle = :dot)
    text!(ax1, 25, p.alpha; text = "α∞", align = (:left, :top), color = GRIS, fontsize = 13)
    axislegend(ax1; position = :rt)
    ax2 = Axis(fig[1, 2]; xscale = log10, xlabel = "frecuencia (Hz)", ylabel = rich("φ K", S("eq"), " / P₀"), title = "módulo de compresibilidad",
               xticks = ([20, 100, 1000, 10000], ["20", "100", "1k", "10k"]))
    lines!(ax2, f, real.(K) .* p.phi ./ air.P0; color = AZUL, linewidth = 2.2, label = "Re")
    lines!(ax2, f, imag.(K) .* p.phi ./ air.P0; color = ROJO, linewidth = 2.2, linestyle = :dash, label = "Im")
    hlines!(ax2, [1.0, air.gamma]; color = GRIS, linestyle = :dot)
    text!(ax2, 25, 1.0; text = "isotermo", align = (:left, :bottom), color = GRIS, fontsize = 13)
    text!(ax2, 9000, air.gamma; text = "adiabático (γ)", align = (:right, :bottom), color = GRIS, fontsize = 13)
    axislegend(ax2; position = :rc)
    guardar("jcal", fig)
end

# ---------------------------------------------------------------- capítulo 5: impedancia de la cara de fábrica
function cara_zf()
    air = air_properties(21.5, 93700.0)
    c = cara_areas(0.60, 22e-6, 2.0e-3, 0.0634, air)
    eq = cara_equivalente(c)
    z0 = air.rho0 * air.c0
    f = exp10.(range(log10(20), log10(40000); length = 400))
    ze = [cara_impedance(c, 2pi * x) / z0 for x in f]
    zq = [film_impedance(eq.Rf, eq.ms, 2pi * x, :paralelo) / z0 for x in f]
    fc = eq.Rf / (2pi * eq.ms)
    fv = 4c.eta / (c.b^2 * c.rho0) / (2pi)
    fig = Figure(size = (760, 440))
    ax = Axis(fig[1, 1]; xscale = log10, xlabel = "frecuencia (Hz)", ylabel = rich("Z", S("f"), " / ρ₀c₀"), limits = ((20, 40000), (0, 4.7)),
              xticks = ([31.5, 125, 500, 2000, 8000, 31500], ["31,5", "125", "500", "2k", "8k", "31,5k"]))
    vspan!(ax, 100, 5000; color = (:gold, 0.10))
    text!(ax, 330, 4.6; text = "rango de interés 100–5000 Hz", align = (:center, :top), color = GRIS, fontsize = 13)
    lines!(ax, f, real.(ze); color = AZUL, linewidth = 2.4, label = rich("Re Z", S("f"), ", exacta (Stinson)"))
    lines!(ax, f, real.(zq); color = AZUL, linewidth = 1.6, linestyle = :dash, label = rich("Re Z", S("f"), ", equivalente R", S("f"), " ‖ iωm", S("s")))
    lines!(ax, f, imag.(ze); color = ROJO, linewidth = 2.4, label = rich("Im Z", S("f"), ", exacta (Stinson)"))
    lines!(ax, f, imag.(zq); color = ROJO, linewidth = 1.6, linestyle = :dash, label = rich("Im Z", S("f"), ", equivalente"))
    hlines!(ax, [eq.Rf / z0]; color = GRIS, linestyle = :dot)
    text!(ax, 25, eq.Rf / z0; text = rich("R", S("f"), " / ρ₀c₀ = $(replace(string(round(eq.Rf / z0; digits = 2)), "." => ","))  (meseta)"),
          align = (:left, :bottom), color = GRIS, fontsize = 13)
    for (x, t) in ((fc, rich("f", S("c"), " ≈ $(replace(string(round(fc / 1000; digits = 1)), "." => ",")) kHz")),
                   (fv, rich("f", S("v"), " ≈ $(replace(string(round(fv / 1000; digits = 1)), "." => ",")) kHz, |s| = 1")))
        vlines!(ax, [x]; color = GRIS, linestyle = :dashdot)
        text!(ax, x > 10000 ? x / 1.06 : x * 1.06, 3.3; text = t, align = (x > 10000 ? :right : :left, :center), color = GRIS, fontsize = 13)
    end
    text!(ax, 130, 1.25; text = rich("piel arrastrada:\nZ", S("f"), " ≈ iωm", S("s")), align = (:center, :center), color = GRIS, fontsize = 13)
    text!(ax, 7000, 2.15; text = rich("piel quieta:\nZ", S("f"), " → R", S("f")), align = (:center, :center), color = GRIS, fontsize = 13)
    Legend(fig[2, 1], ax; orientation = :horizontal, nbanks = 2, framevisible = false)
    guardar("cara_zf", fig)
end

# ---------------------------------------------------------------- capítulo 6: perfil del plenum
function hipsometrica()
    fv, f2, d2, dA = 0.15, 0.50, 0.50, 0.86
    fig = Figure(size = (760, 380))
    # (a) planta de un módulo, áreas a escala
    axa = Axis(fig[1, 1]; aspect = DataAspect(), title = "(a) planta de un módulo", titlesize = 15)
    hidedecorations!(axa); hidespines!(axa)
    ab, at = sqrt(1 - fv), sqrt(1 - fv - f2)
    cuadro(l) = Point2f[(-l / 2, -l / 2), (l / 2, -l / 2), (l / 2, l / 2), (-l / 2, l / 2)]
    poly!(axa, cuadro(1); color = Makie.RGBf(0.65, 0.68, 0.71), strokecolor = :black, strokewidth = 1)
    poly!(axa, cuadro(ab); color = Makie.RGBf(0.85, 0.87, 0.89), strokecolor = :black, strokewidth = 0.8)
    poly!(axa, cuadro(at); color = Makie.RGBf(0.89, 0.93, 0.98), strokecolor = :black, strokewidth = 0.8)
    for s in ((1, 1), (1, -1), (-1, 1), (-1, -1))
        lines!(axa, [s[1] * ab / 2, s[1] * at / 2], [s[2] * ab / 2, s[2] * at / 2]; color = GRIS, linewidth = 0.8)
    end
    text!(axa, 0, 0; text = rich("1 − f", S("v"), " − f₂\na d", S("A")), align = (:center, :center), fontsize = 13)
    text!(axa, 0, (ab + at) / 4; text = "f₂: paredes", align = (:center, :center), fontsize = 13)
    text!(axa, 0, -0.56; text = rich("borde oscuro: f", S("v"), ", nervios a d₂"), align = (:center, :top), fontsize = 13)
    # (b) curva hipsométrica
    axb = Axis(fig[1, 2]; xlabel = "fracción de área acumulada A", ylabel = "profundidad d (m)",
               title = "(b) curva hipsométrica del plenum", titlesize = 15, xtickformat = coma, limits = ((0, 1), (0.4, 0.92)))
    A = range(fv, fv + f2; length = 120)
    real_ = d2 .+ (dA - d2) .* (sqrt(1 - fv) .- sqrt.(1 .- A)) ./ (sqrt(1 - fv) - sqrt(1 - fv - f2))
    lines!(axb, [0; A; 1], [d2; real_; dA]; color = :black, linewidth = 2.6, label = "casetón real, ec. (6.11)")
    lines!(axb, [fv, fv + f2], [d2, dA]; color = AZUL, linewidth = 2, linestyle = :dash, label = "rampa, p = 1")
    lines!(axb, A, d2 .+ (dA - d2) .* (1 .- (1 .- (A .- fv) ./ f2) .^ 2); color = ROJO, linewidth = 2, linestyle = :dot,
           label = ":fit, p = 2")
    vlines!(axb, [fv, fv + f2]; color = GRIS, linestyle = :dot)
    for (x, t) in ((fv / 2, rich("f", S("v"))), (fv + f2 / 2, "f₂"), ((1 + fv + f2) / 2, rich("1 − f", S("v"), " − f₂")))
        text!(axb, x, 0.43; text = t, align = (:center, :center), fontsize = 13, color = GRIS)
    end
    axislegend(axb; position = :rc)
    colsize!(fig.layout, 1, Relative(0.36))
    guardar("hipsometrica", fig)
end

function generar()
    mkpath(DIR)
    with_theme(tema()) do
        pesos_angulares(); aire(); jcal(); cara_zf(); hipsometrica()
    end
end

end
