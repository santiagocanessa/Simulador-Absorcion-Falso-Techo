# AbsorcionPlots.jl: gráficas GLMakie de resultados ya calculados (en ventanas aparte de la GUI).
# Lee: resultados de compute_alpha o los CSV del optimizador.

module AbsorcionPlots

using GLMakie
using DelimitedFiles

export plot_alpha, plot_bands, plot_resultado, plot_compare, plot_fit_case, mostrar

const BAND_TICKS = ([31.5, 63, 125, 250, 500, 1000, 2000, 4000],
                    ["31.5", "63", "125", "250", "500", "1k", "2k", "4k"])

mostrar(fig) = display(GLMakie.Screen(), fig)

function _ax_alpha(pos, res)
    ax = Axis(pos, xlabel = "Frecuencia (Hz)", ylabel = "Coeficiente de absorción α",
              title = "Modelo Biot-JCAL — " * res.title)
    GLMakie.ylims!(ax, 0, 1)
    GLMakie.xlims!(ax, first(res.f), last(res.f))
    return ax
end

function _ax_bands(pos, res)
    ax = Axis(pos, xlabel = "Frecuencia central de banda (Hz)",
              ylabel = "Coeficiente de absorción α",
              title = "Bandas de 1/3 de octava — " * res.title,
              xscale = log10, xticks = BAND_TICKS)
    GLMakie.ylims!(ax, 0, 1)
    return ax
end

function plot_alpha(res)
    fig = Figure(size = (900, 550))
    ax = _ax_alpha(fig[1, 1], res)
    lines!(ax, res.f, res.alpha; color = :crimson, linewidth = 2)
    return fig
end

function plot_bands(res)
    fig = Figure(size = (800, 500))
    ax = _ax_bands(fig[1, 1], res)
    scatterlines!(ax, res.fb, res.ab; color = :crimson, linewidth = 2.5, markersize = 9)
    return fig
end

# Las dos gráficas en una sola figura
function plot_resultado(res)
    fig = Figure(size = (1500, 550))
    ax1 = _ax_alpha(fig[1, 1], res)
    lines!(ax1, res.f, res.alpha; color = :crimson, linewidth = 2)
    ax2 = _ax_bands(fig[1, 2], res)
    scatterlines!(ax2, res.fb, res.ab; color = :crimson, linewidth = 2.5, markersize = 9)
    return fig
end

# Compara varios resultados: plot_compare(["A" => resA, "B" => resB])
function plot_compare(lista; bandas = true)
    fig = Figure(size = (1000, 560))
    ax = Axis(fig[1, 1], xlabel = bandas ? "Frecuencia central de banda (Hz)" : "Frecuencia (Hz)",
              ylabel = "Coeficiente de absorción α", title = "Comparación",
              xscale = bandas ? log10 : identity,
              xticks = bandas ? BAND_TICKS : Makie.automatic)
    GLMakie.ylims!(ax, 0, 1)
    for (lab, r) in lista
        if bandas
            scatterlines!(ax, r.fb, r.ab; label = lab, linewidth = 2.5, markersize = 8)
        else
            lines!(ax, r.f, r.alpha; label = lab, linewidth = 2)
        end
    end
    axislegend(ax; position = :rb)
    return fig
end

# Dibuja un *_octavas.csv del optimizador
function plot_fit_case(path::AbstractString)
    M = readdlm(path, ',', skipstart = 1)
    fc = Float64.(M[:, 1]); x = 1:length(fc)
    col(j) = Float64.(M[:, j])
    ticks = (collect(x), string.(round.(Int, fc)))

    fig = Figure(size = (1400, 560))
    ax1 = Axis(fig[1, 1], title = "Aula: modelo vs residuo objetivo",
               xlabel = "Banda de octava (Hz)", ylabel = "α", xticks = ticks)
    GLMakie.ylims!(ax1, 0, 1)
    scatterlines!(ax1, x, col(2); label = "residuo objetivo", color = :black,
                  linewidth = 3, markersize = 12)
    scatterlines!(ax1, x, col(3); label = "ponderada", color = :crimson, linewidth = 2)
    scatterlines!(ax1, x, col(4); label = "aula pequeña", color = :orange, linestyle = :dash)
    scatterlines!(ax1, x, col(5); label = "aula grande", color = :goldenrod, linestyle = :dash)
    scatterlines!(ax1, x, col(6); label = "Paris", color = :steelblue, linestyle = :dot)
    scatterlines!(ax1, x, col(7); label = "normal", color = :gray, linestyle = :dot)
    axislegend(ax1; position = :rb)

    ax2 = Axis(fig[1, 2], title = "Ficha ISO 354: modelo vs objetivo",
               xlabel = "Banda de octava (Hz)", ylabel = "α", xticks = ticks)
    GLMakie.ylims!(ax2, 0, 1)
    scatterlines!(ax2, x, col(9); label = "objetivo (ficha)", color = :black,
                  linewidth = 3, markersize = 12)
    scatterlines!(ax2, x, col(8); label = "modelo", color = :crimson, linewidth = 2)
    axislegend(ax2; position = :rb)
    Label(fig[0, :], basename(path), fontsize = 14)
    return fig
end

end
