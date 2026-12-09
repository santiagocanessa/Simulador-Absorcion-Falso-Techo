# fem_octavas.jl: figuras y tabla de la validación FEM por bandas de octava.
# Lee: la carpeta fit_results_<plan> con los resultados del FEM. Escribe: figuras PNG/PDF en esa carpeta.

module FemOctavas

using DelimitedFiles
using Printf
ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")    # sin ventana: solo archivos
using Plots
using Plots.PlotMeasures

# Paleta Okabe-Ito (se distingue con daltonismo y en gris)
const COL_RES = RGB(0.35, 0.35, 0.35)          # residuo del aula
const COL_RAP = RGB(0 / 255, 114 / 255, 178 / 255)   # modelo rápido
const COL_FEM = RGB(213 / 255, 94 / 255, 0 / 255)    # FEM
const COL_LOC = RGB(0 / 255, 158 / 255, 115 / 255)   # columnas independientes
const COL_T30 = RGB(0.55, 0.35, 0.75)          # ventana del T30

const T30_LO, T30_HI = 500.0, 630.0
const TERCIOS = [250, 315, 400, 500, 630, 800, 1000, 1250, 1600, 2000]

# Media aritmética de la curva fina en cada tercio de octava
# fc 2^(-1/6) <= f < fc 2^(1/6), como en el simulador; solo los tercios cubiertos por el barrido con al menos 3 puntos
function tercios_medios(f, a)
    fc = Float64[]
    am = Float64[]
    for c in TERCIOS
        lo, hi = c * 2^(-1 / 6), c * 2^(1 / 6)
        (lo >= minimum(f) && hi <= maximum(f)) || continue
        idx = findall(x -> lo <= x < hi, f)
        length(idx) >= 3 || continue
        push!(fc, c)
        push!(am, sum(a[idx]) / length(idx))
    end
    return fc, am
end

function estilo!()
    default(; framestyle = :box, grid = true, gridalpha = 0.25, gridlinewidth = 0.5,
            dpi = 300, fontfamily = "Computer Modern",
            titlefontsize = 11, guidefontsize = 10, tickfontsize = 9, legendfontsize = 8,
            foreground_color_legend = nothing,
            background_color_legend = RGBA(1, 1, 1, 0.9),
            left_margin = 4mm, right_margin = 4mm, top_margin = 2mm, bottom_margin = 3mm)
end

function leer_tabla(path)
    isfile(path) || error("No existe $path")
    raw, hdr = readdlm(path, ','; header = true)
    nombres = [strip(string(h)) for h in vec(hdr)]
    return raw, Dict(String(n) => i for (i, n) in enumerate(nombres))
end

entero(x) = Int(round(Float64(x)))

function leer_resumen(fit_dir)
    path = joinpath(fit_dir, "fem", "fem_resumen.csv")
    isfile(path) || error("No existe $path (ejecuta antes fem.jl --fit ...)")
    M, ix = leer_tabla(path)
    filas = NamedTuple[]
    for r in 1:size(M, 1)
        push!(filas, (caso = String(M[r, ix["caso"]]),
                      fc = entero(M[r, ix["fc_Hz"]]),
                      residuo = Float64(M[r, ix["residuo"]]),
                      fit = Float64(M[r, ix["aula_fit"]]),
                      fem = Float64(M[r, ix["aula_fem"]]),
                      loc = Float64(M[r, ix["aula_local_fem"]]),
                      parcial = entero(M[r, ix["banda_parcial"]]) == 1))
    end
    return filas
end

function leer_tol(fit_dir)
    d = Dict{Tuple{String,Int},Float64}()
    path = joinpath(fit_dir, "bandas_detalle.csv")
    isfile(path) || return d
    M, ix = leer_tabla(path)
    for r in 1:size(M, 1)
        d[(String(M[r, ix["caso"]]), entero(M[r, ix["fc"]]))] = Float64(M[r, ix["tol"]])
    end
    return d
end

function leer_slugs(fit_dir)
    path = joinpath(fit_dir, "fem_entrada.csv")
    isfile(path) || return Dict{String,String}()
    M, ix = leer_tabla(path)
    return Dict(String(M[r, ix["caso"]]) => String(M[r, ix["slug"]]) for r in 1:size(M, 1))
end

slug_de(c) = strip(replace(lowercase(c), r"[^a-z0-9]+" => "_"), '_')

# Bandas completas (si no hay ninguna, todas), ordenadas por frecuencia
function bandas_validas(filas)
    fs = [f for f in filas if !f.parcial]
    isempty(fs) && (fs = collect(filas))
    return sort(fs; by = f -> f.fc)
end

function guardar(p, base)
    savefig(p, base * ".png")
    try
        savefig(p, base * ".pdf")
    catch err
        @warn "No se pudo escribir el PDF de $base" exception = err
    end
end
function barras(caso, filas, tol; multi = false)
    fs = bandas_validas(filas)
    n = length(fs)
    x = collect(1:n)
    w = 0.2
    res = [f.residuo for f in fs]
    rap = [f.fit for f in fs]
    fem = [f.fem for f in fs]
    loc = [f.loc for f in fs]
    tl = [get(tol, (caso, f.fc), 0.0) for f in fs]
    ymax = maximum(vcat(res .+ tl, rap, fem, loc))
    titulo = "Absorción del aula por bandas de octava" * (multi ? " — " * caso : "")

    p = plot(; title = titulo, xlabel = "Banda de octava [Hz]",
             ylabel = "Coeficiente de absorción α", ylims = (0, 1.25 * ymax),
             xlims = (0.4, n + 0.6), xticks = (x, string.([f.fc for f in fs])),
             legend = :outerbottom, legend_columns = 2, size = (900, 460))

    series = [("Residuo del aula" * (any(>(0), tl) ? " ± tolerancia" : ""), res, COL_RES),
              ("Modelo rápido (cavidad acoplada)", rap, COL_RAP),
              ("FEM de celda completa", fem, COL_FEM),
              ("Columnas independientes (mismo Zs)", loc, COL_LOC)]
    for (k, (lab, v, col)) in enumerate(series)
        off = (k - 2.5) * w
        if k == 1 && any(>(0), tl)
            bar!(p, x .+ off, v; bar_width = w, label = lab, color = col,
                 linewidth = 0, yerror = tl)
        else
            bar!(p, x .+ off, v; bar_width = w, label = lab, color = col, linewidth = 0)
        end
        arriba = v .+ (k == 1 ? tl : zeros(n)) .+ 0.03 * ymax
        annotate!(p, x .+ off, arriba,
                  [Plots.text(@sprintf("%.2f", y), 7, :center) for y in v])
    end
    return p
end

function curvas(caso, dir_caso, filas; multi = false)
    path = joinpath(dir_caso, "fem_results.csv")
    isfile(path) || return nothing
    M, ix = leer_tabla(path)

    # Columnas nuevas (promedio de aula) o antiguas (celda a theta = 0); con las antiguas la curva no es comparable con las medias por banda
    nuevo = haskey(ix, "alpha_aula_fem")
    kf = nuevo ? "alpha_aula_fem" : "alpha_fem_celda"
    kl = haskey(ix, "alpha_aula_local") ? "alpha_aula_local" : "alpha_promedio_ponderado"
    nuevo || @warn "fem_results.csv sin columnas de aula: la curva FEM es la de theta = 0 y no es comparable con las medias por banda" caso

    f = Float64.(M[:, ix["f_Hz"]])
    afem = Float64.(M[:, ix[kf]])
    aloc = Float64.(M[:, ix[kl]])
    fs = bandas_validas(filas)
    fcs = [r.fc for r in fs]
    ymax = min(1.05, 1.15 * maximum(vcat(afem, aloc, [r.residuo for r in fs])))
    titulo = "Curva fina del FEM y medias por banda" * (multi ? " — " * caso : "")

    p = plot(; title = titulo, xlabel = "Frecuencia [Hz]", ylabel = "Coeficiente de absorción α",
             xscale = :log10, ylims = (0, ymax), size = (900, 520),
             xticks = (fcs, string.(fcs)),
             xlims = (minimum(fcs) / sqrt(2) * 0.97, maximum(fcs) * sqrt(2) * 1.03),
             legend = :outerbottom, legend_columns = 2)   # con 3 se cortaba la última

    # Fondo: bandas de octava alternas y ventana del T30
    for (i, r) in enumerate(fs)
        iseven(i) && vspan!(p, [r.fc / sqrt(2), r.fc * sqrt(2)]; color = :gray,
                            alpha = 0.07, label = "")
    end
    vspan!(p, [T30_LO, T30_HI]; color = COL_T30, alpha = 0.18,
           label = "Ventana del T30 (500–630 Hz)")

    # Curvas finas
    plot!(p, f, afem; label = nuevo ? "FEM de celda completa (promedio de aula)" :
                                      "FEM de celda completa (θ = 0)",
          color = COL_FEM, lw = 1.8)
    plot!(p, f, aloc; label = "Columnas independientes (mismo Zs)", color = COL_LOC,
          lw = 1.4, ls = :dash)

    # Por banda: residuo con su tolerancia (caja) y medias de modelo rápido y FEM
    tol = leer_tol(dirname(dirname(dir_caso)))
    primero = true
    for r in fs
        lo, hi = r.fc / sqrt(2), r.fc * sqrt(2)
        t = get(tol, (caso, r.fc), 0.0)
        if t > 0
            plot!(p, Shape([lo, hi, hi, lo], [r.residuo - t, r.residuo - t,
                                              r.residuo + t, r.residuo + t]);
                  color = COL_RES, fillalpha = 0.22, linewidth = 0,
                  label = primero ? "Tolerancia del residuo" : "")
        end
        plot!(p, [lo, hi], [r.residuo, r.residuo]; color = COL_RES, lw = 4,
              label = primero ? "Residuo del aula" : "")
        plot!(p, [lo, hi], [r.fit, r.fit]; color = COL_RAP, lw = 4,
              label = primero ? "Media de banda: modelo rápido" : "")
        plot!(p, [lo, hi], [r.fem, r.fem]; color = COL_FEM, lw = 4, ls = :dot,
              label = primero ? "Media de banda: FEM" : "")
        primero = false
    end
    return p
end

function resumen_global(todas, tol, out)
    for fc in (250, 500, 1000)
        fs = [f for f in todas if f.fc == fc && !f.parcial]
        isempty(fs) && continue
        n = length(fs)
        x = collect(1:n)
        w = 0.26
        tl = [get(tol, (f.caso, fc), 0.0) for f in fs]
        p = plot(; title = "Error en la banda de $fc Hz respecto al residuo del aula",
                 ylabel = "Δα", legend = :outerbottom, legend_columns = 3,
                 xticks = (x, [first(f.caso, 30) for f in fs]), xrotation = 55,
                 size = (max(900, 90n + 400), 560), bottom_margin = 22mm)
        maximum(tl) > 0 && hspan!(p, [-maximum(tl), maximum(tl)]; color = COL_RES,
                                  alpha = 0.15, label = "± tolerancia del residuo")
        bar!(p, x .- w, [f.fit - f.residuo for f in fs]; bar_width = w,
             label = "Modelo rápido − residuo", color = COL_RAP, linewidth = 0)
        bar!(p, x, [f.fem - f.residuo for f in fs]; bar_width = w,
             label = "FEM − residuo", color = COL_FEM, linewidth = 0)
        bar!(p, x .+ w, [f.fem - f.fit for f in fs]; bar_width = w,
             label = "FEM − modelo rápido", color = :gray55, linewidth = 0)
        hline!(p, [0.0]; color = :black, lw = 0.8, label = "")
        guardar(p, joinpath(out, "resumen_$(fc)Hz"))
    end
end

sgn(x) = x < 0 ? "\$-" * @sprintf("%.4f", -x) * "\$" : @sprintf("+%.4f", x)

function tabla_latex(caso, filas, out, slug)
    fs = bandas_validas(filas)
    path = joinpath(out, slug * "_tabla.tex")
    open(path, "w") do io
        println(io, "% Generado por fem_octavas.jl — caso: ", caso)
        println(io, "\\begin{tabular}{lccccccc}")
        println(io, "\\hline")
        println(io, "Banda [Hz] & Residuo & FEM & FEM \$-\$ residuo & Error rel. & ",
                "Modelo rápido & FEM \$-\$ rápido \\\\")
        println(io, "\\hline")
        for f in fs
            d = f.fem - f.residuo
            rel = 100 * abs(d) / f.residuo
            println(io, join([string(f.fc), @sprintf("%.4f", f.residuo),
                              @sprintf("%.4f", f.fem), sgn(d),
                              @sprintf("%.1f", rel) * "\\,\\%",
                              @sprintf("%.4f", f.fit), sgn(f.fem - f.fit)], " & "), " \\\\")
        end
        println(io, "\\hline")
        println(io, "\\end{tabular}")
    end
    return path
end

function graficar(fit_dir::AbstractString)
    estilo!()
    todas = leer_resumen(fit_dir)
    isempty(todas) && error("fem_resumen.csv está vacío")
    tol = leer_tol(fit_dir)
    slugs = leer_slugs(fit_dir)
    out = joinpath(fit_dir, "fem", "octavas")
    mkpath(out)
    casos = unique([f.caso for f in todas])
    multi = length(casos) > 1

    for c in casos
        filas = sort([f for f in todas if f.caso == c]; by = f -> f.fc)
        slug = get(slugs, c, slug_de(c))

        pb = barras(c, filas, tol; multi = multi)
        guardar(pb, joinpath(out, slug * "_octavas"))

        pc = curvas(c, joinpath(fit_dir, "fem", slug), filas; multi = multi)
        if pc !== nothing
            guardar(pc, joinpath(out, slug * "_curvas"))
            pv = plot(pb, pc; layout = (2, 1), size = (900, 900))
            guardar(pv, joinpath(out, slug * "_validacion"))
        end

        tabla_latex(c, filas, out, slug)
        println("  «", c, "» → ", slug, "_octavas / _curvas / _validacion / _tabla.tex")
    end
    resumen_global(todas, tol, out)
    println("Figuras y tablas en ", out)
    return out
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) && error("Uso: julia fem_octavas.jl <carpeta fit_results_xxx>")
    FemOctavas.graficar(ARGS[1])
end
