# diagramas.jl: diagramas y esquemas de la documentación técnica como SVG con texto real y clases CSS.
# Lo incluye make.jl antes de makedocs. Escribe docs/src/assets/diagramas/*.svg (se regeneran en cada construcción, no van a git);
# después de makedocs, incrustar() mete cada SVG en el HTML para que use la fuente y los colores (claro/oscuro) de la página.
module Diagramas

const DIR = joinpath(@__DIR__, "src", "assets", "diagramas")

include("diagramas/motor.jl")
include("diagramas/flujos.jl")
include("diagramas/esquemas.jl")

const FIGURAS = [flujo_global, cara_areas_esq, cara_codigo, reaccion_esq, forjado_esq, cortes_esq,
                 compute_alpha_flujo, celda_cavac_esq, floquet_esq, cache_cavac, mc_residuo_flujo,
                 predict_flujo, multiarranque, plan_flujo, ciclo_fem, supervisor, fem_flujo, gui_hilos,
                 validacion_niveles, flujo_uso, cadena_modelo]

function generar()
    mkpath(DIR)
    for f in FIGURAS
        F = f()
        write(joinpath(DIR, F.nombre * ".svg"), svg(F))
    end
end

# Sustituye <img src=".../assets/diagramas/X.svg" ...> por el SVG en todos los HTML de build/
function incrustar(build)
    re = r"<img src=\"[^\"]*assets/diagramas/([\w-]+)\.svg\"[^>]*>"
    for (dir, _, fs) in walkdir(build), f in fs
        endswith(f, ".html") || continue
        p = joinpath(dir, f)
        html = read(p, String)
        occursin(re, html) || continue
        html = replace(html, re => function (m)
            nombre = match(re, m)[1]
            s = read(joinpath(build, "assets", "diagramas", nombre * ".svg"), String)
            w = match(r"width=\"([\d.]+)\"", s)[1]
            replace(s, r"width=\"[\d.]+\" height=\"[\d.]+\"" => "style=\"max-width:$(w)px\""; count = 1)
        end)
        write(p, html)
    end
end

end
