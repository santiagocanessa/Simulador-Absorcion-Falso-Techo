# make.jl: genera la documentación HTML del simulador con Documenter (portada, ejemplos, guía de uso y documentación técnica).
# Lee docs/src/*.md y src/AbsorcionCore.jl (los ejemplos y las figuras de la portada se calculan al generar);
# escribe docs/src/assets/{galeria,graficas,diagramas}/ y docs/build/ (abrir build/index.html). En GitHub Actions además publica en gh-pages.
using Documenter, CairoMakie

# Los ejemplos usan el núcleo del simulador tal cual
include(joinpath(@__DIR__, "..", "src", "AbsorcionCore.jl"))
CairoMakie.activate!(type = "png", px_per_unit = 2)

# Figuras de la portada; el código del primer cálculo que muestra index.md debe ser el que se ejecuta
include(joinpath(@__DIR__, "galeria.jl"))
Galeria.generar()
occursin(Galeria.PRIMER, replace(read(joinpath(@__DIR__, "src", "index.md"), String), "\r\n" => "\n")) ||
    error("El código del primer cálculo de index.md no coincide con Galeria.PRIMER (docs/galeria.jl)")

# Gráficas (CairoMakie) y diagramas (SVG) de la documentación técnica
include(joinpath(@__DIR__, "graficas.jl"))
Graficas.generar()
include(joinpath(@__DIR__, "diagramas.jl"))
Diagramas.generar()

capitulos(dir) = sort([joinpath(dir, f) for f in readdir(joinpath(@__DIR__, "src", dir)) if endswith(f, ".md")])

mathjax = MathJax3(Dict(
    :loader => Dict("load" => ["[tex]/textmacros", "[tex]/mathtools"]),
    :tex => Dict(
        "inlineMath" => [["\$", "\$"], ["\\(", "\\)"]],   # Documenter escribe las fórmulas en línea entre $
        "tags" => "none",
        "packages" => Dict("[+]" => ["textmacros", "mathtools"]),   # se añaden a los de serie (configmacros incluido)
        "macros" => Dict(
            "RE" => "\\operatorname{Re}", "IM" => "\\operatorname{Im}", "diag" => "\\operatorname{diag}",
            "dd" => "\\,\\mathrm{d}", "ii" => "\\mathrm{i}", "bm" => ["\\boldsymbol{#1}", 1]))))

makedocs(
    sitename = "Simulador de absorción",
    authors  = "Santiago Martín Canessa",
    format   = Documenter.HTML(
        prettyurls = false,                  # se abre con doble clic, sin servidor, y funciona igual en GitHub Pages
        lang       = "es",
        mathengine = mathjax,
        assets     = ["assets/estilo.css"],
        collapselevel = 1,
        size_threshold = nothing,
        repolink   = "https://github.com/santiagocanessa/Simulador-Absorcion-Falso-Techo",
        edit_link  = nothing,
        inventory_version = "1.0",
        footer = "Simulador de absorción de un falso techo poroso · TFG de Santiago Martín Canessa"),
    pages = [
        "Inicio" => "index.md",
        "Ejemplos" => "ejemplos.md",
        "Guía de uso" => capitulos("guia"),
        "Documentación técnica" => capitulos("tecnica"),
    ],
    remotes = nothing,
    checkdocs = :none,
    warnonly = [:cross_references, :missing_docs],
)

# Los diagramas van dentro del HTML: así usan la fuente y los colores (claro u oscuro) de la página
Diagramas.incrustar(joinpath(@__DIR__, "build"))

# Solo en GitHub Actions: publica docs/build en la rama gh-pages (sin carpetas de versión)
if get(ENV, "GITHUB_ACTIONS", "") == "true"
    deploydocs(repo = "github.com/santiagocanessa/Simulador-Absorcion-Falso-Techo.git",
               devbranch = "main", versions = nothing, push_preview = false)
end
