# fem_config.jl: dependencias, configuración (FemConfig), argumentos de línea de comandos e impedancia de la capa.
# Lo incluye fem.jl. Las opciones de línea de comandos están en FLAG_ARGS, FLOAT_ARGS, INT_ARGS, STR_ARGS y LIST_ARGS.

using Gridap
using GridapGmsh
using Gmsh
using LinearAlgebra
using SparseArrays
using DelimitedFiles
using Printf
using Base.Threads
using Gridap.Geometry: get_grid, get_node_coordinates, get_cell_node_ids
using Gridap.CellData: Integrand

# Configuración

Base.@kwdef struct FemConfig
    # Geometría del plenum [m]
    Lp::Float64 = 1.00
    dA::Float64 = 0.80
    d2::Float64 = 0.45
    fv::Float64 = 0.35
    f2::Float64 = 0.30
    curvep::Float64 = 2.0
    n_curve::Int = 16

    # Losa (capa local en serie)
    h_fibra::Float64 = 15e-3
    Rf::Float64 = 400.0      # Rayl
    ms::Float64 = 0.09       # kg/m^2 (masa añadida, además de la placa si la hay)

    # Aire
    rho0::Float64 = 1.2
    c0::Float64 = 343.0

    # FEM
    order::Int = 2
    mesh_h::Float64 = 0.012

    # Barrido
    fmin::Float64 = 100.0
    fmax::Float64 = 1000.0
    df::Float64 = 2.0

    # Impedancia externa JCAL/Biot (capa local)
    zs_file::String = ""

    # Forma de la curva d2 -> dA:
    #   "power": d2 + (dA-d2) s^p
    #   "fit"  : d2 + (dA-d2) (1-(1-s)^p)
    curve_form::String = "power"

    # Placa flexible (viga 2D, flexión cilíndrica)
    plate_on::Bool = false
    E::Float64 = 20.0e6           # Pa
    nu::Float64 = 0.15
    eta::Float64 = 0.03          # factor de pérdidas estructural
    rho_plate::Float64 = 250.0   # kg/m^3
    h_plate::Float64 = 15e-3     # m
    n_modes::Int = 40
    bc_left::String = "clamped"       # ss | clamped | free
    bc_right::String = "clamped"

    # Promedio angular gaussiano
    aula_on::Bool = false
    th0::Float64 = 45.0
    sth::Float64 = 16.0
    thmin::Float64 = 30.0
    thmax_small::Float64 = 53.0
    thmax_large::Float64 = 68.0
    n_ang::Int = 6
    simetrizar::Bool = true       # calcula +theta y -theta (el fondo escalonado no es simétrico)
    paris::Bool = false           # true: promedio de Paris (sin 2theta, 0-78 grados) como el objetivo del caso final
    paris_thmax::Float64 = 78.0
    peso_sen2t::Bool = false      # true si alpha_weighted de tu código multiplica por sin(2*theta)
    dloss::Float64 = 0.0          # pérdidas del aire del plenum: k -> k(1 - i dloss), como CavAc (fem_entrada: dloss)
    salto_serie::Bool = false     # true: reducir un _layer.csv al salto en serie (antiguo) en vez de la capa exacta
    fgrid::String = "lin"         # lin | log
    n_oct::Int = 24

    # Celda completa 2Lp: perfil espejado y condición de Bloch en las paredes laterales
    mirror::Bool = false

    # Panel dentro de la boca del plenum
    panel_x0::Float64 = 0.0
    panel_len::Float64 = 0.0     # 0: hasta el final de la celda
    outside::String = "rigid"    # fuera del panel: rigid | local

    # Lado del aula
    rad::String = "none"         # none | floquet
    n_harm::Int = 64             # armónicos de Floquet: m = -n_harm:n_harm
    thetas::Vector{Float64} = [0.0]   # grados
    top::Int = 0                          # 0 = todos los casos; N = los N mejores
    rank::String = "suma"                 # suma | aula | ficha | perdida
    bandas::Vector{Float64} = [250.0, 500.0]
    todas::Bool = false                   # true: barrido amplio en vez de solo `bandas`
    octavas::Bool = true                  # llamar a fem_octavas.jl al final

    # Gráficos (fem_visual.jl, necesita CairoMakie)
    anim_f::Float64 = 500.0
    anim_theta::Float64 = 0.0
    anim_frames::Int = 48
    anim_fmt::String = "mp4"      # mp4 | gif

    # Salida
    outdir::String = "fem_results"
    dump::Bool = false

    # Modo ajuste
    fit_dir::String = ""
    case_filter::String = ""
end

const FLOAT_ARGS = Dict(
    "--Lp" => :Lp, "--dA" => :dA, "--d2" => :d2, "--fv" => :fv,
    "--f2" => :f2, "--curvep" => :curvep, "--h_fibra" => :h_fibra,
    "--Rf" => :Rf, "--ms" => :ms, "--rho0" => :rho0, "--c0" => :c0,
    "--mesh_h" => :mesh_h, "--fmin" => :fmin, "--fmax" => :fmax,
    "--df" => :df,
    "--E" => :E, "--nu" => :nu, "--eta" => :eta, "--rho_plate" => :rho_plate,
    "--h_plate" => :h_plate, "--panel_x0" => :panel_x0, "--panel_len" => :panel_len,
    "--th0" => :th0, "--sth" => :sth, "--thmin" => :thmin,
    "--thmax_small" => :thmax_small, "--thmax_large" => :thmax_large,
    "--anim_f" => :anim_f, "--anim_theta" => :anim_theta,
    "--dloss" => :dloss,
)
const INT_ARGS = Dict("--order" => :order, "--n_curve" => :n_curve,
    "--n_modes" => :n_modes, "--n_harm" => :n_harm, "--top" => :top,
    "--anim_frames" => :anim_frames, "--n_oct" => :n_oct)

const STR_ARGS = Dict("--zs" => :zs_file, "--outdir" => :outdir,
    "--curveform" => :curve_form, "--fit" => :fit_dir, "--caso" => :case_filter,
    "--bc_left" => :bc_left, "--bc_right" => :bc_right, "--rad" => :rad,
    "--outside" => :outside, "--rank" => :rank, "--anim_fmt" => :anim_fmt,
    "--fgrid" => :fgrid)
const LIST_ARGS = Dict("--thetas" => :thetas, "--bandas" => :bandas)
const FLAG_ARGS = Dict("--selftest" => :selftest, "--convergence" => :convergence,
    "--plate" => :plate, "--dump" => :dump, "--aula" => :aula,
    "--sin2t" => :sin2t, "--nosim" => :nosim, "--todas" => :todas,
    "--sinoctavas" => :sinoct, "--meshpng" => :meshpng, "--anim" => :anim,
    "--mirror" => :mirror, "--salto_serie" => :salto_serie, "--paris" => :paris)

function parse_args(cfg::FemConfig, args)
    vals = Dict{Symbol,Any}(n => getfield(cfg, n) for n in fieldnames(FemConfig))
    flags = Set{Symbol}()

    i = 1
    while i <= length(args)
        arg = args[i]
        if haskey(FLAG_ARGS, arg)
            fl = FLAG_ARGS[arg]
            if fl === :plate
                vals[:plate_on] = true
            elseif fl === :dump
                vals[:dump] = true
            elseif fl === :aula
                vals[:aula_on] = true
            elseif fl === :sin2t
                vals[:peso_sen2t] = true
            elseif fl === :todas
                vals[:todas] = true
            elseif fl === :sinoct
                vals[:octavas] = false
            elseif fl === :nosim
                vals[:simetrizar] = false
            elseif fl === :mirror
                vals[:mirror] = true
            elseif fl === :salto_serie
                vals[:salto_serie] = true
            elseif fl === :paris
                vals[:paris] = true
            else
                push!(flags, fl)
            end
            i += 1
        elseif haskey(FLOAT_ARGS, arg) && i < length(args)
            vals[FLOAT_ARGS[arg]] = parse(Float64, args[i+1])
            i += 2
        elseif haskey(INT_ARGS, arg) && i < length(args)
            vals[INT_ARGS[arg]] = parse(Int, args[i+1])
            i += 2
        elseif haskey(STR_ARGS, arg) && i < length(args)
            vals[STR_ARGS[arg]] = String(args[i+1])
            i += 2
        elseif haskey(LIST_ARGS, arg) && i < length(args)
            vals[LIST_ARGS[arg]] = [parse(Float64, strip(s)) for s in split(args[i+1], ',')]
            i += 2
        else
            @warn "Argumento no reconocido o sin valor: $arg"
            i += 1
        end
    end
    # el ángulo 0 siempre está (referencia y columnas heredadas)
    vals[:thetas] = sort(unique(vcat(0.0, Float64.(vals[:thetas]))))

    return FemConfig(; vals...), flags
end

function with_cfg(cfg::FemConfig; kw...)
    vals = Dict{Symbol,Any}(n => getfield(cfg, n) for n in fieldnames(FemConfig))
    for (k, v) in kw
        vals[k] = v
    end
    return FemConfig(; vals...)
end

# Ancho de la celda computacional: Lp (media celda) o 2Lp (celda completa, --mirror)
Lcell(cfg::FemConfig) = cfg.mirror ? 2cfg.Lp : cfg.Lp

panel_len(cfg::FemConfig) = cfg.panel_len > 0 ? cfg.panel_len : Lcell(cfg) - cfg.panel_x0
panel_extent(cfg::FemConfig) = (cfg.panel_x0, cfg.panel_x0 + panel_len(cfg))
has_libre(cfg::FemConfig) = cfg.panel_x0 > 1e-9 || panel_extent(cfg)[2] < Lcell(cfg) - 1e-9
plate_D(cfg::FemConfig) = cfg.E * cfg.h_plate^3 / (12 * (1 - cfg.nu^2))

function validate_cfg(cfg::FemConfig)
    cfg.rank in ("suma", "aula", "ficha", "perdida") || error("--rank: suma | aula | ficha | perdida")
    cfg.fv + cfg.f2 < 1 || error("Es necesario fv + f2 < 1")
    cfg.outside in ("rigid", "local") || error("--outside: rigid | local")
    cfg.rad in ("none", "floquet", "auto") || error("--rad: none | floquet | auto")
    cfg.fgrid in ("lin", "log") || error("--fgrid: lin | log")
    cfg.thmin < min(cfg.thmax_small, cfg.thmax_large) || error("thmin < thmax")
    cfg.anim_fmt in ("mp4", "gif") || error("--anim_fmt: mp4 | gif")
    abs(cfg.anim_theta) < 89.0 || error("--anim_theta: |theta| < 89 grados")
    cfg.anim_frames >= 2 || error("--anim_frames >= 2")
    for bc in (cfg.bc_left, cfg.bc_right)
        bc in ("ss", "clamped", "free") || error("bc: ss | clamped | free")
    end
    xa, xb = panel_extent(cfg)
    (xa >= 0 && xb <= Lcell(cfg) + 1e-9 && xb > xa) || error("Panel fuera de la celda")
    cfg.mirror && cfg.rad == "none" && error("--mirror requiere --rad floquet")
    all(abs.(cfg.thetas) .< 89.0) || error("--thetas: |theta| < 89 grados")
    cfg.n_modes >= 1 || error("n_modes >= 1")
    return nothing
end

# Impedancia de la capa local

# Capa local en serie: Zs = Rf + i w ms. Con --plate la placa pone su masa y rigidez aparte (placa pura: --Rf 0 --ms 0). Zs = (P - p) / v hacia la cavidad

function surface_impedance(f::Float64, cfg::FemConfig)
    return ComplexF64(cfg.Rf + im * 2 * pi * f * cfg.ms)
end

# Admite dos formatos:
#   _zs.csv: f_Hz, Re_Zs, Im_Zs (salto de impedancia ya calculado)
#   _layer.csv: f_Hz, Re_rho, Im_rho, Re_K, Im_K, h_m, Rf_Rayl, ms_kgm2[, Re_Zf, Im_Zf] (capa exacta del ajuste),
#   que aquí se reduce a un salto en serie Zs = 2i Zc tan(kc h/2) + Zf, sin la rama en paralelo.
#   Sin Re_Zf se usa Zf = Rf + i w ms.
function load_zs_table(path::String)
    isfile(path) || error("No existe el archivo de impedancia: $path")
    raw, hdr = readdlm(path, ','; header=true)
    cols = [strip(string(h)) for h in vec(hdr)]
    f = Float64.(raw[:, 1])
    if "Re_rho" in cols
        col(n) = Float64.(raw[:, findfirst(==(n), cols)])
        rhol  = ComplexF64.(col("Re_rho"), col("Im_rho"))
        K  = ComplexF64.(col("Re_K"), col("Im_K"))
        h  = col("h_m")
        Zf = "Re_Zf" in cols ? ComplexF64.(col("Re_Zf"), col("Im_Zf")) :
                               ComplexF64.(col("Rf_Rayl"), 2pi .* f .* col("ms_kgm2"))
        z = map(eachindex(f)) do i
            omega  = 2pi * f[i]
            Zc = sqrt(rhol[i] * K[i])
            kc = omega * sqrt(rhol[i] / K[i])
            imag(kc) > 0 && (kc = -kc)
            ComplexF64(2im * Zc * tan(kc * h[i] / 2) + Zf[i])
        end
        @info "Capa exacta convertida a salto de impedancia (red en T sin rama paralelo)" path
    else
        z = ComplexF64.(Float64.(raw[:, 2]), Float64.(raw[:, 3]))
    end
    perm = sortperm(f)
    return f[perm], z[perm]
end

# Capa exacta de un _layer.csv (rho, K, h, Zf) por frecuencia; nothing si no es una capa.
# La usa solve_frequency_capa (Floquet, sin placa, panel en toda la celda); el salto en serie
# pierde la rama en paralelo, que con acoplamiento lateral cambia alfa en 0,05-0,12.
function load_layer_table(path::String)
    isfile(path) || return nothing
    raw, hdr = readdlm(path, ','; header=true)
    cols = [strip(string(h)) for h in vec(hdr)]
    "Re_rho" in cols || return nothing
    col(n) = Float64.(raw[:, findfirst(==(n), cols)])
    f = Float64.(raw[:, 1])
    Zf = "Re_Zf" in cols ? ComplexF64.(col("Re_Zf"), col("Im_Zf")) :
                           ComplexF64.(col("Rf_Rayl"), 2pi .* f .* col("ms_kgm2"))
    perm = sortperm(f)
    return (f = f[perm], rho = ComplexF64.(col("Re_rho"), col("Im_rho"))[perm],
            K = ComplexF64.(col("Re_K"), col("Im_K"))[perm], h = col("h_m")[perm], Zf = Zf[perm])
end

# Capa en la frecuencia f (interpolación lineal, como surface_impedance)
function layer_at(L, f::Float64)
    ft = L.f
    f <= ft[1] && return (rho = L.rho[1], K = L.K[1], h = L.h[1], Zf = L.Zf[1])
    f >= ft[end] && return (rho = L.rho[end], K = L.K[end], h = L.h[end], Zf = L.Zf[end])
    i = searchsortedfirst(ft, f)
    t = (f - ft[i-1]) / (ft[i] - ft[i-1])
    li(v) = (1 - t) * v[i-1] + t * v[i]
    return (rho = li(L.rho), K = li(L.K), h = li(L.h), Zf = li(L.Zf))
end

function surface_impedance(f::Float64, cfg::FemConfig,
                           table::Union{Nothing,Tuple{Vector{Float64},Vector{ComplexF64}}})
    table === nothing && return surface_impedance(f, cfg)
    ft, zt = table

    f <= ft[1] && return zt[1]
    f >= ft[end] && return zt[end]

    idx = searchsortedfirst(ft, f)
    f0, f1 = ft[idx-1], ft[idx]
    z0, z1 = zt[idx-1], zt[idx]
    t = (f - f0) / (f1 - f0)
    return (1 - t) * z0 + t * z1
end
