# gui/ajuste_fem.jl: páginas "Optimizador" (lanzar y editar planes), "Resultados del ajuste" y "Validación FEM".
# Lee y escribe: Resultados/Optimizador/planes/*.json, Resultados/Optimizador/ajustes/fit_results_<plan>/ y Resultados/Fit/
# Lee los residuos de Resultados/MonteCarloTecho/. Carga ajuste.jl solo cuando hace falta.

const AJUSTE        = Ref{Any}(nothing)
const OPT_PLANES    = String[]          # predefinidos + guardados (JSON)
const FEM_LISTOS    = String[]
const PL_GUARDADOS  = String[]          # solo los JSON
const RESID         = String[]          # carpetas de MonteCarloTecho con CSV de residuo

const OPT_ROOT = joinpath(ROOT, "Resultados", "Optimizador")
const OPT_RES  = joinpath(OPT_ROOT, "ajustes")           # fit_results_*/

function refrescar_planes!()
    A = AJUSTE[]
    empty!(OPT_PLANES); empty!(FEM_LISTOS); empty!(PL_GUARDADOS)
    append!(OPT_PLANES, string.(Base.invokelatest(A.lista_planes)))
    append!(PL_GUARDADOS, string.(Base.invokelatest(A.planes_guardados)))
    for p in OPT_PLANES
        Base.invokelatest(A.fem_listo, Symbol(p)) && push!(FEM_LISTOS, p)
    end
end
const ULT_REFRESCO = Ref(0.0)
function refrescar_si_toca!(cada = 3.0)      # evita releer el disco en cada fotograma
    time() - ULT_REFRESCO[] > cada || return
    ULT_REFRESCO[] = time()
    AJUSTE[] === nothing || refrescar_planes!()
end
# Subcarpetas de root (MonteCarloTecho_<fecha>) con algún CSV de residuo, la más reciente primero
function carpetas_mc(root::AbstractString)
    isdir(root) || return String[]
    out = String[]
    for d in sort(readdir(root); rev = true)
        p = joinpath(root, d)
        isdir(p) || continue
        hay = any(any(f -> occursin("residuo", lowercase(f)) && endswith(lowercase(f), ".csv"), fs)
                  for (_, _, fs) in walkdir(p))
        hay && push!(out, d)
    end
    return out
end

# Releer la lista conservando las selecciones por nombre (si aparece una carpeta, los índices cambian)
function refrescar_resid!()
    viejo = copy(RESID)
    root = String(strip(buf_str(MC_BUF[])))
    nuevo = carpetas_mc(root)
    isempty(nuevo) && (nuevo = string.(Base.invokelatest(AJUSTE[].residuos_disponibles)))
    empty!(RESID); append!(RESID, nuevo)
    remap(s) = (s > 2 && s - 2 <= length(viejo)) ?
        (k = findfirst(==(viejo[s - 2]), RESID); k === nothing ? 1 : 2 + k) : s
    for cu in PL_CASOS
        cu.w["res.sel"][] = remap(cu.w["res.sel"][])
    end
    g = RES_GLOBAL[]
    if 1 <= g <= length(viejo)
        k = findfirst(==(viejo[g]), RESID)
        RES_GLOBAL[] = k === nothing ? 1 : k
    end
    RES_GLOBAL[] = clamp(RES_GLOBAL[], 1, max(1, length(RESID)))
end
function init_ajuste!()
    AJUSTE[] = cargar("ajuste.jl", :Ajuste)
    refrescar_planes!(); refrescar_resid!()
end

function pedir_carga!(para)
    tarjeta("cargar_opt", "Hay que cargar el optimizador") do
        gris_ajustado("Esta página usa el código del optimizador (src/ajuste.jl y fit_joint_v12.jl). " *
                      "Se carga solo la primera vez que se necesita; tarda unos segundos.")
        CImGui.Spacing()
        btn_accion(ic(:play) * "Cargar optimizador"; w = 260, h = 38) &&
            tarea("Cargando optimizador"; hilo = false, then = _ -> init_ajuste!()) do
                cargar("ajuste.jl", :Ajuste)
            end
        CImGui.Spacing()
        texto_gris("Después podrás $para.")
    end
end

carpetas_ajuste() = isdir(OPT_RES) ?
    sort(filter(d -> startswith(d, "fit_results") && isdir(joinpath(OPT_RES, d)), readdir(OPT_RES))) :
    String[]

# Lista para un combo: nunca vacía (un combo sin elementos puede fallar)
no_vacia(v) = isempty(v) ? ["(ninguno)"] : v

# Editor de planes: modelo de datos

mutable struct CasoUI
    uid::Int
    w::Dict{String,Any}          # widgets (buffers, Ref{Bool}, Ref{Int}, listas)
end

const UID = Ref(0)

# (clave, símbolo, descripción): parámetros del material/geometría, mismo orden que PSPACE
const PARAMS_PLAN = [   # (no PARAMS: ese nombre es el Ref de parámetros de la sesión, en main.jl)
    ("sigma", "σ",      "Resistividad al flujo [Pa·s/m²]"),
    ("phi",   "φ",      "Porosidad"),
    ("alpha", "α∞",     "Tortuosidad"),
    ("cL",    "cL",     "Factor de Λ: Λ = cL·√(8ηα∞/(σφ))"),
    ("rL",    "rL",     "Cociente Λ'/Λ"),
    ("rK",    "rK",     "Factor de k0': k0' = rK·η/σ"),
    ("Rf",    "Rf",     "Resistencia de la película del aula [Rayl]"),
    ("th0",   "θ₀",     "Centro de la ponderación angular [°]"),
    ("sth",   "σθ",     "Anchura de la ponderación angular [°]"),
    ("thmin", "θmín",   "Ángulo mínimo [°]"),
    ("ms",    "ms",     "Masa superficial de la pintura [kg/m²] (0.09 = 90 g/m²)"),
    ("dA",    "dA",     "Profundidad máxima del plenum [m]"),
    ("f2",    "f₂",     "Fracción de área en la zona curva"),
    ("d2",    "d₂",     "Plenum a nivel de nervio [m]"),
    ("E",     "E",      "Módulo de Young del marco [Pa]"),
    ("fv",    "fv",     "Fracción bajo el nervio (a d₂)"),
    ("dloss", "δ",      "Pérdidas del aire del plenum del aula"),
    ("Rf_fab", "Rf fáb.", "Cara de fábrica de la placa, solo ficha (Rf‖iωms) [Rayl]"),
    ("ms_fab", "ms fáb.", "Cara de fábrica de la placa, solo ficha [kg/m²]"),
    ("tau_f", "τ fáb.", "Cara por áreas: fracción abierta (rendijas) de fábrica"),
    ("b_f",   "b fáb.", "Cara por áreas: anchura de las rendijas [m]"),
    ("m_f",   "m piel", "Cara por áreas: masa de la piel pintada de fábrica [kg/m²]"),
    ("t_f",   "t rend.", "Cara por áreas: profundidad de las rendijas [m]"),
    ("k_tau", "kτ", "Cara por áreas: fracción de rendijas abiertas tras repintar"),
    ("k_b",   "kb", "Cara por áreas: estrechamiento de las rendijas al repintar"),
    ("dm",    "Δm", "Cara por áreas: masa añadida por la repintura [kg/m²]"),
]
const MODOS_P   = ["defecto", "libre", "fijo"]
const BASES_RNG = ["phys", "relax", "libre", "ancho", "cajaA", "cajaB", "cajaC", "cajaD",
                   "fv_libre", "f2fv", "perf", "pspace"]
const REACCIONES = ["cavity_local", "extended"]
const PERFILES   = ["curve", "ramp", "discrete"]
const RHO_MODES  = ["acoplada", "fija"]
const PELICULAS  = ["serie", "paralelo"]       # película de la cara del aula (ver film_impedance)
const CARAS      = ["pelicula", "areas"]        # modelo de la cara: película (Rf, ms) o por áreas (S.CaraAreas)
const MODOS_TOL  = ["ic90", "sigma"]
const COLS_RES   = ["eyring", "sabine", "media"]

# Textos visibles de las opciones (el valor guardado sigue siendo el de arriba)
const VER_REACC  = ["Cavidad, reacción local", "Reacción extendida"]
const VER_PERFIL = ["Curvo", "Rampa", "Escalones"]
const VER_RHO    = ["Acoplada al aire", "Fija"]
const VER_PELIC  = ["Serie (estanca)", "Paralelo (permeable)"]
const VER_CARA   = ["Película (Rf, ms)", "Por áreas (rendijas + piel)"]
const VER_TOL    = ["IC 90 % (p05–p95)", "Desviación típica"]
const VER_COL    = ["Eyring", "Sabine", "Media"]

# Ficha: 6 octavas; aula: 18 tercios (100-5k)
const BANDAS_FICHA = ["125", "250", "500", "1k", "2k", "4k"]
const BANDAS_AULA  = ["100", "125", "160", "200", "250", "315", "400", "500", "630", "800",
                      "1k", "1.25k", "1.6k", "2k", "2.5k", "3.15k", "4k", "5k"]

# (sección, clave con puntos, etiqueta, tipo, ayuda)
const ESC = [
 (1, "arranques",  "Arranques", Int, "Puntos iniciales de Nelder-Mead. Más = más robusto y más lento."),
 (1, "semilla",    "Semilla", Int, "Semilla del generador de arranques (repetibilidad)."),
 (2, "curva_p",    "Exponente de la curva, p", Float64, "Perfil «Curvo». 2 = parabólico."),
 (2, "espesor_fibra_mm", "Espesor de la fibra [mm]", Float64, "Espesor del panel poroso."),
 (3, "ficha.plenum_mm",     "Plenum del ensayo [mm]", Float64, "Cámara de aire del ensayo ISO 354 (hipótesis)."),
 (3, "ficha.borde",         "Margen inferior permitido", Float64, "Solo afecta al informe (bandas «ok»)."),
 (3, "ficha.tol",           "Tolerancia ±", Float64, "0.20 = ±20 % alrededor de la envolvente de las fichas."),
 (3, "ficha.peso_conjunto", "Peso de la ficha", Float64, "Peso de la ficha frente al aula (aula = 1)."),
 (4, "aula.desplazamiento", "Desplazamiento del residuo [tol]", Float64, "−1 = p05, +1 = p95 (en unidades de tolerancia)."),
 (4, "aula.escala_tol",     "Escala de la tolerancia", Float64, "Multiplica la tolerancia del aula."),
 (4, "aula.pico_reg",       "Penalización del pico", Float64, "Penaliza que el máximo de α caiga fuera de la ventana. 0 = sin penalización."),
 (4, "aula.pico_ventana_hz.1", "Ventana del pico: desde [Hz]", Float64, "Dónde debe estar el máximo de α."),
 (4, "aula.pico_ventana_hz.2", "Ventana del pico: hasta [Hz]", Float64, ""),
 (4, "aula.thmax.small",    "θmáx del aula pequeña [°]", Float64, "Ángulo máximo de la ponderación en el aula 016."),
]

const PLAN_DESC = Dict(
    "autotest"  => "Autocomprobación del optimizador sobre un caso sintético con solución conocida.",
    "ficha"     => "Solo la ficha ISO 354, barriendo el módulo de Young E (E-200…E-800).",
    "pelicula"  => "Ajuste con la película de pintura (Rf, ms) libre.",
    "conjunto"  => "Ajuste conjunto ficha + aula con la cara por áreas (cara de fábrica + repintura).",
    "geometria" => "Barrido de la forma del plenum (dA, d₂, fv, f₂, p) partiendo de un ajuste «conjunto».")

function gp(d, path)
    for k in split(path, '.')
        d = d isa AbstractVector ? d[parse(Int, k)] : d[String(k)]
    end
    return d
end
function sp!(d, path, v)
    ks = split(path, '.')
    for k in ks[1:end-1]
        d = d isa AbstractVector ? d[parse(Int, k)] : get!(d, String(k), Dict{String,Any}())
    end
    d isa AbstractVector ? (d[parse(Int, ks[end])] = v) : (d[String(ks[end])] = v)
end

idx_op(ops, v) = something(findfirst(==(string(v)), ops), 1)

# Diccionario de caso -> widgets
function ui_de_dict(c::AbstractDict)
    UID[] += 1
    w = Dict{String,Any}()
    w["nombre"] = nuevo_buf(string(c["nombre"]); n = 96)
    for (n, _, _) in PARAMS_PLAN
        fijo = haskey(c["fijos"], n)
        w["p.$n.modo"] = Ref(n in c["libres"] ? 2 : fijo ? 3 : 1)
        w["p.$n.val"]  = nuevo_buf(fijo ? string(c["fijos"][n]) : ""; n = 32)
        r = get(c["rangos"], n, nothing)
        w["p.$n.lo"] = nuevo_buf(r === nothing ? "" : string(r[1]); n = 32)
        w["p.$n.hi"] = nuevo_buf(r === nothing ? "" : string(r[2]); n = 32)
    end
    for (_, k, _, _, _) in ESC
        w[k] = nuevo_buf(string(gp(c, k)); n = 32)
    end
    w["rangos_base"] = Ref(idx_op(BASES_RNG, c["rangos_base"]))
    w["conj.ficha"]  = Ref("ficha" in c["conjuntos"])
    w["conj.aula"]   = Ref("aula" in c["conjuntos"])
    w["acoplado"]    = Ref(Bool(c["acoplado"]))
    w["sobre_ficha"] = Ref(Bool(get(c, "aula_sobre_ficha", false)))
    w["reaccion"]    = Ref(idx_op(REACCIONES, c["reaccion"]))
    w["perfil"]      = Ref(idx_op(PERFILES, c["perfil"]))
    w["rho_mode"]    = Ref(idx_op(RHO_MODES, c["rho_mode"]))
    w["pelicula"]    = Ref(idx_op(PELICULAS, get(c, "pelicula", "serie")))
    w["cara"]        = Ref(idx_op(CARAS, get(c, "cara", "pelicula")))
    w["ficha.envolvente"] = Ref(Bool(c["ficha"]["envolvente"]))
    w["ficha.pesos"] = [nuevo_buf(string(x); n = 16) for x in c["ficha"]["pesos_banda"]]
    w["aula.pesos"]  = [nuevo_buf(string(x); n = 16) for x in c["aula"]["pesos_banda"]]
    w["fichas"] = [(nuevo_buf(string(k); n = 48), [nuevo_buf(string(x); n = 16) for x in v])
                   for (k, v) in c["ficha"]["objetivos"]]
    r = c["aula"]["residuo"]
    manual = haskey(r, "valores") && r["valores"] !== nothing
    carp = string(get(r, "carpeta", ""))
    kcarp = isempty(carp) ? nothing : findfirst(==(carp), RESID)
    w["res.sel"] = Ref(manual ? 2 : kcarp === nothing ? 1 : 2 + kcarp)
    w["res.modo"] = Ref(idx_op(MODOS_TOL, r["modo_tol"]))
    w["res.col"]  = Ref(idx_op(COLS_RES, get(r, "columna", "eyring")))
    w["res.val"] = [nuevo_buf(manual ? string(x) : "0.3"; n = 16) for x in (manual ? r["valores"] : fill(0.3, 18))]
    w["res.tol"] = [nuevo_buf(string(x); n = 16) for x in (manual ? get(r, "tol", fill(0.05, 18)) : fill(0.05, 18))]
    w["barrido"] = [(nuevo_buf(string(k); n = 48), nuevo_buf(join(string.(v), ","); n = 128))
                    for (k, v) in c["barrido"]]
    return CasoUI(UID[], w)
end

_f(b, def = 0.0) = something(tryparse(Float64, strip(buf_str(b))), def)

# Widgets -> diccionario de caso (completo)
function dict_de_ui(cu::CasoUI)
    w = cu.w
    d = Dict{String,Any}()
    d["nombre"] = String(strip(buf_str(w["nombre"])))
    libres = String[]; fijos = Dict{String,Any}(); rangos = Dict{String,Any}()
    for (n, _, _) in PARAMS_PLAN
        m = w["p.$n.modo"][]
        m == 2 && push!(libres, n)
        if m == 3
            v = tryparse(Float64, strip(buf_str(w["p.$n.val"])))
            v === nothing || (fijos[n] = v)
        end
        lo = tryparse(Float64, strip(buf_str(w["p.$n.lo"])))
        hi = tryparse(Float64, strip(buf_str(w["p.$n.hi"])))
        (lo === nothing || hi === nothing) || (rangos[n] = [lo, hi])
    end
    d["libres"] = libres; d["fijos"] = fijos; d["rangos"] = rangos
    d["rangos_base"] = BASES_RNG[w["rangos_base"][]]
    d["conjuntos"] = String[s for (s, k) in (("ficha", "conj.ficha"), ("aula", "conj.aula")) if w[k][]]
    d["acoplado"] = w["acoplado"][]
    d["aula_sobre_ficha"] = w["sobre_ficha"][]
    d["reaccion"] = REACCIONES[w["reaccion"][]]
    d["perfil"]   = PERFILES[w["perfil"][]]
    d["rho_mode"] = RHO_MODES[w["rho_mode"][]]
    d["pelicula"] = PELICULAS[w["pelicula"][]]
    d["cara"]     = CARAS[w["cara"][]]
    d["ficha"] = Dict{String,Any}(); d["aula"] = Dict{String,Any}()
    d["aula"]["pico_ventana_hz"] = [0.0, 0.0]
    for (_, k, _, T, _) in ESC
        s = strip(buf_str(w[k]))
        v = T === Int ? something(tryparse(Int, s), 0) : something(tryparse(Float64, s), 0.0)
        sp!(d, k, v)
    end
    d["ficha"]["envolvente"] = w["ficha.envolvente"][]
    d["ficha"]["pesos_banda"] = Float64[_f(b) for b in w["ficha.pesos"]]
    d["aula"]["pesos_banda"]  = Float64[_f(b) for b in w["aula.pesos"]]
    obj = Dict{String,Any}()
    for (nb, vb) in w["fichas"]
        nm = String(strip(buf_str(nb)))
        isempty(nm) || (obj[nm] = Float64[_f(b) for b in vb])
    end
    d["ficha"]["objetivos"] = obj
    sel = clamp(w["res.sel"][], 1, 2 + length(RESID))      # por si RESID ha cambiado
    r = Dict{String,Any}("carpeta" => "", "modo_tol" => MODOS_TOL[w["res.modo"][]],
                         "columna" => COLS_RES[w["res.col"][]])
    if sel == 2
        r["valores"] = Float64[_f(b) for b in w["res.val"]]
        r["tol"]     = Float64[_f(b, 0.05) for b in w["res.tol"]]
    elseif sel > 2
        r["carpeta"] = RESID[sel - 2]
    end
    d["aula"]["residuo"] = r
    bar = Dict{String,Any}()
    for (kb, vb) in w["barrido"]
        k = String(strip(buf_str(kb)))
        vs = [tryparse(Float64, strip(x)) for x in split(buf_str(vb), ',') if !isempty(strip(x))]
        (isempty(k) || isempty(vs) || any(isnothing, vs)) || (bar[k] = Float64.(vs))
    end
    d["barrido"] = bar
    return d
end

# Estado del editor

const PL_NOMBRE = Ref(nuevo_buf("mi_plan"; n = 64))
const PL_DESC   = Ref(nuevo_buf(""; n = 256))
const PL_CASOS  = CasoUI[]
const PL_ABRIR  = Ref(1)
const PL_LANZAR = Ref(1)
const MC_BUF    = Ref(nuevo_buf(""; n = 512))
const RES_INIT  = Ref(false)
const RES_GLOBAL = Ref(1)          # carpeta de residuo elegida para aplicar a los casos (índice en RESID)
const PL_SOLO_MOD = Ref(false)     # tabla de parámetros: ocultar los que están en "defecto"

nuevo_caso!(; n = length(PL_CASOS) + 1) = begin
    c = Base.invokelatest(AJUSTE[].caso_defecto)
    c["nombre"] = "caso $n"
    cu = ui_de_dict(c)
    isempty(RESID) || (cu.w["res.sel"][] = 2 + clamp(RES_GLOBAL[], 1, length(RESID)))
    push!(PL_CASOS, cu)
end

plan_dict() = Dict{String,Any}("nombre" => String(strip(buf_str(PL_NOMBRE[]))),
                               "descripcion" => buf_str(PL_DESC[]),
                               "casos" => Any[dict_de_ui(cu) for cu in PL_CASOS])

function abrir_plan!(nombre)
    A = AJUSTE[]
    p = Base.invokelatest(A.leer_plan, nombre)
    g = get(p, "global", Dict{String,Any}())
    empty!(PL_CASOS)
    for caso in p["casos"]
        push!(PL_CASOS, ui_de_dict(Base.invokelatest(A.caso_completo, caso, g)))
    end
    PL_NOMBRE[] = nuevo_buf(nombre; n = 64)
    PL_DESC[]   = nuevo_buf(string(get(p, "descripcion", "")); n = 256)
end

function guardar_ui!()
    A = AJUSTE[]
    p = plan_dict()
    isempty(p["casos"]) && (avisar!("plan", "El plan no tiene casos."); return false)
    isempty(p["nombre"]) && (avisar!("plan", "Escribe un nombre para el plan."); return false)
    try
        nombres = Base.invokelatest(A.validar_plan, p)
        Base.invokelatest(A.guardar_plan, p["nombre"], p)
        refrescar_planes!()
        avisar!("plan", "Guardado «$(p["nombre"])»: $(length(nombres)) casos tras expandir los barridos."; tipo = :ok)
        return true
    catch e
        avisar!("plan", "No se pudo guardar: " * sprint(showerror, e))
        return false
    end
end

# Valor por defecto y rango de PSPACE (para mostrarlos como pista en la tabla)
function pspace_info()
    A = AJUSTE[]
    out = Dict{String,Tuple{Float64,Float64,Float64}}()
    try
        for t in Base.invokelatest(getfield, A, :PSPACE)
            out[string(t[1])] = (Float64(t[2]), Float64(t[3]), Float64(t[5]))
        end
    catch
    end
    return out
end
const PSPACE_INFO = Ref{Any}(nothing)
fmt_corto(x) = abs(x) >= 1e4 || (abs(x) < 1e-3 && x != 0) ? @sprintf("%.3g", x) : string(round(x; sigdigits = 4))

# Widgets de un caso

function fila_esc!(w, k, etq, tip)
    nombre, unidad = partir_unidad(etq)
    fila_param(nombre, unidad, tip) do
        CImGui.InputText("##" * k, w[k], length(w[k]))
    end
end

function fila_combo!(etq, id, items, sel, tip = "")
    fila!(); col!(); CImGui.AlignTextToFramePadding(); texto(etq); pista(tip)
    col!(); combo!(id, items, sel; w = -FLT_MIN)
    col!()
end

function fila_check!(etq, id, ref, tip = "")
    fila!(); col!(); CImGui.AlignTextToFramePadding(); texto(etq); pista(tip)
    col!(); CImGui.Checkbox(id, ref)
    col!()
end

const COLS_FORM = [("Parámetro", -3), ("Valor", 200), ("Unidad", 60)]

function tabla_params!(w)
    info = PSPACE_INFO[] === nothing ? (PSPACE_INFO[] = pspace_info()) : PSPACE_INFO[]
    CImGui.RadioButton("Todos", !PL_SOLO_MOD[]) && (PL_SOLO_MOD[] = false); CImGui.SameLine()
    CImGui.RadioButton("Solo libres y fijos", PL_SOLO_MOD[]) && (PL_SOLO_MOD[] = true)
    CImGui.SameLine(0f0, 30f0)
    nl = count(n -> w["p.$n.modo"][] == 2, first.(PARAMS_PLAN))
    nf = count(n -> w["p.$n.modo"][] == 3, first.(PARAMS_PLAN))
    insignia("$nl libres", AZUL); CImGui.SameLine(); insignia("$nf fijos", NARANJA)
    CImGui.Spacing()
    tabla("tparams", [("Parámetro", 80), ("Descripción", -4), ("Modo", 110), ("Valor fijo", 105),
                      ("Rango mín.", 105), ("Rango máx.", 105)]) do
        for (n, lab, tip) in PARAMS_PLAN
            m = w["p.$n.modo"][]
            PL_SOLO_MOD[] && m == 1 && continue
            d = get(info, n, nothing)
            fila!(); col!()
            CImGui.AlignTextToFramePadding()
            texto_color(m == 2 ? AZUL : m == 3 ? NARANJA : TEXTO_COL, lab)
            pista("Clave en el JSON: «$n»")
            col!(); CImGui.AlignTextToFramePadding(); texto_gris(tip)
            col!(); combo!("##m_$n", MODOS_P, w["p.$n.modo"]; w = -FLT_MIN)
            col!(); CImGui.BeginDisabled(m != 3)
            entrada!("##v_$n", w["p.$n.val"]; w = -FLT_MIN, pista = d === nothing ? "" : fmt_corto(d[3]))
            CImGui.EndDisabled()
            col!(); entrada!("##l_$n", w["p.$n.lo"]; w = -FLT_MIN, pista = d === nothing ? "" : fmt_corto(d[1]))
            col!(); entrada!("##h_$n", w["p.$n.hi"]; w = -FLT_MIN, pista = d === nothing ? "" : fmt_corto(d[2]))
        end
    end
    gris_ajustado("«defecto» = valor del código (en gris dentro de «Valor fijo»); «libre» = lo ajusta el optimizador; " *
                  "«fijo» = el valor que escribas. Un rango vacío usa el de la base de rangos (en gris, el rango del código).")
end

# Rejilla de valores por banda: filas (etiqueta-widget, buffers)
function tabla_bandas_plan!(id, bandas, filas; ancho_etq = 130, borrar = nothing)
    n = length(bandas)
    cols = Any[("", ancho_etq)]
    append!(cols, [(b, 0) for b in bandas])
    borrar === nothing || push!(cols, ("", 30))
    fl = CImGui.ImGuiTableFlags_RowBg | CImGui.ImGuiTableFlags_BordersOuter |
         CImGui.ImGuiTableFlags_BordersInnerV | CImGui.ImGuiTableFlags_SizingStretchSame |
         CImGui.ImGuiTableFlags_PadOuterX
    quitar = 0
    tabla(id, cols; flags = fl) do
        for (i, (etq, bufs)) in enumerate(filas)
            CImGui.PushID(i)
            fila!(); col!()
            if etq isa AbstractString
                CImGui.AlignTextToFramePadding(); texto(etq)
            else
                llenar!(); CImGui.InputText("##nm", etq, length(etq))
            end
            for j in 1:n
                col!(); llenar!(); CImGui.InputText("##c$j", bufs[j], length(bufs[j]))
            end
            if borrar !== nothing
                col!(); btn(ICONOS_OK[] ? string(ICONOS[:borrar]) : "x"; w = 26) && (quitar = i)
                pista("Quitar esta fila")
            end
            CImGui.PopID()
        end
    end
    return quitar
end

# Curvas de ficha del caso y catálogo de fichas (página "Materiales y fichas")
const FICHA_CAT_SEL = Ref(1)
function fichas_del_catalogo!(w)
    asegurar_catalogos!()
    nombres = nombres_fichas()
    CImGui.AlignTextToFramePadding(); texto("Del catálogo:"); CImGui.SameLine()
    combo!("##fcat", isempty(nombres) ? ["(catálogo vacío)"] : nombres, FICHA_CAT_SEL; w = 240)
    CImGui.SameLine()
    CImGui.BeginDisabled(isempty(nombres))
    if btn(ic(:mas) * "Añadir al caso"; w = 170)
        p = nombres[FICHA_CAT_SEL[]]
        try
            v = fichas_objetivo(fichas_dicts(), [p])[p]
            i = findfirst(f -> strip(buf_str(f[1])) == p, w["fichas"])
            fila = (nuevo_buf(p; n = 48), [nuevo_buf(string(x); n = 16) for x in v])
            i === nothing ? push!(w["fichas"], fila) : (w["fichas"][i] = fila)
            avisar!("fichas_caso", "Ficha «$p» " * (i === nothing ? "añadida" : "actualizada") * " desde el catálogo."; tipo = :ok)
        catch e
            avisar!("fichas_caso", e isa ErrorException ? e.msg : sprint(showerror, e))
        end
    end
    CImGui.EndDisabled()
    CImGui.SameLine()
    btn(ic(:mas) * "Fila vacía"; w = 130) &&
        push!(w["fichas"], (nuevo_buf("Nueva"; n = 48), [nuevo_buf("0.5"; n = 16) for _ in 1:6]))
    CImGui.SameLine()
    if btn(ic(:guardar) * "Copiar al catálogo"; w = 190)
        n = 0
        for (nb, vb) in w["fichas"]
            p = String(strip(buf_str(nb))); isempty(p) && continue
            d = Dict{String,Any}("producto" => p, "fabricante" => "", "alpha" => Any[_f(b) for b in vb],
                                 "fuente" => "Copiada desde un caso del optimizador")
            i = findfirst(==(p), nombres_fichas())
            if i === nothing
                push!(FICHAS_UI, ficha_ui(d)); n += 1
            end
        end
        avisar!("fichas_caso", n == 0 ? "Todas las curvas de este caso ya estaban en el catálogo." :
                "$n ficha(s) copiadas al catálogo. Revisa y guarda en «Materiales y fichas»."; tipo = n == 0 ? :aviso : :ok)
    end
    pista("Añade al catálogo las curvas de este caso que aún no estén (no sobrescribe las que ya existen).")
    mostrar_aviso("fichas_caso")
end

tab_forzada(t) =CASO_TAB_FORZAR[] == t ? CImGui.ImGuiTabItemFlags_SetSelected : 0

# Devuelve :dup, :del o nothing
function caso_ui!(cu::CasoUI, ci::Int)
    w = cu.w
    accion = nothing
    CImGui.PushID("caso$(cu.uid)")
    nombre = strip(buf_str(w["nombre"]))
    nl = count(n -> w["p.$n.modo"][] == 2, first.(PARAMS_PLAN))
    resumen = "$nl libres · " * join(String[s for (s, k) in (("ficha", "conj.ficha"), ("aula", "conj.aula")) if w[k][]], " + ") *
              (w["acoplado"][] ? " · cavidad acoplada" : "") * (isempty(w["barrido"]) ? "" : " · $(length(w["barrido"])) barridos")
    CImGui.SetNextItemOpen(ci == 1, CImGui.ImGuiCond_Once)
    if CImGui.CollapsingHeader("Caso $ci · $nombre      ($resumen)" * "###cab$(cu.uid)")
        CImGui.Indent(6f0)
        CImGui.AlignTextToFramePadding(); texto("Nombre del caso"); CImGui.SameLine()
        entrada!("##nombre", w["nombre"]; w = 320)
        CImGui.SameLine(0f0, 20f0)
        btn(ic(:copiar) * "Duplicar"; w = 120) && (accion = :dup)
        CImGui.SameLine(); btn(ic(:borrar) * "Eliminar"; w = 120) && (accion = :del)

        if CImGui.BeginTabBar("tabs_caso")
            if CImGui.BeginTabItem("Objetivo", C_NULL, tab_forzada("Objetivo"))
                tabla("t_obj", COLS_FORM) do
                    fila_check!("Ajustar a la ficha ISO 354", "##cf", w["conj.ficha"],
                                "Incluye en la pérdida las curvas de la ficha del fabricante.")
                    fila_check!("Ajustar al aula (residuo del techo)", "##ca", w["conj.aula"],
                                "Incluye en la pérdida el residuo de absorción medido en el aula.")
                    for (g, k, etq, T, tip) in ESC
                        g == 1 && fila_esc!(w, k, etq, tip)
                    end
                    fila_combo!("Base de rangos", "##rb", BASES_RNG, w["rangos_base"],
                                "Conjunto de rangos por defecto de los parámetros libres (definidos en fit_joint_v12.jl).")
                end
                CImGui.EndTabItem()
            end
            if CImGui.BeginTabItem("Parámetros", C_NULL, tab_forzada("Parámetros"))
                tabla_params!(w)
                CImGui.EndTabItem()
            end
            if CImGui.BeginTabItem("Modelo", C_NULL, tab_forzada("Modelo"))
                tabla("t_mod", COLS_FORM) do
                    fila_check!("Cavidad acoplada 2D en el aula", "##ac", w["acoplado"],
                                "Modelo modal 2D del plenum del aula. La geometría y θmín deben ir fijos.")
                    fila_check!("Cara del aula = fábrica + repintura", "##sf", w["sobre_ficha"],
                                "Rf y ms del aula se suman a los de la cara de fábrica (Rf_fab, ms_fab).")
                    fila_combo!("Reacción del aula", "##re", VER_REACC, w["reaccion"])
                    fila_combo!("Perfil del plenum", "##pf", VER_PERFIL, w["perfil"])
                    fila_combo!("Densidad del esqueleto", "##rh", VER_RHO, w["rho_mode"])
                    fila_combo!("Modelo de la cara vista", "##ca2", VER_CARA, w["cara"],
                                "Película: Rf y ms (y Rf_fab, ms_fab en la ficha).\n" *
                                "Por áreas: placa fisurada con rendijas (τ, b, t) y piel pintada (m); la repintura usa kτ, kb, Δm.")
                    fila_combo!("Película de pintura", "##pl", VER_PELIC, w["pelicula"],
                                "Serie: Rf + iωms, película estanca (cae como 1/f² en agudos).\n" *
                                "Paralelo: Rf‖iωms, película permeable (meseta en agudos fijada por Rf).")
                    for (g, k, etq, T, tip) in ESC
                        g == 2 && fila_esc!(w, k, etq, tip)
                    end
                end
                CImGui.EndTabItem()
            end
            if CImGui.BeginTabItem("Ficha ISO 354", C_NULL, tab_forzada("Ficha ISO 354"))
                tabla("t_ficha", COLS_FORM) do
                    for (g, k, etq, T, tip) in ESC
                        g == 3 && fila_esc!(w, k, etq, tip)
                    end
                    fila_check!("Usar la envolvente (mín–máx)", "##env", w["ficha.envolvente"],
                                "Si no, el objetivo es la media de las fichas.")
                end
                seccion("Pesos por banda")
                tabla_bandas_plan!("t_wf", BANDAS_FICHA, [("Peso", w["ficha.pesos"])])
                seccion("Curvas de ficha (α por octava)")
                q = tabla_bandas_plan!("t_fichas", BANDAS_FICHA, w["fichas"]; ancho_etq = 160, borrar = true)
                q > 0 && deleteat!(w["fichas"], q)
                fichas_del_catalogo!(w)
                CImGui.EndTabItem()
            end
            if CImGui.BeginTabItem("Aula / residuo", C_NULL, tab_forzada("Aula / residuo"))
                items = vcat(["Automático: la carpeta más reciente", "Manual: escribir los valores"], RESID)
                w["res.sel"][] = clamp(w["res.sel"][], 1, length(items))   # RESID puede haber cambiado
                tabla("t_aula", COLS_FORM) do
                    fila_combo!("Residuo objetivo", "##rs", items, w["res.sel"],
                                "Carpeta de Resultados/MonteCarloTecho de la que se lee el residuo.")
                    if w["res.sel"][] > 2
                        fila_combo!("Tolerancia", "##rm", VER_TOL, w["res.modo"])
                        fila_combo!("Valor nominal", "##rc", VER_COL, w["res.col"],
                                    "Fórmula de reverberación con la que se obtuvo el residuo nominal.")
                    end
                    for (g, k, etq, T, tip) in ESC
                        g == 4 && fila_esc!(w, k, etq, tip)
                    end
                end
                if w["res.sel"][] == 2
                    seccion("Residuo manual (18 tercios, 100 Hz – 5 kHz)")
                    tabla_bandas_plan!("t_rman", BANDAS_AULA, [("Residuo", w["res.val"]), ("Tolerancia", w["res.tol"])])
                end
                seccion("Pesos por tercio de octava")
                tabla_bandas_plan!("t_wa", BANDAS_AULA, [("Peso", w["aula.pesos"])])
                gris("Peso 0 = tercio ignorado (100 Hz no es evaluable).")
                CImGui.EndTabItem()
            end
            if CImGui.BeginTabItem("Barridos ($(length(w["barrido"])))")
                gris_ajustado("Cada barrido multiplica los casos: uno por cada valor. Se escribe la ruta " *
                              "de la opción en el caso y los valores separados por comas, por ejemplo " *
                              "fijos.f2 = 0, 0.15, 0.3   ó   ficha.plenum_mm = 100, 200, 300.")
                borrar = 0
                tabla("t_bar", [("Ruta en el caso", -2), ("Valores (separados por comas)", -3), ("", 30)]) do
                    for (i, (kb, vb)) in enumerate(w["barrido"])
                        CImGui.PushID("ba$i")
                        fila!(); col!(); entrada!("##k", kb; w = -FLT_MIN)
                        col!(); entrada!("##v", vb; w = -FLT_MIN)
                        col!(); btn(ICONOS_OK[] ? string(ICONOS[:borrar]) : "x"; w = 26) && (borrar = i)
                        CImGui.PopID()
                    end
                end
                borrar > 0 && deleteat!(w["barrido"], borrar)
                btn(ic(:mas) * "Añadir barrido"; w = 170) &&
                    push!(w["barrido"], (nuevo_buf("fijos.f2"; n = 48), nuevo_buf("0,0.15,0.3"; n = 128)))
                CImGui.EndTabItem()
            end
            CImGui.EndTabBar()
        end
        CImGui.Unindent(6f0)
        CImGui.Spacing()
    end
    CImGui.PopID()
    return accion
end

# Página: Optimizador

# Los planes corren en un proceso aparte (src/lanzar_plan.jl) que se relanza si Julia cae; la salida va al log y a Logs/<fecha>_plan_<plan>.txt
function lanzar_plan_externo(plan::Symbol)
    script = joinpath(APP_DIR, "src", "lanzar_plan.jl")
    isfile(script) || error("Falta el archivo: $script")
    cmd = Cmd(`$(Base.julia_cmd()) --project=$APP_DIR $script $(string(plan)) $(Sys.CPU_THREADS)`;
              dir = APP_DIR)
    run(pipeline(cmd; stderr = stdout))
    return nothing
end

function lanzar_plan!(plan::Symbol)
    tarea("Optimizador: $plan"; then = _ -> (refrescar_planes!(); init_fit!())) do
        lanzar_plan_externo(plan)
    end
end

const CASO_TAB_FORZAR = Ref("")    # pestaña del caso a seleccionar (modo demo)
const OPT_TAB_FORZAR = Ref(0)     # 1/2: selecciona esa pestaña en el siguiente fotograma (modo demo)

function init_opt_estado!(A)
    RES_INIT[] && return
    r0 = string(A.MC_ROOT[])
    isdir(r0) || (r0 = joinpath(ROOT, "Resultados", "MonteCarloTecho"))
    MC_BUF[] = nuevo_buf(r0; n = 512); RES_INIT[] = true
    isdir(r0) && (A.MC_ROOT[] = r0)
    refrescar_resid!()
    isempty(PL_CASOS) && nuevo_caso!()
end

function pestana_lanzar!(A)
    w2 = ancho_col(2)
    tarjeta("opt_plan", "Plan a ejecutar"; ancho = w2, alto = 330) do
        PL_LANZAR[] = clamp(PL_LANZAR[], 1, max(1, length(OPT_PLANES)))
        combo!("##opt_plan", no_vacia(OPT_PLANES), PL_LANZAR; w = -FLT_MIN)
        if !isempty(OPT_PLANES)
            p = OPT_PLANES[PL_LANZAR[]]
            json = p in PL_GUARDADOS
            json ? insignia("Plan guardado (JSON)", VERDE) : insignia("Plan predefinido en el código", AZUL)
            p in FEM_LISTOS && (CImGui.SameLine(); insignia("Listo para FEM", NARANJA))
            CImGui.Spacing()
            desc = get(PLAN_DESC, p, "")
            if json
                desc = try string(get(Base.invokelatest(A.leer_plan, p), "descripcion", "")) catch; "" end
            end
            gris_ajustado(isempty(desc) ? "Sin descripción." : desc)
            dir = joinpath(OPT_RES, "fit_results_" * p)
            CImGui.Spacing()
            texto_gris(ic(:carpeta) * "Resultados: " * ruta_corta(dir))
        end
        CImGui.SetCursorPosY(CImGui.GetWindowHeight() - 60f0)
        if btn_accion(ic(:play) * "Ejecutar plan"; w = -FLT_MIN, h = 40, desactivado = isempty(OPT_PLANES),
                      motivo = "No hay planes")
            lanzar_plan!(Symbol(OPT_PLANES[PL_LANZAR[]]))
        end
        pista("Se ejecuta en un proceso aparte con $(Sys.CPU_THREADS) hilos; si Julia cae, se reanuda solo.")
    end
    CImGui.SameLine(0f0, 12f0)
    tarjeta("opt_res", "Residuo del aula (Monte Carlo)"; ancho = w2, alto = 330) do
        gris_ajustado("Carpeta donde están los resultados del Monte Carlo del residuo (paso 1).")
        entrada!("##mc", MC_BUF[]; w = -140)
        CImGui.SameLine()
        if btn(ic(:refrescar) * "Releer"; w = -FLT_MIN)
            A.MC_ROOT[] = String(strip(buf_str(MC_BUF[]))); refrescar_resid!()
        end
        if isempty(RESID)
            texto_color(NARANJA, ic(:aviso) * "No hay subcarpetas con un CSV de residuo aquí.")
        else
            RES_GLOBAL[] = clamp(RES_GLOBAL[], 1, length(RESID))
            tabla("t_resid", [("Ejecución (la primera es la más reciente)", -1)]; alto = 170) do
                for (i, d) in enumerate(RESID)
                    fila!(); col!()
                    CImGui.Selectable(d * "##rg$i", i == RES_GLOBAL[]) && (RES_GLOBAL[] = i)
                end
            end
            if btn("Usar en todos los casos del editor"; w = -FLT_MIN)
                for cu in PL_CASOS
                    cu.w["res.sel"][] = 2 + RES_GLOBAL[]
                end
                avisar!("resid", "Residuo «$(RESID[RES_GLOBAL[]])» aplicado a $(length(PL_CASOS)) casos."; tipo = :ok)
            end
            mostrar_aviso("resid")
        end
    end
    CImGui.Spacing()
    gris_ajustado("Al terminar, revisa los casos en «Resultados del ajuste» y valida los mejores en «Validación FEM». " *
                  "Para crear o modificar un plan, usa la pestaña «Editor de planes».")
end

function pestana_editor!(A)
    tarjeta("pl_cab", "Plan") do
        PL_ABRIR[] = clamp(PL_ABRIR[], 1, max(1, length(PL_GUARDADOS)))
        CImGui.AlignTextToFramePadding(); texto("Abrir un plan guardado"); CImGui.SameLine(190f0)
        combo!("##pl_abrir", no_vacia(PL_GUARDADOS), PL_ABRIR; w = 280)
        CImGui.SameLine()
        CImGui.BeginDisabled(isempty(PL_GUARDADOS))
        if btn(ic(:abrir) * "Abrir"; w = 100)
            try abrir_plan!(PL_GUARDADOS[PL_ABRIR[]]); avisar!("plan", "Plan «$(PL_GUARDADOS[PL_ABRIR[]])» abierto."; tipo = :ok)
            catch e; avisar!("plan", "No se pudo abrir: " * sprint(showerror, e)); end
        end
        CImGui.SameLine()
        if btn(ic(:borrar) * "Borrar"; w = 100)
            CImGui.OpenPopup("confirmar_borrar")
        end
        CImGui.EndDisabled()
        CImGui.SameLine()
        if btn(ic(:mas) * "Plan nuevo"; w = 130)
            empty!(PL_CASOS); nuevo_caso!(; n = 1)
            PL_NOMBRE[] = nuevo_buf("mi_plan"; n = 64); PL_DESC[] = nuevo_buf(""; n = 256)
            quitar_aviso!("plan")
        end
        if CImGui.BeginPopupModal("confirmar_borrar", C_NULL, CImGui.ImGuiWindowFlags_AlwaysAutoResize)
            nom = isempty(PL_GUARDADOS) ? "" : PL_GUARDADOS[PL_ABRIR[]]
            texto("¿Borrar el plan «$nom»? Se elimina su archivo JSON.")
            CImGui.Spacing()
            if btn_color("Borrar", ROJO; w = 120)
                Base.invokelatest(A.borrar_plan, nom); refrescar_planes!()
                PL_ABRIR[] = 1; avisar!("plan", "Plan «$nom» borrado."; tipo = :ok)
                CImGui.CloseCurrentPopup()
            end
            CImGui.SameLine()
            btn("Cancelar"; w = 120) && CImGui.CloseCurrentPopup()
            CImGui.EndPopup()
        end
        CImGui.Spacing()
        CImGui.AlignTextToFramePadding(); texto("Nombre del plan"); CImGui.SameLine(190f0); entrada!("##pl_nom", PL_NOMBRE[]; w = 280)
        CImGui.AlignTextToFramePadding(); texto("Descripción");     CImGui.SameLine(190f0); entrada!("##pl_desc", PL_DESC[]; w = -FLT_MIN,
                                                                   pista = "Qué pretende este plan (se ve al lanzarlo)")
    end
    CImGui.Spacing()

    seccion("Casos del plan ($(length(PL_CASOS)))")
    accion = nothing
    for (ci, cu) in enumerate(PL_CASOS)
        r = caso_ui!(cu, ci)
        r === nothing || (accion = (r, ci))
    end
    if accion !== nothing
        r, ci = accion
        if r == :del
            deleteat!(PL_CASOS, ci)
        elseif r == :dup
            d = dict_de_ui(PL_CASOS[ci]); d["nombre"] *= " (copia)"
            insert!(PL_CASOS, ci + 1, ui_de_dict(d))
        end
    end
    btn(ic(:mas) * "Añadir caso"; w = 170) && nuevo_caso!()

    CImGui.Spacing(); CImGui.Separator(); CImGui.Spacing()
    if btn(ic(:ok) * "Comprobar"; w = 140, h = 36)
        try
            n = Base.invokelatest(A.validar_plan, plan_dict())
            avisar!("plan", "Plan correcto: $(length(n)) casos — " * join(first(n, 6), " · ") *
                            (length(n) > 6 ? " …" : ""); tipo = :ok)
        catch e
            avisar!("plan", "El plan tiene errores: " * sprint(showerror, e))
        end
    end
    pista("Expande los barridos y comprueba que todo se puede leer, sin guardar ni lanzar.")
    CImGui.SameLine(); btn(ic(:guardar) * "Guardar"; w = 140, h = 36) && guardar_ui!()
    CImGui.SameLine()
    if btn_accion(ic(:play) * "Guardar y ejecutar"; col = VERDE, w = 220, h = 36) && guardar_ui!()
        lanzar_plan!(Symbol(strip(buf_str(PL_NOMBRE[]))))
    end
    mostrar_aviso("plan")
end

function pagina_opt()
    cabecera_pagina("Optimizador",
        "Ajusta los parámetros del material y del plenum para reproducir a la vez la ficha ISO 354 y el " *
        "residuo de absorción del techo medido en el aula. Un plan es una lista de casos; cada caso define " *
        "qué parámetros se ajustan y contra qué.";
        lee = "Resultados/MonteCarloTecho/", escribe = "Resultados/Optimizador/ajustes/fit_results_<plan>/")
    AJUSTE[] === nothing && !("ajuste.jl" in CARGADOS) && return pedir_carga!("lanzar planes y editarlos")
    AJUSTE[] === nothing && init_ajuste!()
    A = AJUSTE[]
    init_opt_estado!(A)

    if CImGui.BeginTabBar("opt_tabs")
        f1 = OPT_TAB_FORZAR[] == 1 ? CImGui.ImGuiTabItemFlags_SetSelected : 0
        f2 = OPT_TAB_FORZAR[] == 2 ? CImGui.ImGuiTabItemFlags_SetSelected : 0
        OPT_TAB_FORZAR[] = 0
        if CImGui.BeginTabItem(ic(:play) * "Ejecutar un plan", C_NULL, f1)
            CImGui.Spacing()
            pestana_lanzar!(A)
            CImGui.EndTabItem()
        end
        if CImGui.BeginTabItem(ic(:optim) * "Editor de planes", C_NULL, f2)
            CImGui.Spacing()
            pestana_editor!(A)
            CImGui.EndTabItem()
        end
        CImGui.EndTabBar()
    end
end

# Página: Resultados del ajuste

const FIT_ROOT = joinpath(ROOT, "Resultados", "Fit")      # fit-<caso>-<fecha>/

function abrir_carpeta(p::AbstractString)
    try
        if Sys.iswindows()
            run(ignorestatus(Cmd(["explorer", replace(p, '/' => '\\')])); wait = false)
        elseif Sys.isapple()
            run(`open $p`; wait = false)
        else
            run(`xdg-open $p`; wait = false)
        end
    catch e
        log!("[!] No se pudo abrir $p: $(sprint(showerror, e))")
    end
end

# (etiqueta, ruta completa): carpetas de ajustes por plan y carpetas fit-<caso>-<fecha>
function carpetas_resultados()
    out = Tuple{String,String}[]
    if isdir(OPT_RES)
        for d in sort(readdir(OPT_RES); by = d -> mtime(joinpath(OPT_RES, d)), rev = true)
            p = joinpath(OPT_RES, d)
            startswith(d, "fit_results") && isdir(p) &&
                push!(out, ("Plan " * replace(d, "fit_results_" => "") * "   (fit_results_…)", p))
        end
    end
    if isdir(FIT_ROOT)
        for d in sort(readdir(FIT_ROOT); rev = true)       # las más recientes primero
            p = joinpath(FIT_ROOT, d)
            startswith(d, "fit-") && isdir(p) && push!(out, ("Caso suelto · " * d, p))
        end
    end
    return out
end

lista_casos(p::AbstractString) = isdir(p) ? sort(filter(endswith("_tercios.csv"), readdir(p))) : String[]

const FIT_CARPETAS = String[]        # etiquetas mostradas
const FIT_RUTAS    = String[]        # rutas completas (mismo orden)
const FIT_ARCHIVOS = String[]
const FIT_DIR      = Ref(1)
const FIT_FILE     = Ref(1)
const FIT_INIT     = Ref(false)
const FIT_RESUMEN  = Ref{Any}(nothing)   # (cabecera, filas) de resumen_ajustes.csv
const FIT_PARAMS   = Ref{Any}(nothing)   # (cabecera, filas) de parametros_ajustes.csv
const FIT_CURVAS   = Ref{Any}(nothing)   # (archivo, tercios, ficha) ya leídos

slugify_gui(name) = strip(replace(lowercase(name), r"[^a-z0-9]+" => "_"), '_')

function init_fit!()
    empty!(FIT_CARPETAS); empty!(FIT_RUTAS)
    for (et, p) in carpetas_resultados()
        push!(FIT_CARPETAS, et); push!(FIT_RUTAS, p)
    end
    FIT_DIR[] = clamp(FIT_DIR[], 1, max(1, length(FIT_CARPETAS)))
    FIT_INIT[] = true
    refrescar_casos!()
end
function refrescar_casos!()
    empty!(FIT_ARCHIVOS)
    FIT_RESUMEN[] = nothing; FIT_PARAMS[] = nothing; FIT_CURVAS[] = nothing
    isempty(FIT_RUTAS) && return
    dir = FIT_RUTAS[clamp(FIT_DIR[], 1, length(FIT_RUTAS))]
    append!(FIT_ARCHIVOS, lista_casos(dir))
    FIT_FILE[] = 1
    r = joinpath(dir, "resumen_ajustes.csv")
    FIT_RESUMEN[] = isfile(r) ? (try leer_csv_gui(r) catch; nothing end) : nothing
    p = joinpath(dir, "parametros_ajustes.csv")
    FIT_PARAMS[] = isfile(p) ? (try leer_csv_gui(p) catch; nothing end) : nothing
    # Ordena los casos como el resumen (de menor a mayor pérdida)
    t = FIT_RESUMEN[]
    if t !== nothing
        ic_ = findfirst(==("caso"), t[1]); ip = findfirst(==("perdida"), t[1])
        if ic_ !== nothing
            filas = ip === nothing ? t[2] :
                sort(t[2]; by = f -> something(tryparse(Float64, f[ip]), Inf))
            FIT_RESUMEN[] = (t[1], filas)
            orden = [slugify_gui(f[ic_]) * "_tercios.csv" for f in filas]
            resto = filter(a -> !(a in orden), FIT_ARCHIVOS)
            empty!(FIT_ARCHIVOS); append!(FIT_ARCHIVOS, vcat(filter(a -> isfile(joinpath(dir, a)), orden), resto))
        end
    end
end

# Lee un CSV numérico con cabecera (columnas por nombre)
function leer_columnas(path)
    h, filas = leer_csv_gui(path)
    Dict(h[j] => [something(tryparse(Float64, f[j]), NaN) for f in filas] for j in eachindex(h))
end

function curvas_caso()
    isempty(FIT_ARCHIVOS) && return nothing
    dir = FIT_RUTAS[FIT_DIR[]]
    a = FIT_ARCHIVOS[clamp(FIT_FILE[], 1, length(FIT_ARCHIVOS))]
    c = FIT_CURVAS[]
    c !== nothing && c.archivo == a && return c
    ter = try leer_columnas(joinpath(dir, a)) catch; nothing end
    ff  = joinpath(dir, replace(a, "_tercios.csv" => "_ficha_octavas.csv"))
    fic = isfile(ff) ? (try leer_columnas(ff) catch; nothing end) : nothing
    FIT_CURVAS[] = (archivo = a, ter = ter, fic = fic)
    return FIT_CURVAS[]
end

const COLS_RESUMEN = [("caso", "Caso", -5), ("perdida", "Pérdida", 80), ("rmse_aula", "RMSE aula", 90),
                      ("rmse_ficha", "RMSE ficha", 90), ("pico_hz", "Pico [Hz]", 80), ("t30_ok", "T30", 50)]

function tabla_resumen!(alto)
    h, filas = FIT_RESUMEN[]
    cols = [(c, findfirst(==(c), h)) for (c, _, _) in COLS_RESUMEN]
    dir = FIT_RUTAS[FIT_DIR[]]
    tabla("fit_resumen", [(t, w) for (_, t, w) in COLS_RESUMEN]; alto = alto) do
        ic_ = findfirst(==("caso"), h)
        for (i, f) in enumerate(filas)
            archivo = slugify_gui(f[ic_]) * "_tercios.csv"
            k = findfirst(==(archivo), FIT_ARCHIVOS)
            fila!(); col!()
            sel = k !== nothing && k == FIT_FILE[]
            if CImGui.Selectable(f[ic_] * "##fr$i", sel, CImGui.ImGuiSelectableFlags_SpanAllColumns)
                k === nothing ? log!("[!] No encuentro $archivo en $(ruta_corta(dir)).") : (FIT_FILE[] = k)
            end
            for (c, j) in cols[2:end]
                col!()
                v = j === nothing ? "—" : f[j]
                if c == "t30_ok"
                    v == "1" ? texto_color(VERDE, ICONOS_OK[] ? string(ICONOS[:ok]) : "sí") :
                               texto_color(NARANJA, ICONOS_OK[] ? string(ICONOS[:aviso]) : "no")
                else
                    x = tryparse(Float64, v)
                    texto(x === nothing ? v : (c == "pico_hz" ? string(round(Int, x)) : @sprintf("%.4f", x)))
                end
            end
        end
    end
end

function tabla_casos_simple!(alto)
    tabla("fit_casos", [("Caso (archivo _tercios.csv)", -1)]; alto = alto) do
        for (i, a) in enumerate(FIT_ARCHIVOS)
            fila!(); col!()
            CImGui.Selectable(replace(a, "_tercios.csv" => "") * "##fc$i", i == FIT_FILE[]) &&
                (FIT_FILE[] = i)
        end
    end
end

col_or(d, k) = haskey(d, k) ? d[k] : nothing

function plot_aula!(ter, tam)
    fc = ter["fc_hz"]
    if ImPlot.BeginPlot("Aula: modelo frente al residuo del techo###fit_aula", tam)
        try
            ImPlot.SetupAxes("Frecuencia (Hz)", "α")
            ImPlot.SetupAxisScale(ImPlot.ImAxis_X1, ImPlot.ImPlotScale_Log10)
            ajustar_x!("fit_aula", hash(fc), minimum(fc), maximum(fc); log = true)
            ticks_octava!(minimum(fc), maximum(fc))
            ImPlot.SetupAxisLimits(ImPlot.ImAxis_Y1, 0.0, 1.05)
            ImPlot.SetupLegend(ImPlot.ImPlotLocation_NorthWest)
            for (k, nombre, col, grosor, marcas) in (
                    ("residuo_objetivo", "Residuo medido (objetivo)", TEXTO_COL, 3f0, true),
                    ("residuo_modelo",   "Modelo (función objetivo)", ROJO, 2.4f0, true),
                    ("aula_peq",         "Modelo, aula pequeña", NARANJA, 1.5f0, false),
                    ("aula_paris",       "Modelo, Paris", AZUL, 1.5f0, false),
                    ("aula_normal",      "Modelo, incidencia normal", GRIS, 1.5f0, false))
                y = col_or(ter, k)
                y === nothing && continue
                xs, ys = serie_valida(fc, y; positivos = true)
                linea!(nombre, xs, ys, col; grosor = grosor, marcas = marcas)
            end
        finally
            ImPlot.EndPlot()
        end
    end
end

function plot_ficha!(fic, tam)
    fc = fic["fc_hz"]
    if ImPlot.BeginPlot("Ficha ISO 354: modelo frente a objetivo###fit_ficha", tam)
        try
            ImPlot.SetupAxes("Frecuencia (Hz)", "α")
            ImPlot.SetupAxisScale(ImPlot.ImAxis_X1, ImPlot.ImPlotScale_Log10)
            ajustar_x!("fit_ficha", hash(fc), minimum(fc), maximum(fc); log = true)
            ticks_octava!(minimum(fc), maximum(fc))
            ImPlot.SetupAxisLimits(ImPlot.ImAxis_Y1, 0.0, 1.05)
            ImPlot.SetupLegend(ImPlot.ImPlotLocation_NorthWest)
            y = col_or(fic, "ficha_objetivo")
            y === nothing || linea!("Ficha (objetivo)", serie_valida(fc, y; positivos = true)..., TEXTO_COL; grosor = 3f0)
            y = col_or(fic, "ficha_modelo")
            y === nothing || linea!("Modelo", serie_valida(fc, y; positivos = true)..., ROJO)
        finally
            ImPlot.EndPlot()
        end
    end
end

# Parámetros del caso elegido (de parametros_ajustes.csv), en tabla de dos columnas
const PARAMS_MOSTRAR = [("sigma", "σ", "N·s/m⁴"), ("phi", "φ", ""), ("alpha_inf", "α∞", ""),
    ("lambda_um", "Λ", "µm"), ("lambdap_um", "Λ'", "µm"), ("k0p_e10", "k0'", "×10⁻¹⁰ m²"),
    ("e_mpa", "E", "MPa"), ("ms_g", "ms", "g/m²"), ("rf", "Rf", "Rayl"), ("cara", "Cara", ""),
    ("tau_f", "τ", ""), ("b_f_um", "b", "µm"), ("m_f_g", "m piel", "g/m²"), ("da_mm", "dA", "mm"),
    ("d2_mm", "d₂", "mm"), ("fv", "fv", ""), ("f2", "f₂", ""), ("dloss", "δ", ""), ("th0", "θ₀", "°"),
    ("sth", "σθ", "°"), ("thmin", "θmín", "°"), ("limites", "Libres", "")]

function tabla_params_caso!()
    t = FIT_PARAMS[]
    (t === nothing || isempty(FIT_ARCHIVOS)) && return false
    h, filas = t
    ic_ = findfirst(==("caso"), h); ic_ === nothing && return false
    a = replace(FIT_ARCHIVOS[FIT_FILE[]], "_tercios.csv" => "")
    i = findfirst(f -> slugify_gui(f[ic_]) == a, filas)
    i === nothing && return false
    f = filas[i]
    tabla("fit_ptab", [("Parámetro", -2), ("Valor", -2), ("", 70)]) do
        for (k, nombre, u) in PARAMS_MOSTRAR
            j = findfirst(==(k), h); j === nothing && continue
            v = f[j]; x = tryparse(Float64, v)
            fila!(); col!(); texto(nombre)
            col!(); texto(x === nothing ? replace(v, ';' => ", ") : fmt_corto(x))
            col!(); texto_gris(u)
        end
    end
    return true
end

function pagina_fit()
    cabecera_pagina("Resultados del ajuste",
        "Explora los casos que ha ajustado el optimizador: ordenados de mejor a peor, con sus curvas y " *
        "parámetros. Haz clic en una fila para verla.";
        lee = "Resultados/Optimizador/ajustes/ y Resultados/Fit/")
    FIT_INIT[] || init_fit!()
    if isempty(FIT_CARPETAS)
        tarjeta("fit_vacio") do
            texto("Todavía no hay resultados.")
            gris_ajustado("Ejecuta un plan en «Optimizador». Se buscan en:\n$(ruta_corta(OPT_RES))\n$(ruta_corta(FIT_ROOT))")
            btn(ic(:refrescar) * "Buscar de nuevo"; w = 200) && init_fit!()
        end
        return
    end
    FIT_DIR[]  = clamp(FIT_DIR[], 1, length(FIT_CARPETAS))
    FIT_FILE[] = clamp(FIT_FILE[], 1, max(1, length(FIT_ARCHIVOS)))
    carp = FIT_RUTAS[FIT_DIR[]]

    CImGui.AlignTextToFramePadding(); texto("Resultados de"); CImGui.SameLine()
    combo!("##fit_dir", FIT_CARPETAS, FIT_DIR; w = 420) && refrescar_casos!()
    CImGui.SameLine(); btn(ic(:refrescar) * "Releer"; w = 110) && init_fit!()
    CImGui.SameLine(); btn(ic(:carpeta) * "Abrir carpeta"; w = 150) && abrir_carpeta(carp)
    fd = joinpath(carp, "fem")
    if isdir(fd)
        od = isdir(joinpath(fd, "octavas")) ? joinpath(fd, "octavas") : fd
        CImGui.SameLine(); btn(ic(:fem) * "Figuras FEM"; w = 150) && abrir_carpeta(od)
        pista(ruta_corta(od))
    end
    CImGui.SameLine(); insignia("$(length(FIT_ARCHIVOS)) casos", AZUL)
    CImGui.Spacing()

    if isempty(FIT_ARCHIVOS)
        texto_gris("Esta carpeta no tiene casos (*_tercios.csv).")
        return
    end

    alto_tabla = clamp(CImGui.GetContentRegionAvail().y * 0.30f0, 140f0, 280f0)
    FIT_RESUMEN[] === nothing ? tabla_casos_simple!(alto_tabla) : tabla_resumen!(alto_tabla)
    CImGui.Spacing()

    c = curvas_caso()
    caso = replace(FIT_ARCHIVOS[FIT_FILE[]], "_tercios.csv" => "")
    texto_negrita(caso); CImGui.SameLine(0f0, 20f0)
    btn(ic(:grafico) * "Abrir en GLMakie"; w = 190) &&
        seguro(() -> grafico_externo(:plot_fit_case, joinpath(carp, FIT_ARCHIVOS[FIT_FILE[]])))
    pista("Ventana aparte con zoom y exportación a PNG/PDF")

    alto = CImGui.GetContentRegionAvail().y
    ancho_tab = FIT_PARAMS[] === nothing ? 0f0 : 300f0
    ancho_g = (CImGui.GetContentRegionAvail().x - ancho_tab - (ancho_tab > 0 ? 24f0 : 12f0)) / 2
    if c === nothing || c.ter === nothing
        texto_gris("No se pudo leer el caso.")
        return
    end
    plot_aula!(c.ter, ImVec2(ancho_g, alto))
    CImGui.SameLine(0f0, 12f0)
    if c.fic === nothing
        CImGui.BeginChild("fit_sinficha", ImVec2(ancho_g, alto)); texto_gris("Sin ficha para este caso."); CImGui.EndChild()
    else
        plot_ficha!(c.fic, ImVec2(ancho_g, alto))
    end
    if ancho_tab > 0
        CImGui.SameLine(0f0, 12f0)
        CImGui.BeginChild("fit_params", ImVec2(0f0, alto))
        tabla_params_caso!() || texto_gris("Sin parámetros para este caso.")
        CImGui.EndChild()
    end
end

# Página: Validación FEM

const FEM_GRUPOS = ["Radiación al aula", "Placa flexible", "Panel y contorno",
                    "Malla y barrido en frecuencia", "Ángulos y promedio", "Salida y gráficos"]

_o(g, flag, nombre, tipo, txt; ops = String[], def = "") = (; g, flag, nombre, tipo, txt, ops, def)

const FEM_OPTS = [
 _o(1, "--rad", "Radiación al aula", :choice, "none: presión plana, el aula no radia (picos de cavidad sin amortiguar).\nfloquet: semiespacio con ondas difractadas (recomendado)."; ops = ["(auto)", "none", "floquet"]),
 _o(1, "--n_harm", "Armónicos de Floquet", :num, "Armónicos m = −N…N. Más = más preciso y lento. 16–32 basta a 250–1000 Hz."; def = "64"),
 _o(1, "--mirror", "Celda completa (espejo)", :flag, "Celda completa 2Lp: perfil espejado + Bloch en las paredes laterales.\nRequiere radiación Floquet."),
 _o(2, "--plate", "Placa flexible", :flag, "Losa como placa flexible (Euler-Bernoulli, no local). Sin esto: capa local con Zs."),
 _o(2, "--E", "Módulo de Young [Pa]", :num, "Rigidez de la placa."; def = "2.0e6"),
 _o(2, "--nu", "Coeficiente de Poisson", :num, ""; def = "0.15"),
 _o(2, "--eta", "Factor de pérdidas", :num, "Amortiguamiento estructural de la placa."; def = "0.03"),
 _o(2, "--rho_plate", "Densidad [kg/m³]", :num, "Densidad de la placa."; def = "150"),
 _o(2, "--h_plate", "Espesor [m]", :num, "Espesor de la placa."; def = "0.015"),
 _o(2, "--n_modes", "Modos propios", :num, "Modos de la placa. El último debe superar 3×fmax."; def = "40"),
 _o(2, "--bc_left", "Apoyo izquierdo", :choice, "ss = simplemente apoyado, clamped = empotrado, free = libre."; ops = ["(ss)", "ss", "clamped", "free"]),
 _o(2, "--bc_right", "Apoyo derecho", :choice, "ss = simplemente apoyado, clamped = empotrado, free = libre."; ops = ["(ss)", "ss", "clamped", "free"]),
 _o(3, "--panel_x0", "Inicio del panel [m]", :num, "Posición del panel en la boca (perfiles T)."; def = "0"),
 _o(3, "--panel_len", "Longitud del panel [m]", :num, "0 = hasta el final de la celda."; def = "0"),
 _o(3, "--outside", "Fuera del panel", :choice, "rigid = rígido, local = capa local con Zs."; ops = ["(rigid)", "rigid", "local"]),
 _o(4, "--mesh_h", "Tamaño de elemento [m]", :num, "Menor = más preciso y lento (0.03 para pruebas)."; def = "0.012"),
 _o(4, "--order", "Orden del elemento", :num, "Orden del elemento finito (1, 2 o 3)."; def = "2"),
 _o(4, "--n_curve", "Segmentos de la curva", :num, "Segmentos de la zona curva del fondo del plenum."; def = "16"),
 _o(4, "--n_oct", "Puntos por octava", :num, "Puntos del barrido logarítmico. Sube a 96+ con picos estrechos."; def = "24"),
 _o(4, "--fmax", "Frecuencia máxima [Hz]", :num, "Solo cuenta con «Todas las bandas»."; def = "1500"),
 _o(5, "--thetas", "Ángulos de incidencia [°]", :str, "Separados por comas, por ejemplo 0,30,60."; def = "0,30,60"),
 _o(5, "--nosim", "Sin simetrizar", :flag, "Calcula solo +θ."),
 _o(5, "--sin2t", "Peso sin 2θ", :flag, "Peso sin(2θ) en el promedio angular del aula."),
 _o(6, "--dump", "Guardar campos", :flag, "Guarda campos de superficie y modos a 250/500/1000 Hz (CSV)."),
 _o(6, "--meshpng", "Imagen de la malla", :flag, "Guarda un PNG de la malla (requiere CairoMakie en src/modos)."),
 _o(6, "--anim", "Animación", :flag, "Animación de presión y velocidad de partícula (CairoMakie)."),
 _o(6, "--anim_f", "Frecuencia de la animación [Hz]", :num, ""; def = "500"),
 _o(6, "--anim_theta", "Ángulo de la animación [°]", :num, ""; def = "0"),
 _o(6, "--anim_frames", "Fotogramas", :num, ""; def = "48"),
 _o(6, "--anim_fmt", "Formato", :choice, ""; ops = ["(mp4)", "mp4", "gif"]),
]

const FEM_PRESETS = Dict{Symbol,Vector{Pair{String,Any}}}(
    :floquet  => Pair{String,Any}["--rad" => "floquet", "--n_harm" => "32"],
    :rapido   => Pair{String,Any}["--rad" => "floquet", "--n_harm" => "16", "--mesh_h" => "0.03"],
    :mirror   => Pair{String,Any}["--rad" => "floquet", "--n_harm" => "32", "--mirror" => true],
    :realista => Pair{String,Any}["--rad" => "floquet", "--n_harm" => "48", "--mirror" => true,
                  "--order" => "2", "--mesh_h" => "0.008", "--n_curve" => "32",
                  "--n_oct" => "48", "--dump" => true,
                  "--anim" => true, "--anim_f" => "500", "--anim_theta" => "0",
                  "--anim_frames" => "128", "--anim_fmt" => "mp4"],
)
# (nombre, clave, descripción)
const FEM_PRESET_NOMBRES = [
    ("Por defecto", :ninguno, "Los valores por defecto de fem.jl."),
    ("Floquet recomendado", :floquet, "Radiación Floquet con 32 armónicos. Buen equilibrio."),
    ("Rápido", :rapido, "Malla gruesa y 16 armónicos, para probar."),
    ("Celda completa", :mirror, "Floquet + celda espejada (como la celda del ajuste)."),
    ("Realista + animación", :realista, "Malla fina, 48 armónicos, campos y animación de 128 fotogramas. Lento.")]

# Estado de cada widget de opción: Ref{Bool} (flag), Ref{Int} (choice) o buffer (num/str)
const FEM_WS = Dict{String,Any}()
ws(o) = get!(FEM_WS, o.flag) do
    o.tipo == :flag ? Ref(false) : o.tipo == :choice ? Ref(1) : nuevo_buf(""; n = 64)
end

function ws_set!(o, v)
    w = ws(o)
    if o.tipo == :flag
        w[] = v === true
    elseif o.tipo == :choice
        i = findfirst(==(v), o.ops); i === nothing || (w[] = i)
    else
        FEM_WS[o.flag] = nuevo_buf(string(v); n = 64)
    end
end

function fem_args()
    a = String[]
    for o in FEM_OPTS
        w = ws(o)
        if o.tipo == :flag
            w[] && push!(a, o.flag)
        elseif o.tipo == :choice
            s = o.ops[w[]]
            startswith(s, "(") || push!(a, o.flag, s)
        else
            t = strip(buf_str(w))
            (isempty(t) || t == o.def) || push!(a, o.flag, String(t))
        end
    end
    "--mirror" in a && !("--rad" in a) && push!(a, "--rad", "floquet")
    return a
end

const FEM_PLAN    = Ref(1)
const FEM_RANK    = Ref(1)
const FEM_PRESET  = Ref(1)
const FEM_DIR     = Ref(1)
const FEM_TOP     = Ref(nuevo_buf("3"; n = 16))
const FEM_VUELTAS = Ref(nuevo_buf("3"; n = 16))
const FEM_BANDAS  = Ref(nuevo_buf("250,500,1000"; n = 64))
const FEM_TOL     = Ref(nuevo_buf("12"; n = 16))
const FEM_AMORT   = Ref(nuevo_buf("1.0"; n = 16))
const FEM_TODAS   = Ref(false)
const FEM_EXTRA   = Ref(nuevo_buf(""; n = 256))
const RANKS       = ["suma", "aula", "ficha", "perdida"]
const VER_RANKS   = ["Suma (aula + ficha)", "Error en el aula", "Error en la ficha", "Pérdida total"]

num_buf(b, def)  = something(tryparse(Int, strip(buf_str(b))), def)
flt_buf(b, def)  = something(tryparse(Float64, strip(buf_str(b))), def)
extra_args()     = vcat(fem_args(), String.(split(strip(buf_str(FEM_EXTRA[])))))

function opcion_fem!(o)
    w = ws(o)
    fila!(); col!()
    CImGui.AlignTextToFramePadding(); texto(o.nombre)
    pista("Opción de fem.jl: " * o.flag * (isempty(o.txt) ? "" : "\n" * o.txt))
    col!()
    id = "##" * o.flag
    if o.tipo == :flag
        CImGui.Checkbox(id, w)
    elseif o.tipo == :choice
        combo!(id, o.ops, w; w = -FLT_MIN)
    else
        llenar!()
        CImGui.InputTextWithHint(id, o.def, w, length(w))
    end
    col!(); CImGui.AlignTextToFramePadding()
    texto_gris(first(split(o.txt, '\n')))
end

function aplicar_preset!(k)
    empty!(FEM_WS)
    k == :ninguno && return
    for (f, v) in FEM_PRESETS[k]
        i = findfirst(o -> o.flag == f, FEM_OPTS)
        i === nothing || ws_set!(FEM_OPTS[i], v)
    end
end

function pagina_fem()
    cabecera_pagina("Validación FEM",
        "Comprueba de forma independiente los mejores casos de un ajuste con el modelo de elementos finitos " *
        "2D del plenum (fem.jl). Se ejecuta en un proceso aparte con Julia 1.10; cada caso tarda unos minutos.";
        lee = "fit_results_<plan>/fem_entrada.csv y *_layer.csv", escribe = "fit_results_<plan>/fem/")
    AJUSTE[] === nothing && !("ajuste.jl" in CARGADOS) && return pedir_carga!("validar ajustes con el FEM")
    AJUSTE[] === nothing && init_ajuste!()
    A = AJUSTE[]
    refrescar_si_toca!()                       # incluye los planes recién lanzados
    fem_script = Base.invokelatest(getfield, A, :FEM_SCRIPT)
    ok = isfile(fem_script)
    ok ? insignia("fem.jl encontrado", VERDE) : insignia("No se encuentra fem.jl", ROJO)
    CImGui.SameLine(); texto_gris(ruta_corta(fem_script))
    planes = isempty(FEM_LISTOS) ? OPT_PLANES : FEM_LISTOS
    FEM_PLAN[] = clamp(FEM_PLAN[], 1, max(1, length(planes)))
    CImGui.Spacing()

    w2 = ancho_col(2)
    tarjeta("fem_que", "1. Qué validar"; ancho = w2, alto = 290) do
        tabla("fem_t1", COLS_FORM) do
            fila_combo!("Plan ajustado", "##fem_plan", no_vacia(planes), FEM_PLAN,
                        "Solo aparecen los planes que ya tienen la entrada del FEM (fem_entrada.csv y _layer.csv).")
            fila_param("Número de casos", "mejores", "Se validan los N mejores casos del plan.") do
                CImGui.InputText("##fem_top", FEM_TOP[], length(FEM_TOP[]))
            end
            fila_combo!("Ordenar por", "##fem_rank", VER_RANKS, FEM_RANK, "Criterio para elegir los mejores casos.")
            fila_param("Bandas", "Hz", "Bandas de octava a calcular, separadas por comas.") do
                CImGui.InputText("##fem_band", FEM_BANDAS[], length(FEM_BANDAS[]))
            end
            fila_check!("Barrer todas las bandas", "##fem_todas", FEM_TODAS,
                        "Barre de 80 a 2900 Hz (lento). Si no, solo las bandas indicadas.")
        end
    end
    CImGui.SameLine(0f0, 12f0)
    tarjeta("fem_pre", "2. Configuración del cálculo"; ancho = w2, alto = 290) do
        gris("Preajuste:")
        for (i, (nombre, k, desc)) in enumerate(FEM_PRESET_NOMBRES)
            if CImGui.RadioButton(nombre * "##pre$i", FEM_PRESET[] == i)
                FEM_PRESET[] = i; aplicar_preset!(k)
            end
            pista(desc)
            i < length(FEM_PRESET_NOMBRES) && i != 3 && CImGui.SameLine()
        end
        gris_ajustado(FEM_PRESET_NOMBRES[FEM_PRESET[]][3])
        CImGui.Spacing()
        gris("Opciones que se pasarán a fem.jl:")
        a = fem_args()
        cmd = isempty(a) ? "(ninguna: valores por defecto)" : join(a, " ")
        CImGui.PushStyleColor(CImGui.ImGuiCol_ChildBg, ImVec4(0.96f0, 0.97f0, 0.99f0, 1f0))
        CImGui.BeginChild("fem_cmd", ImVec2(0f0, 54f0), CImGui.ImGuiChildFlags_Borders)
        CImGui.PushStyleColor(CImGui.ImGuiCol_Text, AZUL); texto_ajustado(cmd); CImGui.PopStyleColor()
        CImGui.EndChild()
        CImGui.PopStyleColor()
        entrada!("##fem_extra", FEM_EXTRA[]; w = -FLT_MIN, pista = "Opciones extra a mano (p. ej. --Lp 0.4 --paris)")
    end

    CImGui.Spacing()
    seccion("Opciones detalladas")
    for (g, nombre) in enumerate(FEM_GRUPOS)
        if CImGui.CollapsingHeader(nombre)
            tabla("fem_g$g", [("Opción", -2), ("Valor", 150), ("Descripción", -4)]) do
                for o in FEM_OPTS
                    o.g == g && opcion_fem!(o)
                end
            end
        end
    end

    CImGui.Spacing()
    tarjeta("fem_run", "3. Ejecutar") do
        if btn_accion(ic(:play) * "Validar los mejores casos"; w = 300, h = 40, desactivado = isempty(planes) || !ok,
                      motivo = ok ? "No hay planes ajustados" : "No se encuentra fem.jl")
            plan = Symbol(planes[FEM_PLAN[]])
            top, rank = num_buf(FEM_TOP[], 3), RANKS[FEM_RANK[]]
            bandas, todas, ex = strip(buf_str(FEM_BANDAS[])), FEM_TODAS[], extra_args()
            tarea("FEM: $plan (mejores $top por $rank)") do
                Base.invokelatest(A.lanzar_fem, plan; top = top, rank = rank,
                                  bandas = bandas, todas = todas, extra = ex)
            end
        end
        pista("Calcula α con el FEM para los mejores casos y lo compara con el del ajuste (tabla «VALIDACIÓN DEL OPTIMIZADOR» en el registro).")
        CImGui.SameLine(0f0, 16f0)
        if btn_accion(ic(:refrescar) * "Ciclo ajuste → FEM → corrección"; col = VERDE, w = 330, h = 40,
                      desactivado = isempty(planes) || !ok, motivo = "No hay planes ajustados o falta fem.jl")
            plan = Symbol(planes[FEM_PLAN[]])
            top, vueltas = num_buf(FEM_TOP[], 3), num_buf(FEM_VUELTAS[], 3)
            rank  = RANKS[FEM_RANK[]]
            bandas = strip(buf_str(FEM_BANDAS[]))
            tol, amort, ex = flt_buf(FEM_TOL[], 12.0) / 100, flt_buf(FEM_AMORT[], 1.0), extra_args()
            tarea("Ciclo: $plan (mejores $top, $vueltas vueltas)") do
                Base.invokelatest(A.lanzar_ciclo, plan; top = top, vueltas = vueltas,
                                  rank = rank, bandas = bandas, tol = tol, amort = amort, extra = ex)
            end
        end
        pista("Repite ajuste y FEM corrigiendo el objetivo con la diferencia FEM − ajuste hasta que el error baje del objetivo.")
        if CImGui.TreeNode("Opciones del ciclo")
            tabla("fem_ciclo", COLS_FORM) do
                fila_param("Vueltas del ciclo", "", "Número máximo de repeticiones ajuste → FEM.") do
                    CImGui.InputText("##fem_vuel", FEM_VUELTAS[], length(FEM_VUELTAS[]))
                end
                fila_param("Error objetivo", "%", "El ciclo para cuando la diferencia FEM − ajuste baja de este valor.") do
                    CImGui.InputText("##fem_tol", FEM_TOL[], length(FEM_TOL[]))
                end
                fila_param("Amortiguación de la corrección", "0–1", "Fracción de la diferencia que se corrige en cada vuelta.") do
                    CImGui.InputText("##fem_amo", FEM_AMORT[], length(FEM_AMORT[]))
                end
            end
            CImGui.TreePop()
        end
    end

    CImGui.Spacing()
    tarjeta("fem_graf", "Gráficas por octavas de un FEM ya calculado") do
        carpetas = carpetas_ajuste()
        FEM_DIR[] = clamp(FEM_DIR[], 1, max(1, length(carpetas)))
        combo!("##fem_dir", isempty(carpetas) ? ["(sin carpetas)"] : carpetas, FEM_DIR; w = 380)
        CImGui.SameLine()
        if btn_accion(ic(:grafico) * "Dibujar octavas"; w = 200, h = 0, desactivado = isempty(carpetas))
            d = carpetas[FEM_DIR[]]
            tarea("Gráficas por octavas: $d") do
                Base.invokelatest(A.lanzar_octavas, joinpath(OPT_RES, d))
            end
        end
        pista("Ejecuta fem_octavas.jl: figuras FEM frente al ajuste en fit_results_<plan>/fem/octavas/")
        CImGui.SameLine()
        btn(ic(:refrescar) * "Releer"; w = 110) && (refrescar_planes!(); refrescar_resid!())
    end
end
