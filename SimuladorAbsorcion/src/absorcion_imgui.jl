# absorcion_imgui.jl: página "Modelo de absorción" de la GUI: parámetros de AbsorcionCore, cálculo y gráficas.
# Vista básica (losa, plenum y cara) y avanzada (todos los parámetros).

const CMP_CORE = AbsorcionCore
const CMP_C    = CMP_CORE

const CMP_INC_MAP   = ["Ponderada (gaussiana en θ)" => :ponderada, "Difusa / Paris (0°–θmáx)" => :difusa,
                       "Normal (0°)" => :normal, "Oblicua (ángulo fijo θ)" => :oblicua]
const CMP_REACT_MAP = ["Cavidad con reacción local" => :cavity_local, "Reacción extendida" => :extended,
                       "Reacción local total" => :local]
const CMP_INC_NOMBRES   = first.(CMP_INC_MAP)
const CMP_REACT_NOMBRES = first.(CMP_REACT_MAP)
const CMP_INC_AYUDA = Dict(
    :ponderada => "Media de α(θ) con un peso gaussiano centrado en θ₀ y anchura σ, entre θmín y θmáx. " *
                  "Representa el campo poco difuso de un aula.",
    :difusa    => "Media de Paris (peso sin 2θ) entre 0° y θmáx: campo difuso ideal, como en una cámara reverberante.",
    :normal    => "Incidencia normal (θ = 0°), como en un tubo de impedancia.",
    :oblicua   => "Un único ángulo de incidencia θ (se fija en el apartado del esqueleto).")
const CMP_REACT_AYUDA =
    "Cómo se propaga el sonido dentro del plenum: «local» supone celdas que no se comunican lateralmente; " *
    "«extendida» deja que la onda viaje en paralelo a la placa."

# Metadatos de la interfaz: (nombre visible, unidad, ayuda); si falta una clave se usa la etiqueta de AbsorcionCore
const CMP_META = Dict{Symbol,Tuple{String,String,String}}(
    :h       => ("Espesor de la placa, h", "mm", "Espesor de la placa porosa del falso techo."),
    :sigma   => ("Resistividad al flujo, σ", "N·s/m⁴", "Oposición del material al paso de un flujo de aire estacionario. Fibra mineral: 5–60 kN·s/m⁴."),
    :phi     => ("Porosidad abierta, φ", "–", "Fracción del volumen ocupada por aire conectado (0–1)."),
    :alpha   => ("Tortuosidad, α∞", "–", "Alargamiento de los caminos del aire en los poros (≥ 1). Controla la inercia del fluido."),
    :lambda  => ("Longitud viscosa, Λ", "µm", "Tamaño de los estrechamientos que dominan las pérdidas viscosas (modelo JCA)."),
    :lamp    => ("Longitud térmica, Λ'", "µm", "Tamaño medio de poro para los intercambios térmicos (Λ' ≥ Λ)."),
    :k0p     => ("Permeabilidad térmica, k0'", "×10⁻¹⁰ m²", "Permeabilidad térmica estática (extensión de Lafarge, JCAL)."),
    :young   => ("Módulo de Young del esqueleto, E", "kPa", "Rigidez del marco sólido en el modelo de Biot."),
    :eta_s   => ("Pérdidas estructurales, η", "–", "Factor de pérdidas del esqueleto."),
    :theta   => ("Ángulo de incidencia, θ", "°", "Solo se usa con incidencia Oblicua."),
    :d_air   => ("Profundidad del plenum, d_A", "mm", "Altura máxima de la cámara de aire entre la placa y el forjado."),
    :rho1    => ("Densidad del esqueleto, ρ₁", "kg/m³", "Densidad aparente del material seco."),
    :poisson => ("Coeficiente de Poisson, ν", "–", "Coeficiente de Poisson del esqueleto."),
    :Rf      => ("Resistencia de la película, Rf", "N·s/m³", "Resistencia al flujo de la pintura de la cara vista. 0 = sin película."),
    :ms      => ("Masa de la película, ms", "g/m²", "Masa superficial de la pintura de la cara vista."),
    :film_par => ("Película permeable (Rf ‖ iωms)", "", "Activada: Rf y la masa en paralelo (deja pasar aire, meseta en agudos). " *
                  "Desactivada: en serie (película estanca, cae en agudos)."),
    :dloss   => ("Pérdidas del aire del plenum, δ", "–", "Amortiguamiento añadido en el plenum: k → k(1 − iδ)."),
    :th0     => ("Ángulo central, θ₀", "°", "Centro del peso gaussiano de la incidencia Ponderada."),
    :sig_th  => ("Anchura del peso, σθ", "°", "Desviación típica del peso gaussiano."),
    :th_min  => ("Ángulo mínimo, θmín", "°", "Límite inferior de la integración angular."),
    :th_max  => ("Ángulo máximo, θmáx", "°", "Límite superior de la integración angular."),
    :paris_on => ("Multiplicar por sin 2θ", "", "Añade el factor de Paris al peso gaussiano."),
    :fv      => ("Fracción bajo el nervio, fv", "–", "Parte del área cuyo plenum es el común d₂ (bajo los nervios del forjado)."),
    :f2      => ("Fracción en zona curva, f₂", "–", "Parte del área donde el plenum pasa de d₂ a d_A con forma curva. fv = f₂ = 0 lo desactiva."),
    :d2      => ("Plenum común, d₂", "mm", "Profundidad del plenum a la altura de los nervios."),
    :curve_p => ("Exponente de la curva, p", "–", "Forma del tramo curvo (2 = parabólico)."),
    :cav_on  => ("Activar cavidad acoplada 2D", "", "Modelo modal 2D del plenum con acoplamiento lateral (más fiel, más lento). Usa fv, f₂, d₂, p y d_A."),
    :cav_Lp  => ("Semianchura de la celda, Lp", "mm", "Mitad del periodo de la celda repetida del techo."),
    :cav_form => ("Forma del perfil curvo", "", "Curva ajustada a la geometría real, o ley de potencia con exponente p."),
    :cav_M   => ("Armónicos de Floquet (tope), M", "–", "Máximo de armónicos espaciales. Se usan menos a baja frecuencia."),
    :cav_N   => ("Modos por rebanada (tope), N", "–", "Máximo de modos transversales en cada rebanada del plenum."),
    :cav_nc  => ("Rebanadas del bolsillo, nc", "–", "Número de rebanadas con que se discretiza el tramo curvo."),
    :cav_dth => ("Paso angular (ponderada)", "°", "Paso de la cuadratura en θ para la incidencia Ponderada."),
    :cav_dth_paris => ("Paso angular (difusa/Paris)", "°", "Paso de la cuadratura en θ para la incidencia Difusa."),
    :cav_thmax_paris => ("Ángulo máximo (difusa/Paris)", "°", "θmáx de la media de Paris."),
    :cav_rule => ("Cuadratura angular", "", "Trapecio, o Gauss-Legendre por paneles."),
    :cav_npan => ("Paneles de Gauss", "–", "Solo con cuadratura de Gauss."),
    :cav_frame => ("Marco elástico de Biot", "", "La placa se mueve como esqueleto de Biot (si no, marco rígido)."),
    :cav_Rc  => ("Nervio: resistencia de acoplo, Rc", "Rayl", "Hipótesis de nervio compartido entre celdas. 0 = sin efecto."),
    :cav_mc  => ("Nervio: masa de acoplo, mc", "kg/m²", "Hipótesis de nervio compartido. 0 = sin efecto."),
    :cav_wn  => ("Nervio: anchura efectiva, wn", "mm", "0 = automática."),
    :cav_PA  => ("Borde: perímetro/área, P_e/A_c", "1/m", "Hipótesis de pérdidas en el borde de la placa. 0 = sin efecto."),
    :cav_Re  => ("Borde: resistencia, Re", "Pa·s/m²", ""),
    :cav_me  => ("Borde: masa, me", "kg/m³", ""),
    :pasoFrecuencia => ("Paso de frecuencia", "Hz", "Paso de la rejilla lineal."),
    :fmin    => ("Frecuencia mínima", "Hz", ""),
    :fmax    => ("Frecuencia máxima", "Hz", ""),
    :nPun    => ("Puntos por tercio de octava", "–", "Densidad de la rejilla logarítmica."),
)
const CMP_FLAGS   = Set([:cav_on, :film_par, :paris_on, :cav_frame])
const CMP_OPCIONES = Dict(:cav_form => ["Curva ajustada (fit)", "Ley de potencia"],
                          :cav_rule => ["Trapecio", "Gauss-Legendre"])

# Vista básica: lo que cambia casi siempre
const CMP_BASICO = [:h, :sigma, :phi, :alpha, :lambda, :lamp, :k0p, :d_air, :Rf, :ms, :film_par]

# (título, constante de AbsorcionCore, abierta por defecto)
const CMP_SECCIONES = Tuple{String,Symbol,Bool}[
    ("Material poroso (JCAL)",                     :MATERIAL_FIELDS,   true),
    ("Esqueleto, plenum y cara vista",             :SKELETON_FIELDS,   true),
    ("Cavidad acoplada 2D",                        :COUPLED_FIELDS,    false),
    ("Perfil de profundidades del plenum",         :MIX_FIELDS,        false),
    ("Ponderación angular (incidencia Ponderada)", :ANGLE_FIELDS,      false),
    ("Doble porosidad (micro-poros)",              :DP_FIELDS,         false),
    ("Rejilla de frecuencias",                     :SIMULATION_FIELDS, false),
]

const CMP_BUFS   = Dict{Symbol,Vector{UInt8}}()
const CMP_SEL_INC   = Ref(1)    # Ponderada
const CMP_SEL_REACT = Ref(1)    # Cavidad local
const CMP_SEL_SIM   = Ref(3)
const CMP_SEL_DP    = Ref(1)
const CMP_SEL_GEOM  = Ref(1)
const CMP_RES    = Ref{Any}(nothing)
const CMP_T_CALC = Ref(0.0)     # segundos del último cálculo
const CMP_VER    = Ref(0)       # sube con cada resultado nuevo
const CMP_VER_VISTA = Ref(-1)   # versión para la que ya se ajustó el eje X
const CMP_DIRTY  = Ref(false)   # hay cambios pendientes de recalcular
const CMP_AUTO   = Ref(true)    # recalcular al terminar de editar
const CMP_AVANZADO = Ref(false)
const CMP_TAB_FORZAR = Ref(false)   # abre la pestaña "Tabla por bandas" (modo demo)
const CMP_NOMBRE = Ref(nuevo_buf(""))

campos_de(sym) = isdefined(CMP_CORE, sym) ? getfield(CMP_CORE, sym) : Tuple{Symbol,String,String}[]
todos_campos() = [c for (_, sym, _) in CMP_SECCIONES for c in campos_de(sym)]
function campo(k)
    for c in todos_campos()
        c[1] == k && return c
    end
    return (k, string(k), "0")
end

function cmp_reset!()
    for (k, _, def) in todos_campos()
        CMP_BUFS[k] = nuevo_buf(string(def); n = 64)
    end
    CMP_SEL_INC[] = 1; CMP_SEL_REACT[] = 1; CMP_SEL_SIM[] = 3
    CMP_SEL_DP[]  = 1; CMP_SEL_GEOM[]  = 1
end

const CMP_ENTRADA = Ref(0)      # fotograma en que se abrió la página

function init_cmp!()
    CMP_ENTRADA[] = FRAME[]
    isempty(CMP_BUFS) && cmp_reset!()
    refrescar_calculos!()
    CMP_DIRTY[] = CMP_RES[] === nothing     # primer cálculo al abrir la página
end

# Rellena las cajas desde los parámetros de un resultado guardado
function cmp_desde_params!(p)
    for (k, _, _) in todos_campos()
        haskey(p, k) && (CMP_BUFS[k] = nuevo_buf(string(p[k]); n = 64))
    end
    idx(v, m) = something(findfirst(x -> last(x) == v, m), 1)
    haskey(p, :incidence) && (CMP_SEL_INC[]   = idx(Symbol(p.incidence), CMP_INC_MAP))
    haskey(p, :react)     && (CMP_SEL_REACT[] = idx(Symbol(p.react), CMP_REACT_MAP))
    haskey(p, :sim_mode)  && (CMP_SEL_SIM[]   = something(findfirst(==(String(p.sim_mode)), CMP_CORE.SIM_MODES), 3))
    haskey(p, :dp_mode)   && (CMP_SEL_DP[]    = something(findfirst(==(String(p.dp_mode)), CMP_CORE.DP_MODES), 1))
    haskey(p, :dp_geom)   && (CMP_SEL_GEOM[]  = something(findfirst(==(String(p.dp_geom)), CMP_CORE.DP_GEOMS), 1))
end

# Misma lógica que update_visibility() de la versión Makie
function cmp_visible(k)
    k in CMP_CORE.DP_KEYS || return true
    modo = CMP_CORE.DP_MODES[CMP_SEL_DP[]]
    geom = CMP_CORE.DP_GEOMS[CMP_SEL_GEOM[]]
    on_dp = modo != CMP_CORE.DP_MODES[1]
    high  = modo == CMP_CORE.DP_MODES[2]
    johns = geom == "Semifenomenológico"
    vis = on_dp
    k === :size              && (vis = on_dp && high && !johns)
    (k === :D0 || k === :Md) && (vis = on_dp && high && johns)
    return vis
end

function cmp_params()
    d = Dict{Symbol,Any}()
    for (k, b) in CMP_BUFS
        s = replace(strip(buf_str(b)), ',' => '.')
        v = tryparse(Float64, s)
        if v === nothing
            nombre = haskey(CMP_META, k) ? CMP_META[k][1] : string(k)
            error("«$nombre» no es un número válido: «$(buf_str(b))»")
        end
        d[k] = v
    end
    return merge(NamedTuple(d), (
        incidence = last(CMP_INC_MAP[CMP_SEL_INC[]]),
        react     = last(CMP_REACT_MAP[CMP_SEL_REACT[]]),
        sim_mode  = CMP_CORE.SIM_MODES[CMP_SEL_SIM[]],
        dp_mode   = CMP_CORE.DP_MODES[CMP_SEL_DP[]],
        dp_geom   = CMP_CORE.DP_GEOMS[CMP_SEL_GEOM[]]))
end

function cmp_calcular!()
    CMP_DIRTY[] = false
    p = validar(cmp_params, "modelo")
    p === nothing && return
    air = CMP_CORE.air_properties(20.0, 101325.0)
    t0 = time()
    tarea("Modelo de absorción"; then = r -> (CMP_RES[] = r; RES[] = r; CMP_T_CALC[] = time() - t0;
                                             CMP_VER[] += 1)) do
        CMP_CORE.compute_alpha(p; air = air, verbose = false)
    end
end

# Widgets de parámetros

function meta(k)
    haskey(CMP_META, k) && return CMP_META[k]
    _, etq, _ = campo(k)
    m = match(r"^(.*?)\s*\(([^()=]*)\)\s*$", etq)       # "Nombre (unidad)"
    m === nothing ? (etq, "", "") : (strip(m.captures[1]), m.captures[2], "")
end

marcar!() = (CMP_DIRTY[] = CMP_AUTO[])

function set_buf!(k, s)
    CMP_BUFS[k] = nuevo_buf(s; n = 64)
end

# Widget de un parámetro dentro de la celda "Valor"
function widget_param!(k; desactivado = false)
    haskey(CMP_BUFS, k) || (CMP_BUFS[k] = nuevo_buf(campo(k)[3]; n = 64))
    id = "##cmp_" * string(k)
    CImGui.BeginDisabled(desactivado)
    if k in CMP_FLAGS
        v = Ref(something(tryparse(Float64, strip(buf_str(CMP_BUFS[k]))), 0.0) != 0)
        if CImGui.Checkbox(id, v)
            set_buf!(k, v[] ? "1" : "0"); marcar!()
        end
    elseif haskey(CMP_OPCIONES, k)
        ops = CMP_OPCIONES[k]
        sel = Ref(clamp(round(Int, something(tryparse(Float64, strip(buf_str(CMP_BUFS[k]))), 0.0)) + 1, 1, length(ops)))
        if combo!(id, ops, sel; w = -FLT_MIN)
            set_buf!(k, string(sel[] - 1)); marcar!()
        end
    else
        llenar!()
        CImGui.InputText(id, CMP_BUFS[k], length(CMP_BUFS[k]))
        CImGui.IsItemDeactivatedAfterEdit() && marcar!()
    end
    CImGui.EndDisabled()
end

function tabla_cmp!(id, claves; desactivar = k -> false)
    tabla(id, [("Parámetro", -3), ("Valor", 150), ("Unidad", 80)]) do
        for k in claves
            cmp_visible(k) || continue
            nombre, unidad, ayuda_txt = meta(k)
            fila!(); col!()
            CImGui.AlignTextToFramePadding()
            des = desactivar(k)
            des ? texto_gris(nombre) : texto(nombre)
            pista(ayuda_txt)
            col!(); widget_param!(k; desactivado = des)
            col!(); CImGui.AlignTextToFramePadding(); texto_gris(unidad)
        end
    end
end

flag_on(k) = something(tryparse(Float64, strip(buf_str(get(CMP_BUFS, k, nuevo_buf("0"))))), 0.0) != 0

function selector_modelo!()
    tabla("cmp_modelo", [("Opción", -2), ("Valor", -3)]; cabecera = false) do
        fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Incidencia")
        pista("Cómo se promedia α sobre los ángulos de incidencia.")
        col!(); combo!("##cmp_inc", CMP_INC_NOMBRES, CMP_SEL_INC; w = -FLT_MIN) && marcar!()
        pista(CMP_INC_AYUDA[last(CMP_INC_MAP[CMP_SEL_INC[]])])
        fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Reacción del plenum")
        pista(CMP_REACT_AYUDA)
        col!(); combo!("##cmp_react", CMP_REACT_NOMBRES, CMP_SEL_REACT; w = -FLT_MIN) && marcar!()
        pista(CMP_REACT_AYUDA)
    end
    gris_ajustado(CMP_INC_AYUDA[last(CMP_INC_MAP[CMP_SEL_INC[]])])
end

function parametros_basicos!()
    seccion("Losa porosa, plenum y cara vista")
    tabla_cmp!("cmp_basico", CMP_BASICO)
    gris_ajustado("La vista Avanzada da acceso a la cavidad acoplada 2D, el perfil del plenum, " *
                  "la ponderación angular, la doble porosidad y la rejilla de frecuencias.")
end

function parametros_avanzados!()
    for (tit, sym, abierta) in CMP_SECCIONES
        CImGui.SetNextItemOpen(abierta, CImGui.ImGuiCond_Once)
        CImGui.CollapsingHeader(tit) || continue
        claves = [c[1] for c in campos_de(sym)]
        if sym === :COUPLED_FIELDS
            tabla_cmp!("cmp_cav", claves; desactivar = k -> k != :cav_on && !flag_on(:cav_on))
        elseif sym === :ANGLE_FIELDS
            pond = last(CMP_INC_MAP[CMP_SEL_INC[]]) == :ponderada
            pond || gris("Solo se usa con incidencia Ponderada.")
            tabla_cmp!("cmp_ang", claves; desactivar = _ -> !pond)
        elseif sym === :DP_FIELDS
            tabla("cmp_dp_sel", [("Opción", -2), ("Valor", -3)]; cabecera = false) do
                fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Modo")
                col!(); combo!("##cmp_dp", CMP_CORE.DP_MODES, CMP_SEL_DP; w = -FLT_MIN) && marcar!()
                if CMP_SEL_DP[] != 1
                    fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Geometría de los meso-poros")
                    col!(); combo!("##cmp_geom", CMP_CORE.DP_GEOMS, CMP_SEL_GEOM; w = -FLT_MIN) && marcar!()
                end
            end
            CMP_SEL_DP[] == 1 || tabla_cmp!("cmp_dpt", claves)
        elseif sym === :SIMULATION_FIELDS
            tabla("cmp_sim_sel", [("Opción", -2), ("Valor", -3)]; cabecera = false) do
                fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Tipo de rejilla")
                col!(); combo!("##cmp_sim", CMP_CORE.SIM_MODES, CMP_SEL_SIM; w = -FLT_MIN) && marcar!()
            end
            tabla_cmp!("cmp_simt", claves)
        else
            tabla_cmp!("cmp_" * string(sym), claves)
        end
    end
end

function panel_guardar!()
    seccion("Guardar y cargar")
    entrada!("##cmp_nombre", CMP_NOMBRE[]; w = -130, pista = "Nombre del cálculo")
    CImGui.SameLine()
    if btn(ic(:guardar) * "Guardar"; w = -FLT_MIN)
        n = strip(buf_str(CMP_NOMBRE[]))
        if CMP_RES[] === nothing
            avisar!("guardar", "Primero calcula algo."; tipo = :aviso)
        elseif isempty(n)
            avisar!("guardar", "Escribe un nombre para guardarlo."; tipo = :aviso)
        else
            ruta = guardar_en_sesion!(n, CMP_RES[])
            avisar!("guardar", "Guardado «$n» en $(ruta_corta(ruta)). Ya está disponible en «Comparar»."; tipo = :ok)
        end
    end
    combo!("##calc_arch", isempty(ARCHIVOS_CALC) ? ["(no hay cálculos guardados)"] : ARCHIVOS_CALC,
           CALC_ARCH_SEL; w = -130)
    CImGui.SameLine()
    CImGui.BeginDisabled(isempty(ARCHIVOS_CALC))
    if btn(ic(:abrir) * "Cargar"; w = -FLT_MIN)
        seguro() do
            n, res = cargar_resultado(joinpath(DIR_CALCULOS, ARCHIVOS_CALC[CALC_ARCH_SEL[]]))
            CMP_RES[] = res; RES[] = res; CMP_VER[] += 1
            hasproperty(res, :p) && cmp_desde_params!(res.p)
            CMP_NOMBRE[] = nuevo_buf(n)
            avisar!("guardar", "Cargado «$n» con sus parámetros."; tipo = :ok)
        end
    end
    CImGui.EndDisabled()
    boton_grafico_externo!()
    mostrar_aviso("guardar")
end

# Resultados

# Valor de alfa en el tercio de octava más cercano a f
function alfa_en(res, f)
    xs = xfreq(res)
    i = argmin(abs.(log.(max.(xs, 1e-9)) .- log(f)))
    return Float64(res.ab[i])
end

function indicador(tit, valor, sub = ""; ancho = 0)
    tarjeta("kpi_" * tit; ancho) do
        texto_gris(tit)
        texto_grande(valor, 26f0; col = AZUL)
        isempty(sub) || texto_gris(sub)
    end
end

function indicadores!(r)
    ab = Float64.(r.ab)
    nrc = sum(alfa_en(r, f) for f in (250.0, 500.0, 1000.0, 2000.0)) / 4
    imax = argmax(ab)
    w = ancho_col(3)
    indicador("α medio 250–2000 Hz", @sprintf("%.2f", nrc), "≈ NRC (sin redondear a 0,05)"; ancho = w)
    CImGui.SameLine(0f0, 12f0)
    indicador("Máximo de α", @sprintf("%.2f", ab[imax]), "en $(etiqueta_banda(r.fb[imax])) Hz"; ancho = w)
    CImGui.SameLine(0f0, 12f0)
    indicador("Cálculo", CMP_T_CALC[] > 0 ? @sprintf("%.1f s", CMP_T_CALC[]) : "—",
              "$(length(r.f)) frecuencias · $(length(r.fb)) bandas"; ancho = w)
end

# Curva alfa(f) con todas las frecuencias
function plot_curva_cmp(res, tam)
    xs, ys = serie_valida(res.f, res.alpha; positivos = true)
    if isempty(xs)
        texto_gris("Sin datos válidos que dibujar.")
        return
    end
    if ImPlot.BeginPlot("Absorción en función de la frecuencia###cmp_curva", tam)
        try
            ImPlot.SetupAxes("Frecuencia (Hz)", "Coeficiente de absorción α")
            ImPlot.SetupAxisScale(ImPlot.ImAxis_X1, ImPlot.ImPlotScale_Log10)
            cond = CMP_VER_VISTA[] != CMP_VER[] ? CImGui.ImGuiCond_Always : CImGui.ImGuiCond_Once
            x0, x1 = extrema(xs)
            ImPlot.SetupAxisLimits(ImPlot.ImAxis_X1, x0, x1, cond)
            ticks_octava!(x0, x1)
            ImPlot.SetupAxisLimits(ImPlot.ImAxis_Y1, 0.0, 1.05)
            ImPlot.SetupLegend(ImPlot.ImPlotLocation_NorthWest)
            ImPlot.PlotShaded("##relleno", xs, ys; spec = spec(AZUL; relleno = 0.12f0, marcas = false, sin_leyenda = true))
            linea!("α(f)", xs, ys, AZUL; marcas = false, grosor = 2.4f0)
            xb, yb = serie_valida(xfreq(res), res.ab; positivos = true)
            linea!("Media por tercio de octava", xb, yb, ROJO; grosor = 0f0, tam = 5f0)
        finally
            ImPlot.EndPlot()
        end
    end
    CMP_VER_VISTA[] = CMP_VER[]
end

# Tabla por tercios con barra horizontal
function tabla_bandas!(r)
    tabla("cmp_tabla_bandas", [("Banda (Hz)", 110), ("α", 70), ("", -1)]; alto = -1) do
        for (f, a) in zip(r.fb, r.ab)
            fila!(); col!(); texto(etiqueta_banda(f))
            col!(); texto(@sprintf("%.3f", a))
            col!()
            CImGui.PushStyleColor(CImGui.ImGuiCol_PlotHistogram, AZUL)
            CImGui.PushStyleColor(CImGui.ImGuiCol_FrameBg, ImVec4(0.93f0, 0.95f0, 0.98f0, 1f0))
            CImGui.ProgressBar(Float32(clamp(a, 0, 1)), ImVec2(-FLT_MIN, 14f0), "")
            CImGui.PopStyleColor(2)
        end
    end
end

# Página

function pagina_modelo()
    cabecera_pagina("Modelo de absorción",
        "Calcula el coeficiente de absorción α del falso techo (placa porosa Biot-JCAL sobre su plenum) " *
        "para los parámetros que elijas. Pasa el ratón por encima de cada parámetro para ver qué es.";
        escribe = "Resultados/Calculos/<nombre>.json (al guardar)")

    # Se espera unos fotogramas tras abrir la página para que se pinte antes de que el cálculo ocupe los hilos
    if CMP_DIRTY[] && !OCUPADO[] && FRAME[] - CMP_ENTRADA[] > 5
        seguro(cmp_calcular!)
    end

    ancho_izq = clamp(CImGui.GetContentRegionAvail().x * 0.42f0, 470f0, 640f0)

    # Controles
    CImGui.BeginChild("cmp_izq", ImVec2(ancho_izq, 0f0))
    tarjeta("cmp_conf", "Configuración") do
        CImGui.RadioButton("Básico", !CMP_AVANZADO[]) && (CMP_AVANZADO[] = false)
        CImGui.SameLine(0f0, 16f0)
        CImGui.RadioButton("Avanzado", CMP_AVANZADO[]) && (CMP_AVANZADO[] = true)
        CImGui.SameLine(0f0, 30f0)
        CImGui.Checkbox("Recalcular al editar", CMP_AUTO)
        pista("Recalcula al pulsar Enter o al salir de una caja. Desactívalo si el cálculo es lento (cavidad acoplada).")
        CImGui.Spacing()
        selector_modelo!()
        CMP_AVANZADO[] ? parametros_avanzados!() : parametros_basicos!()

        CImGui.Spacing()
        btn_accion(ic(:play) * "Calcular"; w = -130, h = 38) && seguro(cmp_calcular!)
        CImGui.SameLine()
        if btn(ic(:reset) * "Restablecer"; w = -FLT_MIN, h = 38)
            cmp_reset!()
            CMP_DIRTY[] = true
            avisar!("modelo", "Parámetros restablecidos a los valores por defecto."; tipo = :ok)
        end
        pista("Vuelve a los valores por defecto de AbsorcionCore")
        mostrar_aviso("modelo")
        panel_guardar!()
    end
    CImGui.EndChild()

    CImGui.SameLine(0f0, 16f0)

    # Resultados
    CImGui.BeginChild("cmp_der", ImVec2(0f0, 0f0))
    r = CMP_RES[]
    if r === nothing
        tarjeta("cmp_vacio") do
            texto_gris(OCUPADO[] ? "Calculando…" : "Pulsa «Calcular» para ver la absorción.")
        end
    else
        indicadores!(r)
        CImGui.Spacing()
        texto_gris(string(r.title))
        if CImGui.BeginTabBar("cmp_tabs")
            if CImGui.BeginTabItem("Gráficos")
                h = (CImGui.GetContentRegionAvail().y - 8f0) / 2f0
                plot_curva_cmp(r, ImVec2(-1f0, h))
                plot_alfas("cmp_bandas", [("α por tercio de octava", r)];
                           tam = ImVec2(-1f0, -1f0), titulo_plot = "Absorción por tercios de octava")
                CImGui.EndTabItem()
            end
            if CImGui.BeginTabItem("Tabla por bandas", C_NULL,
CMP_TAB_FORZAR[] ? CImGui.ImGuiTabItemFlags_SetSelected : 0)
                tabla_bandas!(r)
                CImGui.EndTabItem()
            end
            CImGui.EndTabBar()
        end
    end
    CImGui.EndChild()
end

# Botón del gráfico interactivo dentro de la tarjeta de guardado (no tapa los gráficos)
function boton_grafico_externo!()
    btn(ic(:grafico) * "Abrir gráfico interactivo (GLMakie)"; w = -FLT_MIN) &&
        (RES[] === nothing ? avisar!("guardar", "Primero calcula algo."; tipo = :aviso) :
                             seguro(() -> grafico_externo(:plot_resultado, RES[])))
    pista("Abre el resultado en una ventana de GLMakie, con zoom y exportación a PNG/PDF.")
end
