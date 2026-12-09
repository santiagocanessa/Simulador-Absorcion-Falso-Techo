# gui/materiales.jl: página "Materiales y fichas": materiales del aula, aulas y fichas de fabricante.
# Lee y escribe: Datos/materiales/*.json (a través de src/catalogo_materiales.jl).
# Los usan los paneles de Monte Carlo (selector de aula) y el editor de planes del optimizador (fichas).

include(joinpath(SRC, "catalogo_materiales.jl"))

const OCT_ETQ = ["125", "250", "500", "1k", "2k", "4k"]
const GRUPOS_FK = ["pared", "horizontal"]
const VER_GRUPOS_FK = ["Pared", "Horizontal"]          # horizontal = suelo, techo, mobiliario

# Modelo de la interfaz (buffers editables)

mutable struct MatFila
    nombre::Vector{UInt8}
    previo::String                     # nombre antes de editarlo (para renombrar en las aulas)
    alpha::Vector{Vector{UInt8}}
    scattering::Vector{UInt8}
    fuente::Vector{UInt8}
    notas::Vector{UInt8}
end
mutable struct SupFila
    nombre::Vector{UInt8}
    material::String
    S::Vector{UInt8}
    Sx::Vector{UInt8}
    grupo::Base.RefValue{Int}
    techo::Bool
end
mutable struct AulaFila
    nombre::Vector{UInt8}
    V::Vector{UInt8}
    desc::Vector{UInt8}
    dims::Vector{UInt8}
    TC::Vector{UInt8}
    HR::Vector{UInt8}
    P::Vector{UInt8}
    T30::Vector{Vector{UInt8}}             # 18 tercios, 100-5000 Hz
    sups::Vector{SupFila}
end
mutable struct FichaFila
    producto::Vector{UInt8}
    fabricante::Vector{UInt8}
    alpha::Vector{Vector{UInt8}}
    fuente::Vector{UInt8}
end

const MATS_UI   = MatFila[]
const AULAS_UI  = AulaFila[]
const FICHAS_UI = FichaFila[]
const CAT_INIT  = Ref(false)
const CAT_GUARDADO = Dict{Symbol,String}()   # JSON de lo último guardado (para saber si hay cambios)
const AULA_SEL  = Ref(1)                     # aula abierta en el editor
const MAT_TAB_FORZAR = Ref(0)                # modo demo: 1/2/3 abre esa pestaña

fmt_num(x) = x === nothing ? "" : (x isa Real && isinteger(x) && abs(x) < 1e6 ? string(Int(x)) : string(x))
num_celda(b) = (s = replace(strip(buf_str(b)), ',' => '.'); isempty(s) ? nothing : tryparse(Float64, s))
celda_mal(b) = (s = strip(buf_str(b)); !isempty(s) && num_celda(b) === nothing)

mat_ui(d) = MatFila(nuevo_buf(d["nombre"]; n = 96), d["nombre"],
                    [nuevo_buf(fmt_num(x); n = 16) for x in d["alpha"]],
                    nuevo_buf(fmt_num(get(d, "scattering", nothing)); n = 16),
                    nuevo_buf(get(d, "fuente", ""); n = 256), nuevo_buf(get(d, "notas", ""); n = 256))
mat_dict(m) = Dict{String,Any}("nombre" => String(strip(buf_str(m.nombre))),
                               "alpha" => Any[num_celda(b) for b in m.alpha],
                               "scattering" => num_celda(m.scattering),
                               "fuente" => buf_str(m.fuente), "notas" => buf_str(m.notas))

sup_ui(d) = SupFila(nuevo_buf(d["nombre"]; n = 64), String(get(d, "material", "")),
                    nuevo_buf(fmt_num(d["S"]); n = 24), nuevo_buf(fmt_num(get(d, "S_x", nothing)); n = 24),
                    Ref(something(findfirst(==(get(d, "grupo_fk", "horizontal")), GRUPOS_FK), 2)),
                    get(d, "techo", false) === true)
sup_dict(s) = Dict{String,Any}("nombre" => String(strip(buf_str(s.nombre))), "material" => s.material,
                               "S" => something(num_celda(s.S), 0.0), "S_x" => num_celda(s.Sx),
                               "grupo_fk" => GRUPOS_FK[s.grupo[]], "techo" => s.techo)
function aula_ui(d)
    t30 = collect(get(d, "T30_tercios", Any[]))
    AulaFila(nuevo_buf(d["nombre"]; n = 96), nuevo_buf(fmt_num(d["V"]); n = 24),
             nuevo_buf(get(d, "descripcion", ""); n = 256), nuevo_buf(get(d, "dimensiones", ""); n = 96),
             nuevo_buf(fmt_num(get(d, "T_C", nothing)); n = 16), nuevo_buf(fmt_num(get(d, "HR", nothing)); n = 16),
             nuevo_buf(fmt_num(get(d, "P", nothing)); n = 16),
             [nuevo_buf(fmt_num(i <= length(t30) ? t30[i] : nothing); n = 16) for i in 1:18],
             [sup_ui(s) for s in d["superficies"]])
end
aula_dict(a) = Dict{String,Any}("nombre" => String(strip(buf_str(a.nombre))),
                                "V" => something(num_celda(a.V), 0.0), "descripcion" => buf_str(a.desc),
                                "dimensiones" => buf_str(a.dims), "T_C" => num_celda(a.TC),
                                "HR" => num_celda(a.HR), "P" => num_celda(a.P),
                                "T30_tercios" => Any[num_celda(b) for b in a.T30],
                                "superficies" => Any[sup_dict(s) for s in a.sups])

ficha_ui(d) = FichaFila(nuevo_buf(d["producto"]; n = 64), nuevo_buf(get(d, "fabricante", ""); n = 96),
                        [nuevo_buf(fmt_num(x); n = 16) for x in d["alpha"]], nuevo_buf(get(d, "fuente", ""); n = 256))
ficha_dict(f) = Dict{String,Any}("producto" => String(strip(buf_str(f.producto))),
                                 "fabricante" => buf_str(f.fabricante),
                                 "alpha" => Any[num_celda(b) for b in f.alpha], "fuente" => buf_str(f.fuente))

materiales_dicts() = Any[mat_dict(m) for m in MATS_UI]
aulas_dicts()      = Any[aula_dict(a) for a in AULAS_UI]
fichas_dicts()     = Any[ficha_dict(f) for f in FICHAS_UI]
dicts_de(tipo) = tipo === :materiales ? materiales_dicts() : tipo === :aulas ? aulas_dicts() : fichas_dicts()

hay_cambios(tipo) = get(CAT_GUARDADO, tipo, "") != JSON3.write(dicts_de(tipo))

function cargar_catalogos!()
    ini = nothing
    for tipo in (:materiales, :aulas, :fichas)
        lista = leer_catalogo(tipo)
        if !existe_catalogo(tipo)
            ini === nothing && (ini = catalogo_inicial())
            lista = getfield(ini, tipo)
            guardar_catalogo(tipo, lista)
            log!("Creado $(ruta_corta(RUTA_CAT[tipo])) con los valores que usaba el código hasta ahora.")
        end
        tipo === :materiales && (empty!(MATS_UI);   append!(MATS_UI,   mat_ui.(lista)))
        tipo === :aulas      && (empty!(AULAS_UI);  append!(AULAS_UI,  aula_ui.(lista)))
        tipo === :fichas     && (empty!(FICHAS_UI); append!(FICHAS_UI, ficha_ui.(lista)))
        # referencia para saber si hay cambios: lo que la propia interfaz reconstruye
        CAT_GUARDADO[tipo] = JSON3.write(dicts_de(tipo))
    end
    AULA_SEL[] = clamp(AULA_SEL[], 1, max(1, length(AULAS_UI)))
    CAT_INIT[] = true
end
asegurar_catalogos!() = CAT_INIT[] || cargar_catalogos!()

# Comprueba lo que se va a guardar; devuelve el texto del problema o nothing
function problema_catalogo(tipo, lista)
    clave = tipo === :fichas ? "producto" : "nombre"
    nombres = [String(d[clave]) for d in lista]
    any(isempty, nombres) && return "Hay una fila sin nombre."
    rep = [n for n in unique(nombres) if count(==(n), nombres) > 1]
    isempty(rep) || return "Nombre repetido: «$(first(rep))»."
    tipo === :aulas || return nothing
    for a in lista
        try
            aula_para_script(a, materiales_dicts(); bandas = Int[])
        catch e
            return e isa ErrorException ? e.msg : sprint(showerror, e)
        end
    end
    return nothing
end

function guardar_tipo!(tipo)
    lista = dicts_de(tipo)
    p = problema_catalogo(tipo, lista)
    p === nothing || return avisar!("cat_" * string(tipo), "No se ha guardado. " * p)
    if tipo === :materiales
        for m in lista, x in m["alpha"]
            x === nothing || 0 <= x <= 1 ||
                return avisar!("cat_materiales", "No se ha guardado: «$(m["nombre"])» tiene un α fuera de [0, 1].")
        end
    end
    ruta = guardar_catalogo(tipo, lista)
    CAT_GUARDADO[tipo] = JSON3.write(dicts_de(tipo))
    avisar!("cat_" * string(tipo), "Guardado en $(ruta_corta(ruta))."; tipo = :ok)
end

function descartar_tipo!(tipo)
    lista = leer_catalogo(tipo)
    tipo === :materiales && (empty!(MATS_UI);   append!(MATS_UI,   mat_ui.(lista)))
    tipo === :aulas      && (empty!(AULAS_UI);  append!(AULAS_UI,  aula_ui.(lista)))
    tipo === :fichas     && (empty!(FICHAS_UI); append!(FICHAS_UI, ficha_ui.(lista)))
    AULA_SEL[] = clamp(AULA_SEL[], 1, max(1, length(AULAS_UI)))
    CAT_GUARDADO[tipo] = JSON3.write(dicts_de(tipo))
    avisar!("cat_" * string(tipo), "Cambios descartados."; tipo = :ok)
end

nombres_materiales() = [String(strip(buf_str(m.nombre))) for m in MATS_UI]
nombres_aulas()      = [String(strip(buf_str(a.nombre))) for a in AULAS_UI]
nombres_fichas()     = [String(strip(buf_str(f.producto))) for f in FICHAS_UI]

# Dónde se usa un material (para no borrar uno en uso)
usos_material(nombre) = [(buf_str(a.nombre), buf_str(s.nombre)) for a in AULAS_UI for s in a.sups
                         if !s.techo && s.material == nombre]

# Piezas comunes de la página

function barra_guardar!(tipo, texto_ayuda)
    cambios = hay_cambios(tipo)
    CImGui.BeginDisabled(!cambios)
    btn_color(ic(:guardar) * "Guardar cambios##g_" * string(tipo), AZUL; w = 190, h = 32) && guardar_tipo!(tipo)
    CImGui.SameLine()
    btn(ic(:reset) * "Descartar##d_" * string(tipo); w = 140, h = 32) && descartar_tipo!(tipo)
    CImGui.EndDisabled()
    CImGui.SameLine(0f0, 16f0)
    cambios ? insignia("CAMBIOS SIN GUARDAR", NARANJA) : insignia("GUARDADO", VERDE)
    CImGui.SameLine(0f0, 16f0)
    texto_gris(texto_ayuda)
    mostrar_aviso("cat_" * string(tipo))
    CImGui.Spacing()
end

# Celda numérica con fondo rojo si no es un número
function celda_num!(id, b)
    mal = celda_mal(b)
    mal && CImGui.PushStyleColor(CImGui.ImGuiCol_FrameBg, ImVec4(1f0, 0.88f0, 0.88f0, 1f0))
    llenar!(); CImGui.InputText(id, b, length(b))
    mal && (CImGui.PopStyleColor(); pista("No es un número"))
end

function boton_icono(icono, alt, id; tip = "")
    r = btn((ICONOS_OK[] ? string(ICONOS[icono]) : alt) * "##" * id; w = 28)
    pista(tip)
    return r
end

# Curvas alfa(f) por octavas de una lista (nombre, celdas)
function plot_curvas_oct(id, titulo, filas; alto = -1f0, resaltar = 0)
    if ImPlot.BeginPlot(titulo * "###" * id, ImVec2(-1f0, Float32(alto)))
        try
            ImPlot.SetupAxes("Frecuencia (Hz)", "α")
            ImPlot.SetupAxisScale(ImPlot.ImAxis_X1, ImPlot.ImPlotScale_Log10)
            ImPlot.SetupAxisLimits(ImPlot.ImAxis_X1, 100.0, 5000.0, CImGui.ImGuiCond_Always)
            ticks_octava!(125.0, 4000.0)
            ImPlot.SetupAxisLimits(ImPlot.ImAxis_Y1, 0.0, 1.05)
            ImPlot.SetupLegend(ImPlot.ImPlotLocation_NorthWest)
            for (i, (nombre, celdas)) in enumerate(filas)
                v = [num_celda(b) for b in celdas]
                xs = Float64[OCT_CATALOGO[j] for j in eachindex(v) if v[j] !== nothing]
                ys = Float64[v[j] for j in eachindex(v) if v[j] !== nothing]
                isempty(xs) && continue
                g = resaltar == 0 || resaltar == i ? 2.4f0 : 1.2f0
                linea!(isempty(nombre) ? "(sin nombre)##$i" : nombre * "##$i", xs, ys, color_serie(i); grosor = g)
            end
        finally
            ImPlot.EndPlot()
        end
    end
end

# Pestaña: materiales del aula

const MAT_RESALTE = Ref(0)

function pestana_materiales!()
    barra_guardar!(:materiales, "Los α se definen por octavas; deja vacía una banda si no hay dato.")
    borrar = 0; duplicar = 0
    MAT_RESALTE[] = 0
    cols = vcat(Any[("", 18), ("Material", -3)], Any[(b, 64) for b in OCT_ETQ], Any[("Scatt.", 58), ("Fuente", -3), ("Usos", 42), ("", 62)])
    tabla("t_mats", cols; flags = TABLA_FLAGS | CImGui.ImGuiTableFlags_BordersInnerV) do
        for (i, m) in enumerate(MATS_UI)
            CImGui.PushID(i)
            fila!(); col!(); muestra_color(color_serie(i))
            col!(); llenar!()
            CImGui.InputText("##nom", m.nombre, length(m.nombre))
            CImGui.IsItemHovered() && (MAT_RESALTE[] = i)
            if CImGui.IsItemDeactivatedAfterEdit()
                nuevo = String(strip(buf_str(m.nombre)))
                if nuevo != m.previo && !isempty(nuevo)
                    n = 0
                    for a in AULAS_UI, s in a.sups
                        s.material == m.previo && (s.material = nuevo; n += 1)
                    end
                    n > 0 && avisar!("cat_materiales", "Renombrado «$(m.previo)» → «$nuevo» en $n superficies de las aulas " *
                                                      "(guarda también la pestaña Aulas)."; tipo = :aviso)
                    m.previo = nuevo
                end
            end
            for j in 1:6
                col!(); celda_num!("##a$j", m.alpha[j])
            end
            col!(); celda_num!("##sc", m.scattering); pista("Coeficiente de scattering (constante en frecuencia), el de RAVEN/CadnaR")
            col!(); llenar!(); CImGui.InputText("##fu", m.fuente, length(m.fuente))
            pista(buf_str(m.fuente) * (isempty(buf_str(m.notas)) ? "" : "

" * buf_str(m.notas)))
            col!(); CImGui.AlignTextToFramePadding()
            u = usos_material(m.previo)
            isempty(u) ? texto_gris("—") : texto(string(length(u)))
            isempty(u) || pista("Lo usan:\n" * join(["$(a) · $(s)" for (a, s) in u], "\n"))
            col!()
            boton_icono(:copiar, "c", "dup"; tip = "Duplicar") && (duplicar = i)
            CImGui.SameLine(0f0, 4f0)
            boton_icono(:borrar, "x", "del"; tip = "Eliminar") && (borrar = i)
            CImGui.PopID()
        end
    end
    if duplicar > 0
        d = mat_dict(MATS_UI[duplicar]); d["nombre"] *= " (copia)"
        insert!(MATS_UI, duplicar + 1, mat_ui(d))
    end
    if borrar > 0
        u = usos_material(MATS_UI[borrar].previo)
        if isempty(u)
            deleteat!(MATS_UI, borrar)
        else
            avisar!("cat_materiales", "No se puede eliminar «$(MATS_UI[borrar].previo)»: lo usan " *
                    join(["$(a) ($(s))" for (a, s) in u], ", ") * ".")
        end
    end
    if btn(ic(:mas) * "Añadir material"; w = 190)
        push!(MATS_UI, mat_ui(Dict{String,Any}("nombre" => "Material nuevo $(length(MATS_UI) + 1)",
                                               "alpha" => Any[nothing for _ in 1:6], "scattering" => nothing, "fuente" => "", "notas" => "")))
    end
    CImGui.Spacing()
    plot_curvas_oct("mat_plot", "Absorción de los materiales (pasa el ratón por un nombre para resaltarlo)",
                    [(String(strip(buf_str(m.nombre))), m.alpha) for m in MATS_UI]; resaltar = MAT_RESALTE[],
                    alto = max(300f0, CImGui.GetContentRegionAvail().y))
end

# Pestaña: aulas

function lista_aulas!()
    tarjeta("aulas_lista", "Aulas") do
        for (i, a) in enumerate(AULAS_UI)
            CImGui.PushID(i)
            sel = AULA_SEL[] == i
            y0 = CImGui.GetCursorPosY()
            CImGui.Selectable("##aula", sel, 0, ImVec2(0f0, 44f0)) && (AULA_SEL[] = i)
            CImGui.SetCursorPosY(y0 + 3f0)
            CImGui.SetCursorPosX(CImGui.GetCursorPosX() + 6f0)
            CImGui.BeginGroup()
            texto_negrita(buf_str(a.nombre); col = sel ? AZUL : TEXTO_COL)
            V = num_celda(a.V)
            texto_gris("V = $(V === nothing ? "?" : fmt_num(V)) m³ · $(length(a.sups)) superficies")
            CImGui.EndGroup()
            CImGui.SetCursorPosY(y0 + 48f0)
            CImGui.Dummy(ImVec2(0f0, 0f0))
            CImGui.PopID()
        end
        CImGui.Spacing()
        if btn(ic(:mas) * "Nueva"; w = -FLT_MIN)
            push!(AULAS_UI, aula_ui(Dict{String,Any}("nombre" => "Aula nueva $(length(AULAS_UI) + 1)", "V" => 100.0,
                "descripcion" => "", "superficies" => Any[
                    Dict{String,Any}("nombre" => "Techo", "material" => "", "S" => 50.0, "S_x" => nothing,
                                     "grupo_fk" => "horizontal", "techo" => true)])))
            AULA_SEL[] = length(AULAS_UI)
        end
        CImGui.BeginDisabled(isempty(AULAS_UI))
        if btn(ic(:copiar) * "Duplicar"; w = -FLT_MIN)
            d = aula_dict(AULAS_UI[AULA_SEL[]]); d["nombre"] *= " (copia)"
            insert!(AULAS_UI, AULA_SEL[] + 1, aula_ui(d)); AULA_SEL[] += 1
        end
        if btn(ic(:borrar) * "Eliminar"; w = -FLT_MIN)
            deleteat!(AULAS_UI, AULA_SEL[])
            AULA_SEL[] = clamp(AULA_SEL[], 1, max(1, length(AULAS_UI)))
        end
        CImGui.EndDisabled()
    end
end

function editor_aula!(a::AulaFila)
    tarjeta("aula_cab", "Datos del aula") do
        tabla("aula_t1", [("", 170), ("", -1)]; cabecera = false) do
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Nombre")
            col!(); llenar!(); CImGui.InputText("##an", a.nombre, length(a.nombre))
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Volumen [m³]")
            col!(); celda_num!("##av", a.V)
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Descripción")
            col!(); llenar!(); CImGui.InputText("##ad", a.desc, length(a.desc))
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Dimensiones")
            col!(); llenar!(); CImGui.InputText("##adim", a.dims, length(a.dims))
        end
        seccion("Condiciones de la medida")
        tabla("aula_t1b", [("Temperatura [°C]", -1), ("Humedad relativa [%]", -1), ("Presión [Pa]", -1)]) do
            fila!()
            col!(); celda_num!("##atc", a.TC)
            col!(); celda_num!("##ahr", a.HR)
            col!(); celda_num!("##ap", a.P)
        end
        gris_ajustado("Son datos de referencia del aula: los paneles de Monte Carlo usan sus propios campos de aire y T30.")
    end
    CImGui.Spacing()
    t30_aula!(a)
    CImGui.Spacing()

    mats = nombres_materiales()
    subir = 0; bajar = 0; borrar = 0
    tarjeta("aula_sups", "Superficies",
            sub = "Una de ellas es el techo (la incógnita del residuo). El orden es el de las columnas de salida. " *
                  "«Parte en el plano X» reparte una pared entre los planos X e Y para Fitzroy-Kuttruff.") do
        tabla("aula_t2", [("Superficie", -2), ("Material", -3), ("S [m²]", 90), ("Grupo F-K", -2),
                          ("Plano X [m²]", 90), ("Techo", 52), ("", 96)];
              flags = TABLA_FLAGS | CImGui.ImGuiTableFlags_BordersInnerV) do
            for (i, s) in enumerate(a.sups)
                CImGui.PushID(i)
                fila!()
                s.techo && CImGui.TableSetBgColor(CImGui.ImGuiTableBgTarget_RowBg0,
                                                  CImGui.ColorConvertFloat4ToU32(AZUL_SUAVE))
                col!(); llenar!(); CImGui.InputText("##sn", s.nombre, length(s.nombre))
                col!()
                if s.techo
                    CImGui.AlignTextToFramePadding(); texto_color(AZUL, "incógnita (residuo)")
                else
                    items = isempty(mats) ? ["(no hay materiales)"] : mats
                    k = findfirst(==(s.material), mats)
                    falta = k === nothing
                    falta && CImGui.PushStyleColor(CImGui.ImGuiCol_FrameBg, ImVec4(1f0, 0.88f0, 0.88f0, 1f0))
                    llenar!()
                    if CImGui.BeginCombo("##sm", falta ? (isempty(s.material) ? "(elige material)" : s.material * " (no existe)") : s.material)
                        for (j, nm) in enumerate(items)
                            CImGui.Selectable(nm * "##m$j", nm == s.material) && !isempty(mats) && (s.material = nm)
                        end
                        CImGui.EndCombo()
                    end
                    falta && CImGui.PopStyleColor()
                end
                col!(); celda_num!("##ss", s.S)
                col!(); combo!("##sg", VER_GRUPOS_FK, s.grupo; w = -FLT_MIN)
                pista("Grupo de Fitzroy-Kuttruff: paredes (planos X e Y) o superficies horizontales (suelo, techo, mobiliario)")
                col!()
                if s.grupo[] == 1
                    celda_num!("##sx", s.Sx); pista("Vacío = toda la pared en un único plano")
                else
                    CImGui.AlignTextToFramePadding(); texto_gris("—")
                end
                col!()
                if CImGui.RadioButton("##st", s.techo)
                    for t in a.sups; t.techo = false; end
                    s.techo = true
                end
                pista("Marca la superficie que es el techo")
                col!()
                CImGui.BeginDisabled(i == 1); boton_icono(:arriba, "^", "up"; tip = "Subir") && (subir = i); CImGui.EndDisabled()
                CImGui.SameLine(0f0, 4f0)
                CImGui.BeginDisabled(i == length(a.sups)); boton_icono(:abajo, "v", "dn"; tip = "Bajar") && (bajar = i); CImGui.EndDisabled()
                CImGui.SameLine(0f0, 4f0)
                boton_icono(:borrar, "x", "del"; tip = "Eliminar") && (borrar = i)
                CImGui.PopID()
            end
        end
        if subir > 0
            a.sups[subir], a.sups[subir - 1] = a.sups[subir - 1], a.sups[subir]
        elseif bajar > 0
            a.sups[bajar], a.sups[bajar + 1] = a.sups[bajar + 1], a.sups[bajar]
        elseif borrar > 0
            deleteat!(a.sups, borrar)
        end
        if btn(ic(:mas) * "Añadir superficie"; w = 200)
            push!(a.sups, sup_ui(Dict{String,Any}("nombre" => "Superficie $(length(a.sups) + 1)",
                "material" => isempty(mats) ? "" : first(mats), "S" => 1.0, "S_x" => nothing,
                "grupo_fk" => "horizontal", "techo" => false)))
        end
    end
    CImGui.Spacing()
    resumen_aula!(a)
end

# T30 medido por tercios (media de las posiciones), editable, con su gráfica
const TERCIOS_AULA = [100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600, 2000,
                      2500, 3150, 4000, 5000]
function t30_aula!(a::AulaFila)
    tarjeta("aula_t30", "T30 medido por tercios de octava [s]",
            sub = "Media de las posiciones de medida. Vacío = sin dato.") do
        fl = CImGui.ImGuiTableFlags_RowBg | CImGui.ImGuiTableFlags_BordersOuter |
             CImGui.ImGuiTableFlags_BordersInnerV | CImGui.ImGuiTableFlags_SizingStretchSame
        for (fila_i, rango) in enumerate((1:9, 10:18))
            tabla("aula_t30_$fila_i", [(banda_corta(TERCIOS_AULA[j]), 0) for j in rango]; flags = fl) do
                fila!()
                for j in rango
                    col!(); celda_num!("##t30_$j", a.T30[j])
                end
            end
        end
        v = [num_celda(b) for b in a.T30]
        xs = Float64[TERCIOS_AULA[j] for j in 1:18 if v[j] !== nothing]
        ys = Float64[v[j] for j in 1:18 if v[j] !== nothing]
        if !isempty(xs) && ImPlot.BeginPlot("###aula_t30_plot", ImVec2(-1f0, 230f0))
            try
                ImPlot.SetupAxes("Frecuencia (Hz)", "T30 (s)")
                ImPlot.SetupAxisScale(ImPlot.ImAxis_X1, ImPlot.ImPlotScale_Log10)
                ImPlot.SetupAxisLimits(ImPlot.ImAxis_X1, 90.0, 5600.0, CImGui.ImGuiCond_Always)
                ticks_octava!(100.0, 5000.0)
                ImPlot.SetupAxisLimits(ImPlot.ImAxis_Y1, 0.0, max(2.0, maximum(ys) * 1.15), CImGui.ImGuiCond_Always)
                ImPlot.SetupLegend(ImPlot.ImPlotLocation_NorthEast)
                linea!("T30 medido", xs, ys, AZUL)
            finally
                ImPlot.EndPlot()
            end
        end
    end
end

# Áreas de absorción equivalente y comprobación del aula
function resumen_aula!(a::AulaFila)
    d = aula_dict(a)
    mats = materiales_dicts()
    estado = try
        aula_para_script(d, mats); nothing
    catch e
        e isa ErrorException ? e.msg : sprint(showerror, e)
    end
    S_tot = sum((s["S"] for s in d["superficies"]); init = 0.0)
    St = sum((s["S"] for s in d["superficies"] if s["techo"] === true); init = 0.0)
    w = ancho_col(3)
    indicador("Superficie total", @sprintf("%.1f m²", S_tot), "de las que techo $(@sprintf("%.1f", St)) m²"; ancho = w)
    CImGui.SameLine(0f0, 12f0)
    indicador("Volumen", num_celda(a.V) === nothing ? "—" : @sprintf("%.1f m³", num_celda(a.V)),
              "recorrido libre medio 4V/S = " * (S_tot > 0 && num_celda(a.V) !== nothing ?
                                                 @sprintf("%.2f m", 4 * num_celda(a.V) / S_tot) : "—"); ancho = w)
    CImGui.SameLine(0f0, 12f0)
    tarjeta("kpi_estado"; ancho = w) do
        texto_gris("Estado")
        if estado === nothing
            texto_grande(ic(:ok) * "Lista", 24f0; col = VERDE)
            texto_gris("se puede usar en los Monte Carlo")
        else
            texto_grande(ic(:aviso) * "Revisar", 24f0; col = NARANJA)
            CImGui.PushStyleColor(CImGui.ImGuiCol_Text, NARANJA); texto_ajustado(estado); CImGui.PopStyleColor()
        end
    end
    CImGui.Spacing()
    tarjeta("aula_A", "Área de absorción equivalente A = S·α [m²] (sin el techo)") do
        filas = areas_absorcion(d, mats)
        tot = [sum((f[2][j] for f in filas if f[2][j] !== nothing); init = 0.0) for j in 1:6]
        tabla("aula_tA", vcat(Any[("Superficie", -2)], Any[(b, 70) for b in OCT_ETQ])) do
            for (n, v) in filas
                fila!(); col!(); texto(n)
                for x in v
                    col!(); x === nothing ? texto_gris("—") : texto(@sprintf("%.2f", x))
                end
            end
            fila!(); CImGui.TableSetBgColor(CImGui.ImGuiTableBgTarget_RowBg0, CImGui.ColorConvertFloat4ToU32(AZUL_SUAVE))
            col!(); texto_negrita("Total")
            for x in tot
                col!(); texto_negrita(@sprintf("%.2f", x))
            end
        end
    end
end

function pestana_aulas!()
    barra_guardar!(:aulas, "Cada aula es una lista de superficies con su material del catálogo.")
    CImGui.BeginChild("aulas_izq", ImVec2(270f0, 0f0))
    lista_aulas!()
    CImGui.EndChild()
    CImGui.SameLine(0f0, 16f0)
    CImGui.BeginChild("aulas_der", ImVec2(0f0, 0f0))
    if isempty(AULAS_UI)
        tarjeta("aula_vacia") do; texto_gris("No hay aulas. Crea una con «Nueva»."); end
    else
        AULA_SEL[] = clamp(AULA_SEL[], 1, length(AULAS_UI))
        CImGui.PushID("aula" * string(AULA_SEL[]))
        editor_aula!(AULAS_UI[AULA_SEL[]])
        CImGui.PopID()
    end
    CImGui.EndChild()
end

# Pestaña: fichas de fabricante

function pestana_fichas!()
    barra_guardar!(:fichas, "Curvas α por octava del ensayo ISO 354. Se añaden a un plan desde Optimizador → Editor de planes → Ficha ISO 354.")
    borrar = 0
    cols = vcat(Any[("", 18), ("Producto", -2), ("Fabricante", -2)], Any[(b, 64) for b in OCT_ETQ], Any[("Fuente", -3), ("", 30)])
    tabla("t_fichas", cols; flags = TABLA_FLAGS | CImGui.ImGuiTableFlags_BordersInnerV) do
        for (i, f) in enumerate(FICHAS_UI)
            CImGui.PushID(i)
            fila!(); col!(); muestra_color(color_serie(i))
            col!(); llenar!(); CImGui.InputText("##p", f.producto, length(f.producto))
            col!(); llenar!(); CImGui.InputText("##f", f.fabricante, length(f.fabricante))
            for j in 1:6
                col!(); celda_num!("##a$j", f.alpha[j])
            end
            col!(); llenar!(); CImGui.InputText("##fu", f.fuente, length(f.fuente)); pista(buf_str(f.fuente))
            col!(); boton_icono(:borrar, "x", "del"; tip = "Eliminar") && (borrar = i)
            CImGui.PopID()
        end
    end
    borrar > 0 && deleteat!(FICHAS_UI, borrar)
    if btn(ic(:mas) * "Añadir ficha"; w = 170)
        push!(FICHAS_UI, ficha_ui(Dict{String,Any}("producto" => "Producto $(length(FICHAS_UI) + 1)",
            "fabricante" => "", "alpha" => Any[nothing for _ in 1:6], "fuente" => "")))
    end
    CImGui.Spacing()
    plot_curvas_oct("fic_plot", "Fichas de fabricante (ISO 354)",
                    [(String(strip(buf_str(f.producto))), f.alpha) for f in FICHAS_UI];
                    alto = max(300f0, CImGui.GetContentRegionAvail().y))
end

# Página

function pagina_materiales()
    cabecera_pagina("Materiales y fichas",
        "Catálogo de materiales del aula con su absorción por octavas, las aulas (qué superficies tienen y de qué " *
        "material) y las fichas ISO 354 de los fabricantes. Los Monte Carlo del paso 1 eligen un aula de aquí.";
        escribe = "Datos/materiales/ (materiales.json, aulas.json, fichas.json)")
    asegurar_catalogos!()
    if CImGui.BeginTabBar("mat_tabs")
        fl(i) = MAT_TAB_FORZAR[] == i ? CImGui.ImGuiTabItemFlags_SetSelected : 0
        marca(t) = hay_cambios(t) ? " •" : ""
        if CImGui.BeginTabItem("Materiales del aula ($(length(MATS_UI)))" * marca(:materiales) * "###tm", C_NULL, fl(1))
            CImGui.Spacing(); pestana_materiales!(); CImGui.EndTabItem()
        end
        if CImGui.BeginTabItem("Aulas ($(length(AULAS_UI)))" * marca(:aulas) * "###ta", C_NULL, fl(2))
            CImGui.Spacing(); pestana_aulas!(); CImGui.EndTabItem()
        end
        if CImGui.BeginTabItem("Fichas de fabricante ($(length(FICHAS_UI)))" * marca(:fichas) * "###tf", C_NULL, fl(3))
            CImGui.Spacing(); pestana_fichas!(); CImGui.EndTabItem()
        end
        MAT_TAB_FORZAR[] = 0
        CImGui.EndTabBar()
    end
end

# Selector de aula para los paneles de Monte Carlo

# sel: Ref{String} con el nombre del aula elegida. Devuelve el Dict del aula o nothing.
function selector_aula!(id, sel::Base.RefValue{String}; etiqueta = "Aula", bandas = OCT_CATALOGO)
    asegurar_catalogos!()
    nombres = nombres_aulas()
    if isempty(nombres)
        texto_color(NARANJA, ic(:aviso) * "No hay aulas en el catálogo. Créalas en «Materiales y fichas».")
        return nothing
    end
    (sel[] in nombres) || (sel[] = first(nombres))
    k = Ref(findfirst(==(sel[]), nombres))
    CImGui.AlignTextToFramePadding(); texto(etiqueta); CImGui.SameLine()
    combo!("##aula_" * id, nombres, k; w = 300) && (sel[] = nombres[k[]])
    CImGui.SameLine()
    btn(ic(:abrir) * "Editar aulas y materiales##" * id; w = 250) && (AULA_SEL[] = k[]; MAT_TAB_FORZAR[] = 2; ir!(:mat))
    a = aula_dict(AULAS_UI[k[]])
    mats = materiales_dicts()
    estado = try aula_para_script(a, mats; bandas); nothing catch e; e isa ErrorException ? e.msg : sprint(showerror, e) end
    CImGui.SameLine()
    estado === nothing ? insignia("LISTA", VERDE) : insignia("REVISAR", NARANJA)
    estado === nothing || (CImGui.PushStyleColor(CImGui.ImGuiCol_Text, NARANJA); texto_ajustado(estado); CImGui.PopStyleColor())
    texto_gris("V = $(fmt_num(a["V"])) m³ · $(length(a["superficies"])) superficies" *
               (hay_cambios(:aulas) || hay_cambios(:materiales) ? " · ojo: hay cambios sin guardar en el catálogo" : ""))
    tabla("aula_resumen_" * id, vcat(Any[("Superficie", -2), ("Material", -3), ("S [m²]", 70)],
                                     Any[("α " * b, 56) for b in OCT_ETQ])) do
        for s in a["superficies"]
            fila!()
            s["techo"] === true && CImGui.TableSetBgColor(CImGui.ImGuiTableBgTarget_RowBg0,
                                                          CImGui.ColorConvertFloat4ToU32(AZUL_SUAVE))
            col!(); texto(s["nombre"])
            col!(); s["techo"] === true ? texto_color(AZUL, "techo (incógnita)") : texto(s["material"])
            col!(); texto(fmt_num(s["S"]))
            i = s["techo"] === true ? nothing : buscar(mats, "nombre", s["material"])
            for j in 1:6
                col!()
                x = i === nothing ? nothing : valor_alpha(mats[i]["alpha"][j])
                x === nothing ? texto_gris("—") : texto(fmt_num(x))
            end
        end
    end
    return a
end

# El aula lista para el JSON del script (lanza error legible si algo falla)
function aula_script(nombre, bandas)
    asegurar_catalogos!()
    k = findfirst(==(nombre), nombres_aulas())
    k === nothing && error("El aula «$nombre» no existe en el catálogo")
    return aula_para_script(aula_dict(AULAS_UI[k]), materiales_dicts(); bandas)
end
