# gui/imagen.jl: página "Imagen de la placa": lanza Imagen.jl y enseña cada paso del etiquetador sobre la foto.
# Lee: Resultados/Imagenes/ (<cara>_resumen.csv, _poros.csv, _bloques.csv, _sensibilidad.csv y _vista_<cara>/).
# El script corre en su propio entorno (src/scripts/Imagenes). Las matrices en bruto se pasan a texturas
# OpenGL en el hilo de la GUI; la reclasificación usa las mismas expresiones que el script.

const IMG_DIR      = joinpath(RESULTADOS, "Imagenes")
const IMG_PROYECTO = joinpath(SRC, "scripts", "Imagenes")
const IMG_SCRIPT   = joinpath(IMG_PROYECTO, "Imagen.jl")
const IMG_CARAS    = ["aula", "ficha"]
const IMG_CARA_SEL = Ref(1)
img_cara() = IMG_CARAS[IMG_CARA_SEL[]]

# Parámetros del script: mismos nombres que PARAMS en Imagen.jl
const IMG_GRUPOS = [
    ("Foto y escala", [
        (:x_izq,     "Borde izquierdo de la placa [px]", "61"),
        (:x_der,     "Borde derecho de la placa [px]",   "1958"),
        (:margen,    "Margen recortado a cada lado [px]", "10"),
        (:ancho_mm,  "Módulo de la placa [mm]",           "600"),
        (:perfil_mm, "Ancho del perfil [mm]",             "24")]),
    ("Detección", [
        (:umbral,    "Umbral adaptativo [%]",             "15"),
        (:min_area,  "Mancha mínima que se conserva [px]", "5")]),
    ("Bloques y sensibilidad", [
        (:bloques_f,   "Bloques: filas",                  "4"),
        (:bloques_c,   "Bloques: columnas",               "6"),
        (:sens_umbral, "Sensibilidad: umbrales [%]",      "10,15,20"),
        (:sens_ruido,  "Sensibilidad: ruido quitado [px]", "3,5,10")]),
]
const IMG_ENTEROS = (:x_izq, :x_der, :margen, :min_area, :bloques_f, :bloques_c)
const IMG_AYUDAS = Dict(
    :x_izq     => "Columna de la foto donde empieza la placa (borde del perfil). Con x_der fija la escala: (módulo − perfil) / (x_der − x_izq) mm/px. Mírala en el paso 1.",
    :x_der     => "Columna de la foto donde acaba la placa. A la derecha suele verse el perfil y la placa vecina.",
    :margen    => "Píxeles que se quitan a cada lado al recortar, para que no entre la sombra del perfil.",
    :ancho_mm  => "Módulo de la placa (600 mm en un techo de 60 × 60).",
    :perfil_mm => "Ancho del perfil que tapa el borde de la placa: lo visible entre perfiles es módulo − perfil.",
    :umbral    => "percentage de AdaptiveThreshold: un píxel es hueco si está este % por debajo de la media de su entorno. Más alto → menos huecos.",
    :min_area  => "Las manchas más pequeñas se consideran ruido de la textura y se quitan (area_opening).",
    :bloques_f => "La placa se divide en filas × columnas bloques para ver cuánto varía la fracción de perforaciones de una zona a otra.",
    :bloques_c => "La placa se divide en filas × columnas bloques para ver cuánto varía la fracción de perforaciones de una zona a otra.",
    :sens_umbral => "Umbrales del barrido de sensibilidad (lista separada por comas).",
    :sens_ruido  => "Tamaños de mancha mínima del barrido de sensibilidad (lista separada por comas).")

const IMG_BUFS  = Dict{Symbol,Vector{UInt8}}()
const IMG_FOTO  = Ref(nuevo_buf(""; n = 512))
const IMG_INIT  = Ref(false)
const IMG_INSTANCIADO = Ref(false)          # Pkg.instantiate del entorno de imagen, una vez por sesión

# Criterios de clasificación (se aplican al instante sobre los huecos ya etiquetados)
const IMG_AREA_MAX    = Ref(Cfloat(6))
const IMG_LLENADO_MIN = Ref(Cfloat(0.6))
const IMG_ELONG_MAX   = Ref(Cfloat(1.6))
# Los deslizadores son Float32: se redondean para comparar igual que el script (0.6f0 no es 0.6)
img_criterios() = (round(Float64(IMG_AREA_MAX[]); digits = 3), round(Float64(IMG_LLENADO_MIN[]); digits = 3),
                   round(Float64(IMG_ELONG_MAX[]); digits = 3))

const IMG_PASOS = [
    (:foto, "1 · Foto",
     "La foto tal cual. Las líneas verdes son los bordes de la placa (x_izq, x_der): entre ellas hay módulo − perfil = 576 mm, y eso da la escala. Las naranjas marcan el recorte (bordes ± margen); lo de fuera, perfiles y la placa vecina, no se analiza."),
    (:gris, "2 · Recorte",
     "La placa recortada, en escala de grises. Los ejes ya están en milímetros. Es lo que se analiza."),
    (:binaria, "3 · Umbral",
     "Umbral adaptativo: cada píxel se compara con la media de su entorno y es hueco (blanco) si queda el umbral % por debajo. Así no le afecta que la luz no sea uniforme; un umbral global (Otsu) no sirve porque el histograma no tiene dos picos claros."),
    (:limpia, "4 · Limpieza",
     "Se quitan las manchas de menos de «mancha mínima» píxeles: son ruido de la textura de la placa, no huecos. En naranja, lo que se ha quitado."),
    (:etiquetas, "5 · Etiquetado",
     "Cada grupo de píxeles blancos conectados es un hueco con su número (componentes conexas); aquí cada uno tiene un color. De cada hueco se mide el área, la caja que lo contiene, el llenado (área / caja) y la elongación (lado mayor / lado menor de la caja). Pasa el ratón por encima para verlo; haz clic para fijarlo."),
    (:clasif, "6 · Clasificación",
     "Perforaciones (rojo): huecos pequeños, redondos y llenos, que cumplen los tres criterios de la izquierda. El resto son fisuras (azul), de las que en la foto solo se ve el borde en sombra. Cambia los criterios y se reclasifica al instante."),
]
const IMG_PASO = Ref(1)
const IMG_PASO_FORZAR = Ref(0)              # modo demo: abre ese paso

mutable struct ImgVista
    cara::String
    alto::Int; ancho::Int; alto_f::Int; ancho_f::Int; col0::Int; x_izq::Int; x_der::Int; mm::Float64
    foto::Array{UInt8,3}            # 3 x alto x ancho
    gris::Matrix{UInt8}
    binaria::Matrix{UInt8}
    limpia::Matrix{UInt8}
    etiq::Matrix{Int32}
    area::Vector{Int}; cajah::Vector{Int}; cajaw::Vector{Int}; fila0::Vector{Int}; colp0::Vector{Int}
    llenado::Vector{Float64}; elong::Vector{Float64}; d_eq::Vector{Float64}
    resumen::Dict{String,String}
    sens::Vector{NTuple{3,Float64}}
    nf::Int; nc::Int
    perf::BitVector
    crit::NTuple{3,Float64}         # criterios con los que se calculó perf
    bloques::Matrix{Float64}
    tex::Dict{Symbol,Any}
    rgba_clasif::Array{UInt8,3}
end

const IMG_VISTA = Ref{Any}(nothing)
const IMG_SEL   = Ref(0)                    # hueco fijado con un clic
const IMG_CLIC  = Ref((0f0, 0f0))           # dónde se pulsó (para distinguir clic de arrastre)
const IMG_COMPARA = Dict{String,Dict{String,String}}()   # resumen de ficha y aula

# Parámetros

function leer_resumen_img(cara)
    r = joinpath(IMG_DIR, "$(cara)_resumen.csv")
    d = Dict{String,String}()
    isfile(r) || return d
    for l in readlines(r)[2:end]
        m = match(r"^([^,]+),\"?(.*?)\"?$", l)
        m === nothing || (d[m.captures[1]] = m.captures[2])
    end
    return d
end

function aplicar_img_params!(cara)
    d = leer_resumen_img(cara)
    for (_, campos) in IMG_GRUPOS, (k, _, def) in campos
        v = get(d, "p_" * string(k), def)
        k in IMG_ENTEROS || (v = replace(v, r"\.0$" => ""))
        IMG_BUFS[k] = nuevo_buf(v; n = 64)
    end
    IMG_FOTO[] = nuevo_buf(get(d, "p_foto", cara == "aula" ? joinpath(IMG_PROYECTO, "Test.jpg") : ""); n = 512)
    IMG_AREA_MAX[]    = Cfloat(parse(Float64, get(d, "p_area_max_mm2", "6")))
    IMG_LLENADO_MIN[] = Cfloat(parse(Float64, get(d, "p_llenado_min", "0.6")))
    IMG_ELONG_MAX[]   = Cfloat(parse(Float64, get(d, "p_elong_max", "1.6")))
end

function leer_img_params()
    args = String[]
    for (_, campos) in IMG_GRUPOS, (k, etq, _) in campos
        s = replace(strip(buf_str(IMG_BUFS[k])), ' ' => "")
        nombre = partir_unidad(etq)[1]
        if k in (:sens_umbral, :sens_ruido)
            v = tryparse.(Float64, split(replace(s, ';' => ','), ','; keepempty = false))
            (isempty(v) || any(isnothing, v)) && error("Lista no válida en «$nombre»")
        elseif k in IMG_ENTEROS
            v = tryparse(Int, s)
            (v === nothing || v < 0) && error("«$nombre» tiene que ser un entero ≥ 0")
            k in (:bloques_f, :bloques_c) && v < 1 && error("«$nombre» tiene que ser ≥ 1")
        else
            s = replace(s, ',' => '.')
            v = tryparse(Float64, s)
            (v === nothing || v <= 0) && error("«$nombre» tiene que ser un número > 0")
        end
        push!(args, "$(k)=$(s)")
    end
    foto = strip(buf_str(IMG_FOTO[]))
    isfile(foto) || error("No encuentro la foto: «$foto»")
    a, l, e = img_criterios()
    append!(args, ["foto=$foto", "cara=$(img_cara())", "area_max_mm2=$a", "llenado_min=$l",
                   "elong_max=$e", "salida=$IMG_DIR", "vista=true"])
    return args
end

# Ejecución del script y carga de resultados

function ejecutar_imagen!()
    args = try
        leer_img_params()
    catch e
        avisar!("img", "Revisa los datos: " * (e isa ErrorException ? e.msg : sprint(showerror, e))); return
    end
    cara = img_cara()
    tarea("Imagen de la placa: $cara"; then = _ -> cargar_vista_img!(cara)) do
        isfile(IMG_SCRIPT) || error("Falta el archivo: $IMG_SCRIPT")
        jl = Base.julia_cmd()
        if !IMG_INSTANCIADO[]
            println("Comprobando los paquetes del entorno de imagen (la primera vez los instala)…")
            run(pipeline(Cmd(`$jl --project=$IMG_PROYECTO -e "using Pkg; Pkg.instantiate()"`; dir = IMG_PROYECTO);
                         stderr = stdout))
            IMG_INSTANCIADO[] = true
        end
        println("Analizando ", strip(buf_str(IMG_FOTO[])), " …")
        run(pipeline(Cmd(`$jl --project=$IMG_PROYECTO $IMG_SCRIPT $args`; dir = IMG_PROYECTO); stderr = stdout))
    end
end

function leer_poros_img(ruta)
    ls = readlines(ruta)
    cab = split(ls[1], ',')
    function ix(n)
        i = findfirst(==(n), cab)
        i === nothing && error("$(basename(ruta)) es de una versión anterior (le falta «$n»): pulsa «Analizar la foto»")
        return i
    end
    n = length(ls) - 1
    area = zeros(Int, n); h = zeros(Int, n); w = zeros(Int, n); f0 = zeros(Int, n); c0 = zeros(Int, n)
    for (i, l) in enumerate(@view ls[2:end])
        c = split(l, ',')
        area[i] = parse(Int, c[ix("area_px")])
        h[i] = parse(Int, c[ix("alto_px")]); w[i] = parse(Int, c[ix("ancho_px")])
        f0[i] = parse(Int, c[ix("fila0")]);  c0[i] = parse(Int, c[ix("col0")])
    end
    return area, h, w, f0, c0
end

# Lee todo en un hilo de cálculo; las texturas se crean después en el hilo de la GUI
function cargar_vista_img!(cara)
    dv = joinpath(IMG_DIR, "_vista_$cara")
    if !isfile(joinpath(dv, "vista.csv")) || !isfile(joinpath(IMG_DIR, "$(cara)_poros.csv"))
        liberar_vista_img!()
        return
    end
    tarea("Cargando la imagen ($cara)"; then = v -> preparar_vista_img!(v)) do
        cab = split(readlines(joinpath(dv, "vista.csv"))[2], ',')
        alto, ancho, alto_f, ancho_f, col0, x_izq, x_der = parse.(Int, cab[1:7])
        mm = parse(Float64, cab[8])
        leer(nombre, T, dims...) = read!(joinpath(dv, nombre), Array{T}(undef, dims...))
        foto  = leer("foto.u8", UInt8, 3, alto_f, ancho_f)
        gris  = leer("gris.u8", UInt8, alto, ancho)
        bin   = leer("binaria.u8", UInt8, alto, ancho)
        limp  = leer("limpia.u8", UInt8, alto, ancho)
        etiq  = leer("etiquetas.i32", Int32, alto, ancho)
        area, h, w, f0, c0 = leer_poros_img(joinpath(IMG_DIR, "$(cara)_poros.csv"))
        llenado = area ./ (h .* w)                           # mismas expresiones que el script
        elong   = max.(h, w) ./ min.(h, w)
        d_eq    = 2 .* sqrt.(area ./ pi) .* mm
        res = leer_resumen_img(cara)
        sens = NTuple{3,Float64}[]
        rs = joinpath(IMG_DIR, "$(cara)_sensibilidad.csv")
        if isfile(rs)
            for l in readlines(rs)[2:end]
                v = parse.(Float64, split(l, ','))
                push!(sens, (v[1], v[2], v[3]))
            end
        end
        nf = parse(Int, get(res, "p_bloques_f", "4")); nc = parse(Int, get(res, "p_bloques_c", "6"))
        println("Imagen «$cara»: $(length(area)) huecos, $(alto) × $(ancho) px")
        ImgVista(cara, alto, ancho, alto_f, ancho_f, col0, x_izq, x_der, mm, foto, gris, bin, limp, etiq,
                 area, h, w, f0, c0, llenado, elong, d_eq, res, sens, nf, nc, falses(length(area)),
                 (NaN, NaN, NaN), zeros(nf, nc), Dict{Symbol,Any}(), Array{UInt8}(undef, 4, ancho, alto))
    end
end

function liberar_vista_img!()
    v = IMG_VISTA[]
    if v !== nothing
        for t in values(v.tex)
            try; CImGui.destroy_image_texture(t); catch; end
        end
    end
    IMG_VISTA[] = nothing
    IMG_SEL[] = 0
end

function textura_img(rgba::Array{UInt8,3})
    _, w, h = size(rgba)
    ref = CImGui.create_image_texture(w, h)
    # Al acercarse se ven los píxeles tal cual (es lo que ve el etiquetador)
    ModernGL.glBindTexture(ModernGL.GL_TEXTURE_2D, ModernGL.GLuint(ref._TexID))
    ModernGL.glTexParameteri(ModernGL.GL_TEXTURE_2D, ModernGL.GL_TEXTURE_MAG_FILTER, ModernGL.GL_NEAREST)
    CImGui.update_image_texture(ref, rgba, w, h)
    return ref
end

# Color de cada etiqueta: tono por la razón áurea, para que los vecinos se distingan
function color_etiqueta(l)
    h = mod(l * 0.618033988749895, 1.0) * 6
    i = floor(Int, h); f = h - i
    s, v = 0.75, 0.95
    p, q, t = v * (1 - s), v * (1 - s * f), v * (1 - s * (1 - f))
    r, g, b = i == 0 ? (v, t, p) : i == 1 ? (q, v, p) : i == 2 ? (p, v, t) :
              i == 3 ? (p, q, v) : i == 4 ? (t, p, v) : (v, p, q)
    return round(UInt8, 255r), round(UInt8, 255g), round(UInt8, 255b)
end

function preparar_vista_img!(v::ImgVista)
    liberar_vista_img!()
    al, an = v.alto, v.ancho
    pon!(A, x, y, r, g, b) = (A[1, x, y] = r; A[2, x, y] = g; A[3, x, y] = b; A[4, x, y] = 0xff)

    A = Array{UInt8}(undef, 4, v.ancho_f, v.alto_f)
    for y in 1:v.alto_f, x in 1:v.ancho_f
        pon!(A, x, y, v.foto[1, y, x], v.foto[2, y, x], v.foto[3, y, x])
    end
    v.tex[:foto] = textura_img(A)

    G = Array{UInt8}(undef, 4, an, al); B = similar(G); L = similar(G); E = similar(G)
    colores = [color_etiqueta(l) for l in 1:length(v.area)]
    for y in 1:al, x in 1:an
        g = v.gris[y, x]
        pon!(G, x, y, g, g, g)
        b = v.binaria[y, x] == 0x01 ? 0xff : 0x00
        pon!(B, x, y, b, b, b)
        if v.limpia[y, x] == 0x01
            pon!(L, x, y, 0xff, 0xff, 0xff)
        elseif v.binaria[y, x] == 0x01
            pon!(L, x, y, 0xf0, 0x8c, 0x14)                  # quitado por la limpieza
        else
            pon!(L, x, y, 0x00, 0x00, 0x00)
        end
        l = v.etiq[y, x]
        l > 0 ? pon!(E, x, y, colores[l]...) : pon!(E, x, y, 0x1e, 0x22, 0x28)
    end
    v.tex[:gris] = textura_img(G); v.tex[:binaria] = textura_img(B)
    v.tex[:limpia] = textura_img(L); v.tex[:etiquetas] = textura_img(E)
    IMG_VISTA[] = v
    IMG_SEL[] = 0
    reclasificar_img!(v)
    refrescar_compara_img!()
end

# Clasificación con los criterios actuales, textura del paso 6 y bloques (se rehace al mover un criterio)
function reclasificar_img!(v::ImgVista)
    crit = img_criterios()
    crit == v.crit && return
    a, l, e = crit
    v.perf = BitVector((v.area .* v.mm^2 .<= a) .& (v.llenado .>= l) .& (v.elong .<= e))
    v.crit = crit
    C = v.rgba_clasif
    suma = zeros(v.nf, v.nc); cuenta = zeros(Int, v.nf, v.nc)
    fb = round.(Int, range(0, v.alto; length = v.nf + 1)); cb = round.(Int, range(0, v.ancho; length = v.nc + 1))
    bi = [searchsortedfirst(fb, y) - 1 for y in 1:v.alto]; bj = [searchsortedfirst(cb, x) - 1 for x in 1:v.ancho]
    @inbounds for y in 1:v.alto, x in 1:v.ancho
        lb = v.etiq[y, x]
        ep = lb > 0 && v.perf[lb]
        if ep
            C[1, x, y] = 0xd9; C[2, x, y] = 0x1a; C[3, x, y] = 0x1a
        elseif lb > 0
            C[1, x, y] = 0x1a; C[2, x, y] = 0x4d; C[3, x, y] = 0xe6
        else
            g = v.gris[y, x]; C[1, x, y] = g; C[2, x, y] = g; C[3, x, y] = g
        end
        C[4, x, y] = 0xff
        suma[bi[y], bj[x]] += ep; cuenta[bi[y], bj[x]] += 1
    end
    v.bloques = suma ./ cuenta
    if haskey(v.tex, :clasif)
        CImGui.update_image_texture(v.tex[:clasif], C, v.ancho, v.alto)
    else
        v.tex[:clasif] = textura_img(C)
    end
end

function refrescar_compara_img!()
    empty!(IMG_COMPARA)
    for c in IMG_CARAS
        d = leer_resumen_img(c)
        isempty(d) || (IMG_COMPARA[c] = d)
    end
end

function elegir_foto_img!()
    ps = "Add-Type -AssemblyName System.Windows.Forms; " *
         "\$d = New-Object System.Windows.Forms.OpenFileDialog; " *
         "\$d.Title = 'Foto de la placa'; " *
         "\$d.Filter = 'Imágenes (*.jpg, *.png, *.tif, *.bmp)|*.jpg;*.jpeg;*.png;*.tif;*.tiff;*.bmp|Todos los archivos|*.*'; " *
         "if (\$d.ShowDialog() -eq 'OK') { [Console]::OutputEncoding = [Text.Encoding]::UTF8; \$d.FileName }"
    Threads.@spawn try
        r = strip(read(`powershell -NoProfile -STA -Command $ps`, String))
        isempty(r) || put!(COLA, () -> (IMG_FOTO[] = nuevo_buf(r; n = 512)))
    catch e
        put!(COLA, () -> avisar!("img", "No se pudo abrir el selector de archivos: " * sprint(showerror, e)))
    end
end

function init_img!()
    if !IMG_INIT[]
        IMG_INIT[] = true
        aplicar_img_params!(img_cara())
    end
    refrescar_compara_img!()
    v = IMG_VISTA[]
    (v === nothing || v.cara != img_cara()) && !OCUPADO[] && cargar_vista_img!(img_cara())
end

# Métricas con los criterios actuales

function metricas_img(v::ImgVista)
    n = length(v.area); np = count(v.perf)
    total = v.alto * v.ancho
    area_cm2 = total * v.mm^2 / 100
    pf = sum(v.area[v.perf]; init = 0) / total
    pt = count(==(0x01), v.limpia) / total
    dp = np > 0 ? sum(v.d_eq[v.perf]) / np : NaN
    b = vec(v.bloques); mb = sum(b) / length(b)
    sb = length(b) > 1 ? sqrt(sum(abs2, b .- mb) / (length(b) - 1)) : NaN
    return (n = n, np = np, pt = pt, pf = pf, dp = dp, densidad = np / area_cm2, area_cm2 = area_cm2,
            sb = sb, cv = sb / mb, ic95 = 1.96 * sb / sqrt(length(b)))
end

pct_img(x) = isnan(x) ? "—" : @sprintf("%.2f %%", 100x)

# Visor

function visor_img(v::ImgVista, paso::Symbol, alto_plot)
    es_foto = paso === :foto
    tex = v.tex[paso]
    W, H = es_foto ? (v.ancho_f, v.alto_f) : (v.ancho, v.alto)
    k = es_foto ? 1.0 : v.mm                       # foto en px; el recorte en mm
    flags = ImPlot.ImPlotFlags_Equal | ImPlot.ImPlotFlags_NoLegend
    ImPlot.BeginPlot(es_foto ? "##visor_foto" : "##visor_recorte", ImVec2(-1f0, Float32(alto_plot)), flags) || return
    try
        ImPlot.SetupAxes(es_foto ? "x [px]" : "x [mm]", es_foto ? "y [px]" : "y [mm]")
        if es_foto
            ImPlot.SetupAxesLimits(0, W * k, 0, H * k, ImPlot.ImPlotCond_Once)
        else    # empieza en la zona de 18 x 12 cm de la figura del TFG (filas 300:700, columnas 400:1000)
            c0, c1 = min(400, W - 1), min(1000, W); f0, f1 = min(300, H - 1), min(700, H)
            ImPlot.SetupAxesLimits(c0 * k, c1 * k, (H - f1) * k, (H - f0) * k, ImPlot.ImPlotCond_Once)
        end
        ImPlot.PlotImage("##img", tex, ImPlot.ImPlotPoint(0, 0), ImPlot.ImPlotPoint(W * k, H * k))
        if es_foto
            lineas_v(nombre, xs, col) = ImPlot.PlotInfLines(nombre, Float64.(xs); spec = spec(col; grosor = 2f0, marcas = false))
            lineas_v("bordes", [v.x_izq, v.x_der], VERDE)
            lineas_v("recorte", [v.col0 - 1, v.col0 - 1 + v.ancho], NARANJA)
        end
        s = IMG_SEL[]
        if !es_foto && 0 < s <= length(v.area)          # caja del hueco fijado
            x0 = (v.colp0[s] - 1) * k; x1 = x0 + v.cajaw[s] * k
            y1 = (H - v.fila0[s] + 1) * k; y0 = y1 - v.cajah[s] * k
            linea!("##sel", [x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], AMARILLO_IMG; marcas = false, grosor = 2.5f0)
        end
        if ImPlot.IsPlotHovered()
            m = ImPlot.GetPlotMousePos()
            x = floor(Int, m.x / k) + 1; y = floor(Int, (H * k - m.y) / k) + 1
            if 1 <= x <= W && 1 <= y <= H
                if es_foto
                    tooltip(@sprintf("columna %d, fila %d", x, y) *
                            (v.x_izq <= x <= v.x_der ? "" : "\nfuera de la placa"))
                else
                    l = Int(v.etiq[y, x])
                    tooltip(l > 0 ? texto_hueco_img(v, l) :
                            @sprintf("x = %.1f mm, y = %.1f mm\nfondo (no es hueco)", (x - 0.5) * k, (H - y + 0.5) * k))
                    # clic sin arrastrar: fija el hueco
                    p = unsafe_load(CImGui.GetIO()).MousePos
                    CImGui.IsMouseClicked(0) && (IMG_CLIC[] = (p.x, p.y))
                    if CImGui.IsMouseReleased(0) && abs(p.x - IMG_CLIC[][1]) + abs(p.y - IMG_CLIC[][2]) < 4
                        IMG_SEL[] = l
                    end
                end
            end
        end
    finally
        ImPlot.EndPlot()
    end
end

const AMARILLO_IMG = ImVec4(1f0, 0.85f0, 0.1f0, 1f0)

function texto_hueco_img(v::ImgVista, l)
    a, lm, e = v.crit
    amm = v.area[l] * v.mm^2
    si(c) = c ? "cumple" : "NO cumple"
    tipo = v.perf[l] ? "PERFORACIÓN" : "FISURA"
    return @sprintf("Hueco n.º %d — %s\n", l, tipo) *
           @sprintf("Área: %.2f mm² (%d px)   · ≤ %.2f mm²: %s\n", amm, v.area[l], a, si(amm <= a)) *
           @sprintf("Llenado (área / caja %d × %d px): %.2f   · ≥ %.2f: %s\n", v.cajah[l], v.cajaw[l], v.llenado[l], lm, si(v.llenado[l] >= lm)) *
           @sprintf("Elongación (lado mayor / menor): %.2f   · ≤ %.2f: %s\n", v.elong[l], e, si(v.elong[l] <= e)) *
           @sprintf("Diámetro equivalente: %.2f mm", v.d_eq[l])
end

# Gráficos

function histograma_img(v::ImgVista, alto)
    if ImPlot.BeginPlot("Diámetro equivalente de los huecos###img_hist", ImVec2(-1f0, Float32(alto)))
        try
            ImPlot.SetupAxes("diámetro equivalente [mm]", "número de huecos")
            dmax = 4.0; nb = 32; w = dmax / nb
            centros = collect(range(w / 2, dmax - w / 2; length = nb))
            cuenta(sel) = (c = zeros(nb); for d in v.d_eq[sel]; c[clamp(floor(Int, d / w) + 1, 1, nb)] += 1; end; c)
            ImPlot.SetupAxesLimits(0, dmax, 0, 1.08 * maximum(max.(cuenta(v.perf), cuenta(.!v.perf))), ImPlot.ImPlotCond_Always)
            ImPlot.SetupLegend(ImPlot.ImPlotLocation_NorthEast)
            ImPlot.PlotBars("fisuras", centros, cuenta(.!v.perf); bar_size = w * 0.9, spec = spec(AZUL; relleno = 0.55f0))
            ImPlot.PlotBars("perforaciones", centros, cuenta(v.perf); bar_size = w * 0.9, spec = spec(ROJO; relleno = 0.55f0))
        finally
            ImPlot.EndPlot()
        end
    end
end

function dispersion_img(v::ImgVista, alto)
    if ImPlot.BeginPlot("Criterios: área frente a llenado###img_disp", ImVec2(-1f0, Float32(alto)))
        try
            ImPlot.SetupAxes("área [mm²]", "llenado (área / caja)")
            ImPlot.SetupAxisScale(ImPlot.ImAxis_X1, ImPlot.ImPlotScale_Log10)
            ImPlot.SetupAxesLimits(0.3, 200, 0, 1.05, ImPlot.ImPlotCond_Once)
            ImPlot.SetupLegend(ImPlot.ImPlotLocation_SouthEast)
            amm = v.area .* v.mm^2
            fis = .!v.perf
            ImPlot.PlotScatter("fisuras", amm[fis], v.llenado[fis]; spec = spec(AZUL; tam = 2.5f0, grosor = 0f0))
            ImPlot.PlotScatter("perforaciones", amm[v.perf], v.llenado[v.perf]; spec = spec(ROJO; tam = 2.5f0, grosor = 0f0))
            a, l, _ = v.crit
            ImPlot.PlotInfLines("área máx.", [a]; spec = spec(GRIS; marcas = false, grosor = 1.5f0, sin_leyenda = true))
            linea!("##llen", [0.3, 200.0], [l, l], GRIS; marcas = false, grosor = 1.5f0, sin_leyenda = true)
        finally
            ImPlot.EndPlot()
        end
    end
    gris_ajustado("Cada punto es un hueco. Las perforaciones quedan arriba a la izquierda de las líneas grises " *
                  "(área ≤ máx. y llenado ≥ mín.); la elongación es el tercer criterio y no se ve aquí.")
end

function bloques_img(v::ImgVista, alto)
    M = 100 .* v.bloques
    lo, hi = extrema(M)
    hi <= lo && (hi = lo + 1e-6)
    ImPlot.PushColormap(ImPlot.ImPlotColormap_Viridis)
    try
        anchom = CImGui.GetContentRegionAvail().x - 70f0
        if ImPlot.BeginPlot("Fracción de perforaciones por bloque [%]###img_bloq", ImVec2(anchom, Float32(alto)),
                            ImPlot.ImPlotFlags_NoLegend)
            try
                fl = ImPlot.ImPlotAxisFlags_NoTickLabels | ImPlot.ImPlotAxisFlags_NoGridLines
                ImPlot.SetupAxes("", "", fl, fl)
                ImPlot.PlotHeatmap("##bloques", M; scale_min = lo, scale_max = hi, label_fmt = "%.2f")
            finally
                ImPlot.EndPlot()
            end
        end
        CImGui.SameLine()
        ImPlot.ColormapScale("##escala_bloq", lo, hi, ImVec2(60f0, Float32(alto)), "%.2f")
    finally
        ImPlot.PopColormap()
    end
end

# Página

function pagina_img()
    IMG_INIT[] || init_img!()
    cabecera_pagina("Imagen de la placa",
        "Cuenta los huecos macroscópicos de la cara de una placa a partir de una foto: perforaciones y fisuras, " *
        "su tamaño y la fracción de área que ocupan. Es una cota inferior de la parte macroscópica de la " *
        "fracción abierta τ de la cara (modelo de cara por áreas): τ_aula ≥ fracción de perforaciones, y ≥ la " *
        "de todos los huecos si las fisuras están abiertas.";
        lee = "foto de la placa (.jpg, .png…)", escribe = "Resultados/Imagenes/<cara>*.csv, *.png")

    v = IMG_VISTA[]
    v === nothing || reclasificar_img!(v)
    wl = 430f0
    alto_visor = max(520f0, CImGui.GetContentRegionAvail().y - 40f0)

    # Columna izquierda: datos, criterios y resultados
    CImGui.BeginGroup()
    tarjeta("img_datos", "Foto y parámetros"; ancho = wl) do
        CImGui.AlignTextToFramePadding(); texto("Cara"); CImGui.SameLine(110f0)
        if combo!("##img_cara", ["aula (placa del techo)", "ficha (placa de fábrica)"], IMG_CARA_SEL; w = -1)
            aplicar_img_params!(img_cara())
            cargar_vista_img!(img_cara())
        end
        CImGui.AlignTextToFramePadding(); texto("Foto"); CImGui.SameLine(110f0)
        entrada!("##img_foto", IMG_FOTO[]; w = -96, pista = "ruta de la foto")
        pista(buf_str(IMG_FOTO[]))
        CImGui.SameLine(); btn(ic(:abrir) * "Elegir…"; w = -1) && elegir_foto_img!()
        for (g, campos) in IMG_GRUPOS
            seccion(g)
            tabla_param("img_" * g, [(k, etq) for (k, etq, _) in campos], IMG_BUFS; ayudas = IMG_AYUDAS,
                        ancho_valor = 110)
        end
        CImGui.Spacing()
        btn_accion(ic(:play) * "Analizar la foto"; w = -1) && ejecutar_imagen!()
        pista("Ejecuta src/scripts/Imagenes/Imagen.jl (proceso aparte, ~30 s; la primera vez instala sus paquetes). " *
              "Guarda los resultados con los criterios de clasificación actuales.")
        btn(ic(:carpeta) * "Abrir Resultados/Imagenes"; w = -1) && (mkpath(IMG_DIR); abrir_carpeta(IMG_DIR))
        mostrar_aviso("img")
    end
    CImGui.Spacing()
    tarjeta("img_criterios", "Criterios de perforación";
            sub = "Se aplican al instante sobre los huecos ya etiquetados.", ancho = wl) do
        CImGui.SetNextItemWidth(-FLT_MIN)
        CImGui.SliderFloat("##img_amax", IMG_AREA_MAX, 0.5f0, 30f0, "área ≤ %.2f mm²")
        pista("Las perforaciones son pequeñas: más grande es una fisura o un desconchón.")
        CImGui.SetNextItemWidth(-FLT_MIN)
        CImGui.SliderFloat("##img_lmin", IMG_LLENADO_MIN, 0.2f0, 1f0, "llenado ≥ %.2f")
        pista("Área / área de su caja. Un círculo lleno da π/4 ≈ 0.79; una fisura fina en diagonal, muy poco.")
        CImGui.SetNextItemWidth(-FLT_MIN)
        CImGui.SliderFloat("##img_emax", IMG_ELONG_MAX, 1f0, 5f0, "elongación ≤ %.2f")
        pista("Lado mayor / lado menor de la caja. Un círculo da 1; una fisura, mucho más.")
        btn(ic(:reset) * "Criterios del TFG (6 mm², 0.6, 1.6)"; w = -1) &&
            (IMG_AREA_MAX[] = 6f0; IMG_LLENADO_MIN[] = 0.6f0; IMG_ELONG_MAX[] = 1.6f0)
        if v !== nothing
            g = v.resumen
            guardado = (tryparse(Float64, get(g, "p_area_max_mm2", "")), tryparse(Float64, get(g, "p_llenado_min", "")),
                        tryparse(Float64, get(g, "p_elong_max", "")))
            if guardado != v.crit
                CImGui.Spacing()
                texto_color(NARANJA, ic(:aviso) * "Distintos de los guardados")
                pista("Los CSV de Resultados/Imagenes se calcularon con otros criterios. Pulsa «Analizar la foto» para guardarlos con estos.")
            end
        end
    end
    CImGui.Spacing()
    tarjeta("img_metricas", "Resultados" * (v === nothing ? "" : " · cara «$(v.cara)»"); ancho = wl) do
        if v === nothing
            texto_gris("Todavía no hay análisis de esta cara.")
            return
        end
        m = metricas_img(v)
        tabla("img_tab_met", [("Magnitud", -3), ("Valor", -2)]) do
            fila_m(n, val, a = "") = (fila!(); col!(); texto(n); pista(a); col!(); texto(val))
            fila_m("Huecos etiquetados", string(m.n))
            fila_m("Perforaciones / fisuras", "$(m.np) / $(m.n - m.np)")
            fila_m("Fracción de perforaciones", pct_img(m.pf), "Área de las perforaciones / área de la placa. Cota inferior de τ macroscópica.")
            fila_m("Fracción de todos los huecos", pct_img(m.pt), "Perforaciones + fisuras. Cota si las fisuras están abiertas.")
            fila_m("Diámetro medio perforaciones", isnan(m.dp) ? "—" : @sprintf("%.2f mm", m.dp))
            fila_m("Perforaciones por cm²", @sprintf("%.2f", m.densidad))
            fila_m("Área analizada", @sprintf("%.0f cm²", m.area_cm2))
            fila_m("Escala", @sprintf("%.3f mm/px", v.mm))
            fila_m("Desviación entre bloques", pct_img(m.sb) * @sprintf(" (CV %.0f %%)", 100m.cv),
                   "Desviación típica de la fracción de perforaciones entre los bloques.")
            fila_m("IC95 de la media", "± " * pct_img(m.ic95))
        end
    end
    CImGui.EndGroup()

    # Columna derecha: el etiquetador paso a paso
    CImGui.SameLine(0f0, 12f0)
    tarjeta("img_visor", "El etiquetador, paso a paso"; alto = alto_visor + 140f0) do
        if v === nothing
            gris_ajustado("No hay análisis de la cara «$(img_cara())». Elige la foto, revisa los bordes de la placa " *
                          "y pulsa «Analizar la foto». Con la foto de ejemplo (Test.jpg) salen los números del TFG.")
            return
        end
        if CImGui.BeginTabBar("img_pasos")
            for (i, (id, nombre, _)) in enumerate(IMG_PASOS)
                fl = IMG_PASO_FORZAR[] == i ? CImGui.ImGuiTabItemFlags_SetSelected : 0
                if CImGui.BeginTabItem(nombre, C_NULL, fl)
                    IMG_PASO[] = i
                    CImGui.EndTabItem()
                end
            end
            IMG_PASO_FORZAR[] = 0
            CImGui.EndTabBar()
        end
        id, _, desc = IMG_PASOS[IMG_PASO[]]
        gris_ajustado(desc)
        texto_gris("Rueda: zoom · arrastrar: mover · doble clic: ver la placa entera")
        CImGui.Spacing()
        visor_img(v, id, alto_visor)
        s = IMG_SEL[]
        if 0 < s <= length(v.area) && id !== :foto
            CImGui.Spacing()
            texto_ajustado(ic(:info) * "Fijado: " * replace(texto_hueco_img(v, s), '\n' => "  ·  "))
        end
    end

    # Fila inferior: gráficos
    CImGui.Spacing()
    v === nothing && (tarjeta_compara_img(); return)
    w3 = ancho_col(3)
    tarjeta("img_g1"; ancho = w3, alto = 380) do
        histograma_img(v, 340)
    end
    CImGui.SameLine(0f0, 12f0)
    tarjeta("img_g2"; ancho = w3, alto = 380) do
        dispersion_img(v, 270)
    end
    CImGui.SameLine(0f0, 12f0)
    tarjeta("img_g3"; ancho = w3, alto = 380) do
        bloques_img(v, 340)
    end

    CImGui.Spacing()
    w2 = ancho_col(2)
    tarjeta("img_sens", "Sensibilidad al umbral y al ruido";
            sub = "Fracción de perforaciones con los criterios guardados. Es la incertidumbre principal de la medida.",
            ancho = w2) do
        if isempty(v.sens)
            texto_gris("Sin datos de sensibilidad.")
        else
            umbrales = sort(unique(first.(v.sens))); ruidos = sort(unique(getindex.(v.sens, 2)))
            tabla("img_tab_sens", vcat([("umbral \\ ruido", -2)], [("$(Int(r)) px", -1) for r in ruidos])) do
                for u in umbrales
                    fila!(); col!(); texto(@sprintf("%g %%", u))
                    for r in ruidos
                        col!()
                        i = findfirst(s -> s[1] == u && s[2] == r, v.sens)
                        i === nothing ? texto_gris("—") : texto(pct_img(v.sens[i][3]))
                    end
                end
            end
        end
    end
    CImGui.SameLine(0f0, 12f0)
    tarjeta_compara_img(w2)
end

function tarjeta_compara_img(ancho = 0)
    tarjeta("img_compara", "Ficha frente a aula";
            sub = "Valores guardados de cada cara (cada una con su foto y sus criterios).", ancho = ancho) do
        if isempty(IMG_COMPARA)
            texto_gris("Aún no hay ninguna cara analizada.")
            return
        end
        f = get(IMG_COMPARA, "ficha", nothing); a = get(IMG_COMPARA, "aula", nothing)
        num(d, k) = d === nothing ? NaN : something(tryparse(Float64, get(d, k, "")), NaN)
        filas = [("Fracción de perforaciones", "porosidad_perf", true), ("Fracción de todos los huecos", "porosidad", true),
                 ("Diámetro medio perforaciones [mm]", "d_perf_mm", false), ("Perforaciones por cm²", "perf_cm2", false)]
        tabla("img_tab_comp", [("", -3), ("ficha", -1), ("aula", -1), ("aula / ficha", -1)]) do
            for (n, k, es_pct) in filas
                vf, va = num(f, k), num(a, k)
                fmt(x) = isnan(x) ? "—" : es_pct ? pct_img(x) : @sprintf("%.2f", x)
                fila!(); col!(); texto(n)
                col!(); texto(fmt(vf)); col!(); texto(fmt(va))
                col!(); texto(isnan(vf) || isnan(va) ? "—" : @sprintf("%.3f", va / vf))
            end
        end
        if f === nothing || a === nothing
            CImGui.Spacing()
            gris_ajustado("Analiza también la cara «$(f === nothing ? "ficha" : "aula")» para compararlas. " *
                          "Si las perforaciones son las mismas en las dos caras, aula / ficha ≈ 1 y la diferencia de τ " *
                          "entre caras (k_τ del ajuste) está en los microporos, no en los huecos que se ven en la foto.")
        end
    end
end
