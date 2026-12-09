# gui/nucleo.jl: base de la GUI: tema, fuentes, componentes comunes, registro, tareas, navegación y página Inicio.
# Se incluye antes que las demás páginas. Escribe: Logs/ (registro y stderr de cada sesión).

const ImVec2 = CImGui.ImVec2
const ImVec4 = CImGui.ImVec4

# Paleta
# Un azul de marca, grises neutros y tres colores de estado; las páginas usan estos
const AZUL       = ImVec4(0.14f0, 0.39f0, 0.80f0, 1f0)
const AZUL_HOVER = ImVec4(0.20f0, 0.46f0, 0.88f0, 1f0)
const AZUL_SUAVE = ImVec4(0.89f0, 0.93f0, 0.99f0, 1f0)
const VERDE      = ImVec4(0.13f0, 0.55f0, 0.33f0, 1f0)
const NARANJA    = ImVec4(0.80f0, 0.47f0, 0.05f0, 1f0)
const ROJO       = ImVec4(0.78f0, 0.20f0, 0.18f0, 1f0)
const GRIS       = ImVec4(0.42f0, 0.45f0, 0.50f0, 1f0)
const TEXTO_COL  = ImVec4(0.12f0, 0.14f0, 0.18f0, 1f0)
const FONDO      = ImVec4(0.945f0, 0.953f0, 0.965f0, 1f0)
const BLANCO     = ImVec4(1f0, 1f0, 1f0, 1f0)
const BORDE      = ImVec4(0.84f0, 0.86f0, 0.90f0, 1f0)
const LATERAL    = ImVec4(0.11f0, 0.15f0, 0.22f0, 1f0)
const TITULO_COL = AZUL

# Texto seguro: CImGui.Text, TextWrapped, TextDisabled, TextColored y SetTooltip tratan el texto como formato de printf
# y un '%' da basura o un fallo nativo. Usar siempre estas funciones.
sin_formato(s)      = replace(string(s), '%' => "%%")
texto(s)            = CImGui.Text(sin_formato(s))
texto_ajustado(s)   = CImGui.TextWrapped(sin_formato(s))
texto_gris(s)       = CImGui.TextDisabled(sin_formato(s))
texto_color(col, s) = CImGui.TextColored(col, sin_formato(s))
tooltip(s)          = CImGui.SetTooltip(sin_formato(s))
gris(txt)           = texto_gris(txt)

# Texto gris que hace salto de línea (TextDisabled no lo hace)
function gris_ajustado(txt)
    CImGui.PushStyleColor(CImGui.ImGuiCol_Text, GRIS)
    texto_ajustado(txt)
    CImGui.PopStyleColor()
end

# Fuentes
# ImGui 1.92 carga los glifos bajo demanda (PushFont(fuente, tamaño)). Segoe UI, Segoe UI Semibold y Segoe MDL2 Assets para los iconos
const DIR_FUENTES   = raw"C:\Windows\Fonts"
const RUTA_FUENTE   = joinpath(DIR_FUENTES, "segoeui.ttf")
const RUTA_NEGRITA  = joinpath(DIR_FUENTES, "seguisb.ttf")
const RUTA_ICONOS   = joinpath(DIR_FUENTES, "segmdl2.ttf")
const TAM_BASE      = 17f0
const FUENTE_NORMAL  = Ref{Any}(C_NULL)
const FUENTE_NEGRITA = Ref{Any}(C_NULL)
const ICONOS_OK      = Ref(false)

function cargar_fuentes!()
    fonts = unsafe_load(CImGui.GetIO()).Fonts
    isfile(RUTA_FUENTE) || return
    try
        FUENTE_NORMAL[] = CImGui.AddFontFromFileTTF(fonts, RUTA_FUENTE, TAM_BASE, C_NULL, C_NULL)
        if isfile(RUTA_ICONOS)                       # iconos fusionados en la fuente normal
            cfg = CImGui.ImFontConfig_ImFontConfig()
            cfg.MergeMode = true
            cfg.GlyphOffset = ImVec2(0f0, 2f0)
            CImGui.AddFontFromFileTTF(fonts, RUTA_ICONOS, TAM_BASE, cfg, C_NULL)
            ICONOS_OK[] = true
        end
        if isfile(RUTA_NEGRITA)
            FUENTE_NEGRITA[] = CImGui.AddFontFromFileTTF(fonts, RUTA_NEGRITA, TAM_BASE, C_NULL, C_NULL)
        end
    catch e
        @warn "No se pudieron cargar las fuentes" exception = e
    end
end

# Ejecuta f con otra fuente o tamaño; negrita = false usa la normal
function con_fuente(f, tam = TAM_BASE; negrita = false)
    fuente = negrita && FUENTE_NEGRITA[] != C_NULL ? FUENTE_NEGRITA[] : FUENTE_NORMAL[]
    CImGui.PushFont(fuente == C_NULL ? C_NULL : fuente, Float32(tam))
    try
        return f()
    finally
        CImGui.PopFont()
    end
end
texto_grande(s, tam = 24f0; negrita = true, col = TEXTO_COL) =
    con_fuente(() -> texto_color(col, s), tam; negrita)
texto_negrita(s; col = TEXTO_COL) = con_fuente(() -> texto_color(col, s); negrita = true)

# Iconos (Segoe MDL2 Assets, zona de uso privado de Unicode)
const ICONOS = Dict{Symbol,Char}(
    :inicio => '\ue80f', :datos => '\ue9d9', :modelo => '\ue8ef', :comparar => '\ue8f1',
    :optim => '\ue713',  :result => '\ue8a5', :fem => '\ue7c1',  :play => '\ue768',
    :guardar => '\ue74e', :carpeta => '\ue838', :refrescar => '\ue72c', :copiar => '\ue8c8',
    :borrar => '\ue74d', :mas => '\ue710', :info => '\ue946', :aviso => '\ue7ba',
    :ok => '\ue73e', :error => '\ue711', :consola => '\ue756', :grafico => '\ue9d2',
    :abrir => '\ue8e5', :reset => '\ue777', :historial => '\ue81c',
    :arriba => '\ue70e', :abajo => '\ue70d', :materiales => '\ue8fd',
    :imagen => '\ue91b')
ic(k) = ICONOS_OK[] && haskey(ICONOS, k) ? string(ICONOS[k], "  ") : ""

# Tema
function _color!(st, idx, col)
    p = Ptr{ImVec4}(st.Colors) + Int(idx) * sizeof(ImVec4)
    unsafe_store!(p, col)
end

function aplicar_tema!()
    CImGui.StyleColorsLight()
    st = CImGui.GetStyle()
    st.WindowPadding     = ImVec2(16f0, 14f0)
    st.FramePadding      = ImVec2(9f0, 5f0)
    st.CellPadding       = ImVec2(8f0, 5f0)
    st.ItemSpacing       = ImVec2(9f0, 7f0)
    st.ItemInnerSpacing  = ImVec2(6f0, 5f0)
    st.IndentSpacing     = 18f0
    st.ScrollbarSize     = 13f0
    st.GrabMinSize       = 10f0
    st.WindowRounding    = 0f0
    st.ChildRounding     = 8f0
    st.FrameRounding     = 5f0
    st.PopupRounding     = 6f0
    st.ScrollbarRounding = 8f0
    st.GrabRounding      = 5f0
    st.TabRounding       = 6f0
    st.WindowBorderSize  = 0f0
    st.ChildBorderSize   = 1f0
    st.FrameBorderSize   = 1f0
    st.PopupBorderSize   = 1f0
    st.SeparatorTextBorderSize = 2f0
    C = CImGui
    for (i, c) in (
            (C.ImGuiCol_Text, TEXTO_COL),               (C.ImGuiCol_TextDisabled, GRIS),
            (C.ImGuiCol_WindowBg, FONDO),               (C.ImGuiCol_ChildBg, ImVec4(0f0, 0f0, 0f0, 0f0)),
            (C.ImGuiCol_PopupBg, BLANCO),               (C.ImGuiCol_Border, BORDE),
            (C.ImGuiCol_FrameBg, BLANCO),               (C.ImGuiCol_FrameBgHovered, ImVec4(0.96f0, 0.97f0, 1f0, 1f0)),
            (C.ImGuiCol_FrameBgActive, AZUL_SUAVE),
            (C.ImGuiCol_Button, ImVec4(0.92f0, 0.93f0, 0.95f0, 1f0)),
            (C.ImGuiCol_ButtonHovered, ImVec4(0.86f0, 0.89f0, 0.94f0, 1f0)),
            (C.ImGuiCol_ButtonActive, ImVec4(0.80f0, 0.85f0, 0.93f0, 1f0)),
            (C.ImGuiCol_Header, AZUL_SUAVE),            (C.ImGuiCol_HeaderHovered, ImVec4(0.84f0, 0.89f0, 0.98f0, 1f0)),
            (C.ImGuiCol_HeaderActive, ImVec4(0.78f0, 0.85f0, 0.97f0, 1f0)),
            (C.ImGuiCol_CheckMark, AZUL),               (C.ImGuiCol_SliderGrab, AZUL),
            (C.ImGuiCol_SliderGrabActive, AZUL_HOVER),
            (C.ImGuiCol_Separator, BORDE),              (C.ImGuiCol_SeparatorHovered, AZUL),
            (C.ImGuiCol_Tab, ImVec4(0.90f0, 0.92f0, 0.95f0, 1f0)),
            (C.ImGuiCol_TabHovered, ImVec4(0.84f0, 0.89f0, 0.98f0, 1f0)),
            (C.ImGuiCol_TabSelected, BLANCO),           (C.ImGuiCol_TabSelectedOverline, AZUL),
            (C.ImGuiCol_TableHeaderBg, ImVec4(0.93f0, 0.945f0, 0.965f0, 1f0)),
            (C.ImGuiCol_TableBorderStrong, BORDE),
            (C.ImGuiCol_TableBorderLight, ImVec4(0.90f0, 0.91f0, 0.93f0, 1f0)),
            (C.ImGuiCol_TableRowBg, ImVec4(0f0, 0f0, 0f0, 0f0)),
            (C.ImGuiCol_TableRowBgAlt, ImVec4(0.965f0, 0.972f0, 0.982f0, 1f0)),
            (C.ImGuiCol_PlotHistogram, AZUL),
            (C.ImGuiCol_ScrollbarBg, ImVec4(0f0, 0f0, 0f0, 0f0)),
            (C.ImGuiCol_TextSelectedBg, ImVec4(0.70f0, 0.80f0, 0.97f0, 1f0)))
        _color!(st, i, c)
    end
    try
        ps = ImPlot.GetStyle()
        ps.PlotPadding    = ImVec2(12f0, 12f0)
        ps.LegendPadding  = ImVec2(12f0, 12f0)
        ps.PlotBorderSize = 1f0
        unsafe_store!(Ptr{ImVec4}(ps.Colors) + Int(ImPlot.ImPlotCol_FrameBg) * sizeof(ImVec4),
                      ImVec4(0f0, 0f0, 0f0, 0f0))
        unsafe_store!(Ptr{ImVec4}(ps.Colors) + Int(ImPlot.ImPlotCol_PlotBg) * sizeof(ImVec4), BLANCO)
    catch e
        @warn "No se pudo ajustar el estilo de ImPlot" exception = e
    end
end

# Estado compartido
const LOG_LOCK  = ReentrantLock()
const LOG_HIST  = String["Listo. Elige una sección en la barra de la izquierda."]
const PENDIENTE = Ref("")                    # línea de stdout aún sin terminar
const STATUS    = Ref("Listo")
const OCUPADO   = Threads.Atomic{Bool}(false)
const TAREA_T0  = Ref(0.0)                   # inicio de la tarea en curso
const TAREA_TIT = Ref("")                    # título de la tarea en curso
const PAGINA    = Ref(:inicio)
const RES       = Ref{Any}(nothing)          # último resultado calculado
const FRAME     = Ref(0)
const COLA      = Channel{Function}(Inf)     # closures que deben correr en el hilo de la GUI
const DIFERIDAS = Tuple{Int,Function}[]      # lo mismo, pero esperando N fotogramas (solo hilo de la GUI)
const ULTIMO_ERR = Ref("")
const LOG_ABIERTO = Ref(false)               # panel de registro desplegado
const LOG_ERRORES = Threads.Atomic{Int}(0)   # errores llegados desde la última vez que se abrió

# Guardado automático del log (se recuerda entre sesiones)
const RUTA_CFG_AUTOLOG = joinpath(ROOT, "Logs", "_autoguardado.cfg")

function leer_cfg_autolog()
    try
        isfile(RUTA_CFG_AUTOLOG) && return strip(read(RUTA_CFG_AUTOLOG, String)) != "0"
    catch
    end
    return true                                # por defecto: activado
end

const AUTOGUARDAR = Ref(leer_cfg_autolog())

function guardar_cfg_autolog()
    try
        mkpath(dirname(RUTA_CFG_AUTOLOG))
        write(RUTA_CFG_AUTOLOG, AUTOGUARDAR[] ? "1" : "0")
    catch
    end
end

# Log
function limpiar_linea(l)
    l = replace(String(l), r"\e\[[0-9;?]*[A-Za-z]" => "")
    if occursin('\r', l)
        partes = filter(!isempty, split(l, '\r'))
        l = isempty(partes) ? "" : String(last(partes))
    end
    l = replace(l, '\t' => "    ")
    return length(l) > 400 ? first(l, 397) * "..." : l
end

const LOG_VER = Threads.Atomic{Int}(0)

function anadir_lineas!(lineas)
    isempty(lineas) && return
    n_err = 0
    lock(LOG_LOCK) do
        for l in lineas
            ll = limpiar_linea(l)
            push!(LOG_HIST, ll)
            (startswith(ll, "[ERROR]") || startswith(ll, "[CRASH]")) && (n_err += 1)
        end
    end
    n_err > 0 && Threads.atomic_add!(LOG_ERRORES, n_err)
    Threads.atomic_add!(LOG_VER, 1)
end

function limpiar_log!()
    lock(() -> empty!(LOG_HIST), LOG_LOCK)
    LOG_ERRORES[] = 0
    Threads.atomic_add!(LOG_VER, 1)
end

function log!(s)
    s = String(s)
    isempty(strip(s)) && return
    anadir_lineas!(split(rstrip(s), '\n'))
end

# Une los trozos de stdout hasta completar cada línea. Bajo LOG_LOCK porque el lector del pipe y el cierre de la tarea pueden llamarla a la vez
function log_stream!(chunk; final = false)
    lock(LOG_LOCK) do
        txt    = replace(PENDIENTE[] * String(chunk), "\r\n" => "\n")
        partes = split(txt, '\n'; keepempty = true)
        PENDIENTE[] = String(partes[end])
        completas = String.(partes[1:end-1])
        if final && !isempty(PENDIENTE[])
            push!(completas, PENDIENTE[])
            PENDIENTE[] = ""
        end
        anadir_lineas!(completas)
    end
end

# Guardado del log (manual, periódico y al cerrar o caerse)
const RUTA_AUTOLOG     = joinpath(ROOT, "Logs", "_autoguardado.txt")
const LOG_GUARDADO_VER = Ref(-1)
const AUTOGUARDADO_T   = Ref(0.0)
const CIERRE_GUARDADO  = Ref(false)

# Escritura atómica: primero a .tmp y luego se renombra
function volcar_log(ruta)
    mkpath(dirname(ruta))
    texto = lock(() -> join(LOG_HIST, "\n") * "\n", LOG_LOCK)
    tmp = ruta * ".tmp"
    write(tmp, texto)
    mv(tmp, ruta; force = true)
    return ruta
end

function guardar_log!()
    nombre = Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS") * "_log.txt"
    ruta   = joinpath(ROOT, "Logs", nombre)
    try
        volcar_log(ruta)
        STATUS[] = "[OK] Registro guardado en " * ruta
    catch e
        log!("[ERROR] No se pudo guardar: " * sprint(showerror, e))
    end
end

# Autoguardado periódico (solo si el log ha cambiado); cubre cierres bruscos
function autoguardar_log!()
    AUTOGUARDAR[] || return
    ver = LOG_VER[]
    ver == LOG_GUARDADO_VER[] && return
    try
        volcar_log(RUTA_AUTOLOG)
        LOG_GUARDADO_VER[] = ver
    catch
    end
end

# Guardado final al cerrar o caerse; solo una vez
function guardar_log_cierre!(motivo = "cierre")
    AUTOGUARDAR[] || return
    CIERRE_GUARDADO[] && return
    CIERRE_GUARDADO[] = true
    try
        log_stream!(""; final = true)     # vuelca la línea de stdout pendiente
        nombre = Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS") * "_log_$(motivo).txt"
        volcar_log(joinpath(ROOT, "Logs", nombre))
        rm(RUTA_AUTOLOG; force = true)    # si queda _autoguardado.txt, hubo un cierre brusco
    catch
    end
end

# stderr a Logs/<fecha>_stderr.txt: los mensajes de un fallo nativo no llegan al log de la GUI. Si la sesión acaba bien y está vacío, se borra
const STDERR_ORIG = Ref{Any}(nothing)
const STDERR_IO   = Ref{Any}(nothing)
const RUTA_STDERR = Ref("")

function abrir_stderr!()
    try
        mkpath(joinpath(ROOT, "Logs"))
        ruta = joinpath(ROOT, "Logs", Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS") * "_stderr.txt")
        io = open(ruta, "w")
        println("  stderr → ", ruta, "  (aquí queda el error si Julia muere de golpe)")
        STDERR_ORIG[] = stderr
        redirect_stderr(io)
        STDERR_IO[] = io
        RUTA_STDERR[] = ruta
    catch e
        @warn "No se pudo redirigir stderr a un archivo" exception = e
    end
end

volcar_stderr!() = (io = STDERR_IO[]; io === nothing || try flush(io) catch end)

function cerrar_stderr!()
    io = STDERR_IO[]
    io === nothing && return
    STDERR_IO[] = nothing
    try
        flush(io)
        STDERR_ORIG[] === nothing || redirect_stderr(STDERR_ORIG[])
        close(io)
        filesize(RUTA_STDERR[]) == 0 && rm(RUTA_STDERR[]; force = true)
    catch
    end
end

copiar_log!() =(CImGui.SetClipboardText(lock(() -> join(LOG_HIST, "\n"), LOG_LOCK));
                 STATUS[] = "[OK] Registro copiado al portapapeles")

# Tareas
seguro(f) = try
    f()
catch e
    e isa InterruptException && rethrow()
    log!("[ERROR] " * sprint(showerror, e))
end

function grafico_externo(simbolo::Symbol, dato)
    tmp = tempname() * ".jls"
    serialize(tmp, dato)
    script = tempname() * ".jl"
    write(script, """
        using Serialization
        include($(repr(joinpath(APP_DIR, "main.jl"))))
        d = deserialize($(repr(tmp)))
        r = dibujar($(repr(simbolo)), d)
        wait(r)
    """)
    proyecto = dirname(Base.active_project())
    run(`$(Base.julia_cmd()) --project=$proyecto $script`; wait = false)
    log!("Gráfico abierto en una ventana aparte (la primera vez tarda en cargar GLMakie).")
end

# Lanza en el grupo :interactive si existe, para que el lector del log no espere a los hilos de cálculo
spawn_ui(f) = Threads.nthreads(:interactive) > 0 ? (Threads.@spawn :interactive f()) :
                                                    (Threads.@spawn f())

diferir!(f, n = 2) = push!(DIFERIDAS, (FRAME[] + n, f))

function drenar!()
    while isready(COLA)
        seguro(take!(COLA))
    end
    i = 1
    while i <= length(DIFERIDAS)
        if FRAME[] >= DIFERIDAS[i][1]
            f = DIFERIDAS[i][2]
            deleteat!(DIFERIDAS, i)
            seguro(f)
        else
            i += 1
        end
    end
end

function terminar_tarea!(ok, titulo, t0)
    OCUPADO[] = false
    STATUS[]  = (ok ? "[OK] " : "[FALLO] ") * titulo * @sprintf(" (%.1f s)", time() - t0)
end

# hilo = true: f corre en otro hilo y su stdout va al log. hilo = false: corre en el hilo de la GUI (ventanas, Makie)
# y la interfaz se congela mientras dura. then(valor) se ejecuta en el hilo de la GUI al terminar sin error.
function tarea(f, titulo; hilo = true, then = nothing)
    if OCUPADO[]
        log!("[!] Ya hay una tarea en curso («$(TAREA_TIT[])»); espera a que termine.")
        return
    end
    OCUPADO[] = true
    STATUS[]  = "[...] $titulo"
    t0 = time()
    TAREA_T0[] = t0; TAREA_TIT[] = String(titulo)
    if hilo
        Threads.@spawn begin
            old = stdout
            rd, wr = redirect_stdout()
            lector = spawn_ui(() -> while !eof(rd)
                log_stream!(String(readavailable(rd)))
            end)
            ok, val = true, nothing
            # Con este logger @warn y @error van al log de la GUI en vez de a la terminal; lo heredan las tareas que lance f
            logger = Logging.ConsoleLogger(wr, Logging.Info)
            try
                val = Logging.with_logger(f, logger)
            catch e
                ok = false
                log!("[ERROR] «$titulo»: " * sprint(showerror, e))
            finally
                redirect_stdout(old)
                close(wr)
                # El lector vive en el hilo de la GUI: hay que darle tiempo a vaciar el pipe
                timedwait(() -> istaskdone(lector), 10.0) == :timed_out &&
                    log!("[!] El lector del log no terminó a tiempo; pueden faltar líneas.")
                log_stream!(""; final = true)
            end
            terminar_tarea!(ok, titulo, t0)
            ok && then !== nothing && put!(COLA, () -> then(val))
        end
    else
        diferir!() do                       # deja que se pinte el estado antes de bloquear
            ok, val = true, nothing
            try
                val = f()
            catch e
                e isa InterruptException && rethrow()
                ok = false
                log!("[ERROR] «$titulo»: " * sprint(showerror, e))
            end
            terminar_tarea!(ok, titulo, t0)
            ok && then !== nothing && seguro(() -> then(val))
        end
    end
    return nothing
end

# Componentes
const FLT_MIN = floatmin(Float32)

btn(label; w = 0, h = 0) = CImGui.Button(label, ImVec2(Float32(w), Float32(h)))

# Botón con color de fondo y texto blanco; los colores de hover salen del base
function btn_color(label, col; w = 0, h = 0)
    claro(c, k) = ImVec4(min(1f0, c.x + k), min(1f0, c.y + k), min(1f0, c.z + k), c.w)
    CImGui.PushStyleColor(CImGui.ImGuiCol_Button, col)
    CImGui.PushStyleColor(CImGui.ImGuiCol_ButtonHovered, claro(col, 0.07f0))
    CImGui.PushStyleColor(CImGui.ImGuiCol_ButtonActive, claro(col, -0.05f0))
    CImGui.PushStyleColor(CImGui.ImGuiCol_Text, BLANCO)
    CImGui.PushStyleColor(CImGui.ImGuiCol_Border, ImVec4(0f0, 0f0, 0f0, 0f0))
    r = btn(label; w, h)
    CImGui.PopStyleColor(5)
    return r
end

# Botón de acción principal: se desactiva mientras hay una tarea y explica por qué
function btn_accion(label; col = AZUL, w = 0, h = 36, desactivado = false, motivo = "")
    bloqueado = OCUPADO[] || desactivado
    CImGui.BeginDisabled(bloqueado)
    r = btn_color(label, col; w, h)
    CImGui.EndDisabled()
    if bloqueado && CImGui.IsItemHovered(CImGui.ImGuiHoveredFlags_AllowWhenDisabled)
        tooltip(OCUPADO[] ? "Hay una tarea en marcha («$(TAREA_TIT[])»). Espera a que termine." : motivo)
    end
    return r && !bloqueado
end

# Etiqueta de color (estado, tipo...). No es un botón, así que no tiene ID y el texto se puede repetir
function insignia(txt, col = AZUL; fondo = nothing)
    bg  = fondo === nothing ? ImVec4(col.x, col.y, col.z, 0.14f0) : fondo
    ts  = CImGui.CalcTextSize(txt)
    pad = ImVec2(8f0, 2f0)
    alto = CImGui.GetFrameHeight()           # centrada en la altura de un control...
    CImGui.AlignTextToFramePadding()         # ...igual que el texto que siga en la línea
    p  = CImGui.GetCursorScreenPos()
    y0 = p.y + (alto - ts.y - 2pad.y) / 2
    dl = CImGui.GetWindowDrawList()
    CImGui.AddRectFilled(dl, ImVec2(p.x, y0), ImVec2(p.x + ts.x + 2pad.x, y0 + ts.y + 2pad.y),
                         CImGui.ColorConvertFloat4ToU32(bg), 10f0)
    CImGui.AddText(dl, ImVec2(p.x + pad.x, y0 + pad.y), CImGui.ColorConvertFloat4ToU32(col), String(txt))
    CImGui.Dummy(ImVec2(ts.x + 2pad.x, alto))
end

# Marcador "(?)" con ayuda al pasar el ratón
function ayuda(txt)
    isempty(txt) && return
    CImGui.SameLine()
    texto_gris(ICONOS_OK[] ? string(ICONOS[:info]) : "(?)")
    CImGui.IsItemHovered() && tooltip(txt)
end
# Tooltip del último elemento dibujado
pista(txt) = (!isempty(txt) && CImGui.IsItemHovered(CImGui.ImGuiHoveredFlags_AllowWhenDisabled) && tooltip(txt))

# Buffers de texto: Vector{UInt8} terminado en 0.
function nuevo_buf(s = ""; n = 256)
    b = zeros(UInt8, n)
    u = codeunits(String(s))
    m = min(length(u), n - 1)
    b[1:m] .= u[1:m]
    return b
end
function buf_str(b)
    i = findfirst(==(0x00), b)
    return String(b[1:(i === nothing ? length(b) : i - 1)])
end
# w > 0: ancho en píxeles; w < 0: hasta el borde menos |w|; w = 0: ancho por defecto
function entrada!(label, b; w = 150, pista = "")
    CImGui.SetNextItemWidth(Float32(w))
    return isempty(pista) ? CImGui.InputText(label, b, length(b)) :
                            CImGui.InputTextWithHint(label, pista, b, length(b))
end

etiqueta(txt; x = 170) = (CImGui.AlignTextToFramePadding(); texto(txt); CImGui.SameLine(Float32(x)))

titulo(txt) = texto_grande(txt, 26f0)

# Cabecera de cada página: título, qué hace y qué lee y escribe
function cabecera_pagina(tit, desc = ""; lee = "", escribe = "")
    texto_grande(tit, 27f0)
    isempty(desc) || gris_ajustado(desc)
    if !isempty(lee) || !isempty(escribe)
        CImGui.Spacing()
        if !isempty(lee)
            insignia("LEE", AZUL); CImGui.SameLine(); texto_gris(lee)
            isempty(escribe) || CImGui.SameLine(0f0, 24f0)
        end
        if !isempty(escribe)
            insignia("ESCRIBE", VERDE); CImGui.SameLine(); texto_gris(escribe)
        end
    end
    CImGui.Spacing(); CImGui.Spacing()
end

# Título de sección dentro de una página o tarjeta
seccion(txt) = (CImGui.Spacing(); con_fuente(() -> CImGui.SeparatorText(txt); negrita = true))

# Tarjeta: panel blanco con borde y título; alto = 0 se ajusta al contenido
function tarjeta(f, id, tit = ""; alto = 0, ancho = 0, sub = "")
    CImGui.PushStyleColor(CImGui.ImGuiCol_ChildBg, BLANCO)
    CImGui.PushStyleVar(CImGui.ImGuiStyleVar_WindowPadding, ImVec2(16f0, 12f0))
    flags = CImGui.ImGuiChildFlags_Borders | CImGui.ImGuiChildFlags_AlwaysUseWindowPadding
    alto == 0 && (flags |= CImGui.ImGuiChildFlags_AutoResizeY)
    # Con AutoResizeY, BeginChild devuelve false el primer fotograma: el contenido se envía igual para que llegue a medir su alto
    vis = CImGui.BeginChild(id, ImVec2(Float32(ancho), Float32(alto)), flags)
    CImGui.PopStyleVar()
    try
        if !isempty(tit)
            texto_negrita(tit)
            isempty(sub) || gris_ajustado(sub)
            CImGui.Spacing()
        end
        f()
    finally
        CImGui.EndChild()
        CImGui.PopStyleColor()
    end
end

# Ancho de una columna cuando se reparten n en la fila (para tarjetas lado a lado)
function ancho_col(n = 2; gap = 12f0)
    disp = CImGui.GetContentRegionAvail().x
    return max(120f0, (disp - gap * (n - 1)) / n)
end

# Tablas
const TABLA_FLAGS = CImGui.ImGuiTableFlags_RowBg | CImGui.ImGuiTableFlags_BordersInnerH |
                    CImGui.ImGuiTableFlags_BordersOuter | CImGui.ImGuiTableFlags_SizingStretchProp |
                    CImGui.ImGuiTableFlags_PadOuterX

# columnas: nombres, o (nombre, ancho) con ancho > 0 fijo en píxeles y < 0 peso relativo
function tabla(f, id, columnas; flags = TABLA_FLAGS, alto = 0, cabecera = true)
    n = length(columnas)
    fl = flags
    alto > 0 && (fl |= CImGui.ImGuiTableFlags_ScrollY)
    CImGui.BeginTable(id, n, fl, ImVec2(0f0, Float32(alto))) || return
    try
        for c in columnas
            nombre, w = c isa Tuple ? c : (c, 0)
            if w > 0
                CImGui.TableSetupColumn(nombre, CImGui.ImGuiTableColumnFlags_WidthFixed, Float32(w))
            else
                CImGui.TableSetupColumn(nombre, CImGui.ImGuiTableColumnFlags_WidthStretch,
                                        Float32(w < 0 ? -w : 1))
            end
        end
        alto > 0 && CImGui.TableSetupScrollFreeze(0, 1)
        cabecera && CImGui.TableHeadersRow()
        f()
    finally
        CImGui.EndTable()
    end
end
fila!() = CImGui.TableNextRow()
col!()  = CImGui.TableNextColumn()
llenar!() = CImGui.SetNextItemWidth(-FLT_MIN)       # el siguiente widget ocupa la celda

# "Etiqueta [unidad]" -> ("Etiqueta", "unidad")
function partir_unidad(etq)
    m = match(r"^(.*?)\s*\[([^\]]*)\]\s*$", String(etq))
    m === nothing ? (strip(String(etq)), "") : (strip(m.captures[1]), m.captures[2])
end

# Fila de parámetro: etiqueta (con ayuda al pasar el ratón) | widget | unidad
function fila_param(widget, etq, unidad = "", ayuda_txt = "")
    fila!(); col!()
    CImGui.AlignTextToFramePadding(); texto(etq)
    pista(ayuda_txt)
    col!(); llenar!(); widget()
    col!(); CImGui.AlignTextToFramePadding(); texto_gris(unidad)
end

# Tabla de parámetros con buffers de texto. filas: (clave, "Texto [unidad]", ...); bufs[clave] es el buffer
function tabla_param(id, filas, bufs; ayudas = Dict{Symbol,String}(), prefijo = id, ancho_valor = 150)
    hay_unidad = any(f -> !isempty(partir_unidad(f[2])[2]), filas)
    cols = hay_unidad ? [("Parámetro", -3), ("Valor", ancho_valor), ("Unidad", 52)] :
                        [("Parámetro", -3), ("Valor", ancho_valor)]
    tabla(id, cols) do
        for f in filas
            k, etq = f[1], f[2]
            nombre, unidad = partir_unidad(etq)
            fila!(); col!()
            CImGui.AlignTextToFramePadding(); texto(nombre)
            pista(get(ayudas, k, "") * (isempty(get(ayudas, k, "")) ? nombre : ""))   # el nombre completo, por si se corta
            col!(); llenar!()
            CImGui.InputText("##" * prefijo * "_" * string(k), bufs[k], length(bufs[k]))
            if hay_unidad
                col!(); CImGui.AlignTextToFramePadding(); texto_gris(unidad)
            end
        end
    end
end

# Rejilla por bandas: cada fila es una lista "a,b,c" en un buffer, que se reescribe entero al editar una celda
const REJILLAS = Dict{String,Any}()
function rejilla_bandas!(id, bandas, filas; ancho_etq = 210, ancho_celda = 0)
    nb = length(bandas)
    nb == 0 && return
    cols = Any[("", ancho_etq)]
    append!(cols, [(string(b), ancho_celda) for b in bandas])
    fl = CImGui.ImGuiTableFlags_RowBg | CImGui.ImGuiTableFlags_BordersOuter |
         CImGui.ImGuiTableFlags_BordersInnerV | CImGui.ImGuiTableFlags_SizingStretchSame |
         CImGui.ImGuiTableFlags_PadOuterX
    tabla(id, cols; flags = fl) do
        for (i, (etq, buf)) in enumerate(filas)
            fuente = buf_str(buf)
            clave = id * "#" * string(i)
            cache = get(REJILLAS, clave, nothing)
            if cache === nothing || cache.src != fuente || length(cache.celdas) != nb
                vals = split(replace(fuente, ';' => ','), ','; keepempty = true)
                vals = [strip(v) for v in vals]
                celdas = [nuevo_buf(j <= length(vals) ? vals[j] : ""; n = 24) for j in 1:nb]
                cache = (src = fuente, celdas = celdas)
                REJILLAS[clave] = cache
            end
            fila!(); col!()
            CImGui.AlignTextToFramePadding(); texto(etq)
            cambio = false
            for j in 1:nb
                col!(); llenar!()
                CImGui.InputText("##" * clave * "_" * string(j), cache.celdas[j], length(cache.celdas[j])) &&
                    (cambio = true)
            end
            if cambio
                nuevo = join(strip.(buf_str.(cache.celdas)), ",")
                u = codeunits(nuevo); m = min(length(u), length(buf) - 1)
                fill!(buf, 0x00); buf[1:m] .= u[1:m]
                REJILLAS[clave] = (src = buf_str(buf), celdas = cache.celdas)
            end
        end
    end
end

# Avisos junto a los botones (además del registro)
const AVISOS = Dict{String,Tuple{Symbol,String,Float64}}()

function avisar!(clave, txt; tipo = :error)
    AVISOS[clave] = (tipo, String(txt), time())
    pref = tipo === :error ? "[ERROR] " : tipo === :aviso ? "[!] " : ""
    log!(pref * String(txt))
end
quitar_aviso!(clave) = delete!(AVISOS, clave)

function mostrar_aviso(clave; duracion = 30.0)
    a = get(AVISOS, clave, nothing)
    a === nothing && return
    tipo, txt, t = a
    if tipo !== :error && time() - t > duracion
        delete!(AVISOS, clave); return
    end
    col = tipo === :error ? ROJO : tipo === :aviso ? NARANJA : VERDE
    k   = tipo === :error ? :error : tipo === :aviso ? :aviso : :ok
    CImGui.PushStyleColor(CImGui.ImGuiCol_Text, col)
    texto_ajustado(ic(k) * txt)
    CImGui.PopStyleColor()
end

# Validación previa: si falla, aviso junto al botón y no se lanza nada
function validar(f, clave)
    try
        v = f()
        quitar_aviso!(clave)
        return v
    catch e
        e isa InterruptException && rethrow()
        avisar!(clave, e isa ErrorException ? e.msg : sprint(showerror, e))
        return nothing
    end
end

function combo!(label, items, sel::Base.RefValue{Int}; w = 220)
    isempty(items) && return false
    sel[] = clamp(sel[], 1, length(items))
    cambio = false
    CImGui.SetNextItemWidth(Float32(w))
    if CImGui.BeginCombo(label, string(items[sel[]]))
        for (i, it) in enumerate(items)
            if CImGui.Selectable(string(it) * "##" * string(i), i == sel[])
                cambio = sel[] != i
                sel[] = i
            end
        end
        CImGui.EndCombo()
    end
    return cambio
end

etiqueta_banda(f) = f isa Real && isinteger(f) ? string(Int(round(f))) : string(f)
banda_corta(f) = (x = Float64(f); x >= 1000 ? (isinteger(x / 1000) ? "$(Int(div(x, 1000)))k" : "$(round(x / 1000; digits = 2))k") : string(Int(round(x))))

# Frecuencias del eje X como Float64 (si no se pueden interpretar, usa 1:n)
function xfreq(res)
    n  = length(res.ab)
    xs = [f isa Real ? Float64(f) : something(tryparse(Float64, string(f)), NaN) for f in res.fb]
    return any(isnan, xs) ? collect(1.0:n) : xs
end

# Gráficos (ImPlot)
const PALETA = [ImVec4(0.14f0,0.39f0,0.80f0,1f0), ImVec4(0.84f0,0.25f0,0.22f0,1f0),
                ImVec4(0.13f0,0.58f0,0.35f0,1f0), ImVec4(0.90f0,0.56f0,0.08f0,1f0),
                ImVec4(0.55f0,0.32f0,0.75f0,1f0), ImVec4(0.10f0,0.62f0,0.70f0,1f0),
                ImVec4(0.45f0,0.47f0,0.52f0,1f0), ImVec4(0.60f0,0.40f0,0.22f0,1f0),
                ImVec4(0.90f0,0.40f0,0.65f0,1f0), ImVec4(0.55f0,0.62f0,0.12f0,1f0),
                ImVec4(0.30f0,0.25f0,0.60f0,1f0)]
color_serie(i) = PALETA[mod1(i, length(PALETA))]
const PLOT_SIG = Dict{String,UInt}()

a_float(v) = [x isa Real ? Float64(x) : something(tryparse(Float64, string(x)), NaN) for x in v]

function serie_valida(xs, ys; positivos = false)
    x = a_float(xs); y = a_float(ys)
    n = min(length(x), length(y))
    m = [isfinite(x[i]) && isfinite(y[i]) && (!positivos || x[i] > 0) for i in 1:n]
    return x[1:n][m], y[1:n][m]
end

# Estilo de una serie (ImPlot >= 0.8 usa ImPlotSpec; SetNextLineStyle ya no existe)
function spec(col; grosor = 2.2f0, marcas = true, tam = 4.5f0, relleno = 0.25f0, sin_leyenda = false)
    ImPlot.ImPlotSpec(LineColor = col, LineWeight = Float32(grosor), FillColor = col,
                      FillAlpha = Float32(relleno),
                      Marker = Int32(marcas ? Int(ImPlot.ImPlotMarker_Circle) : Int(ImPlot.ImPlotMarker_None)),
                      MarkerSize = Float32(tam), MarkerFillColor = col, MarkerLineColor = col,
                      Flags = Int32(sin_leyenda ? Int(ImPlot.ImPlotItemFlags_NoLegend) : 0))
end

linea!(nombre, xs, ys, col; kw...) = ImPlot.PlotLine(nombre, xs, ys; spec = spec(col; kw...))

# Reajusta X solo cuando cambian los datos (sig); si no, respeta el zoom
function ajustar_x!(id, sig, x0, x1; log = false)
    cambio = get(PLOT_SIG, id, UInt(0)) != sig
    PLOT_SIG[id] = sig
    x1 <= x0 && (x1 = x0 + 1)
    lo, hi = log ? (x0 * 0.85, x1 * 1.15) : (x0 - 0.02*(x1-x0), x1 + 0.02*(x1-x0))
    ImPlot.SetupAxisLimits(ImPlot.ImAxis_X1, lo, hi,
                           cambio ? CImGui.ImGuiCond_Always : CImGui.ImGuiCond_Once)
end

# Marcas del eje X en las bandas de octava (eje logarítmico)
const OCTAVAS = [63.0, 125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0, 8000.0]
function ticks_octava!(x0, x1)
    v = [f for f in OCTAVAS if x0 * 0.8 <= f <= x1 * 1.25]
    isempty(v) && return
    try
        ImPlot.SetupAxisTicks(ImPlot.ImAxis_X1, v, length(v), banda_corta.(v))
    catch
    end
end

# Dibuja una o varias curvas de absorción por bandas
function plot_alfas(id, curvas; tam = ImVec2(-1f0, -1f0), titulo_plot = "", colores = nothing)
    datos = [(string(n), serie_valida(xfreq(r), r.ab; positivos = true)...) for (n, r) in curvas]
    xs_all = reduce(vcat, (d[2] for d in datos); init = Float64[])
    if isempty(xs_all)
        texto_gris("Sin datos válidos que dibujar.")
        return
    end
    x0, x1 = extrema(xs_all)
    sig = hash((x0, x1, [d[1] for d in datos]))
    if ImPlot.BeginPlot((isempty(titulo_plot) ? id : titulo_plot) * "###" * id, tam)
        try
            ImPlot.SetupAxes("Frecuencia (Hz)", "Coeficiente de absorción α")
            ImPlot.SetupAxisScale(ImPlot.ImAxis_X1, ImPlot.ImPlotScale_Log10)
            ajustar_x!(id, sig, x0, x1; log = true)
            ticks_octava!(x0, x1)
            ImPlot.SetupAxisLimits(ImPlot.ImAxis_Y1, 0.0, 1.05)
            ImPlot.SetupLegend(ImPlot.ImPlotLocation_NorthWest)
            for (i, (nombre, xs, ys)) in enumerate(datos)
                col = colores === nothing ? color_serie(i) : colores[i]
                linea!(nombre, xs, ys, col)
            end
        finally
            ImPlot.EndPlot()
        end
    end
end

# Persistencia de cálculos (JSON)

const RESULTADOS   = joinpath(ROOT, "Resultados")
const DIR_CALCULOS = joinpath(RESULTADOS, "Calculos")
mkpath(DIR_CALCULOS)

# NamedTuple de resultados <-> JSON
a_json(x::NamedTuple)     = Dict{String,Any}(string(k) => a_json(v) for (k, v) in pairs(x))
a_json(x::AbstractDict)   = Dict{String,Any}(string(k) => a_json(v) for (k, v) in x)
a_json(x::AbstractVector) = Any[a_json(v) for v in x]
a_json(x::Symbol)         = string(x)
a_json(x::AbstractString) = String(x)
a_json(x::Bool)           = x
a_json(x::Real)           = isfinite(x) ? x : nothing      # NaN/Inf -> null
a_json(::Nothing)         = nothing
a_json(x)                 = string(x)

function vec_json(v)
    x = [e === nothing ? NaN : e for e in v]
    return all(e -> e isa Real, x) ? Float64.(x) : identity.(x)
end

function de_json_p(d)
    pr = Pair{Symbol,Any}[]
    for (k, v) in d
        key = Symbol(k)
        val = key in (:incidence, :react) ? Symbol(v) :
              v isa AbstractString        ? String(v) : v
        push!(pr, key => val)
    end
    return (; pr...)
end

function de_json_res(d)
    pr = Pair{Symbol,Any}[]
    for (k, v) in d
        key = Symbol(k)
        val = key === :p              ? de_json_p(v) :
              v isa JSON3.Array       ? vec_json(v)  :
              v isa AbstractString    ? String(v)    : v
        push!(pr, key => val)
    end
    return (; pr...)
end

nombre_archivo(n) = replace(strip(String(n)), r"[^\w\- ]" => "_")

function guardar_resultado!(nombre, res)
    n    = String(nombre)
    ruta = joinpath(DIR_CALCULOS, nombre_archivo(n) * ".json")
    open(ruta, "w") do io
        JSON3.pretty(io, Dict("nombre" => n, "fecha" => string(Dates.now()),
                              "res" => a_json(res)))
    end
    return ruta
end

function cargar_resultado(ruta)
    d = JSON3.read(read(ruta, String))
    return String(get(d, :nombre, splitext(basename(ruta))[1])) => de_json_res(d[:res])
end

lista_calculos() = isdir(DIR_CALCULOS) ?
    sort(filter(endswith(".json"), readdir(DIR_CALCULOS))) : String[]

const ARCHIVOS_CALC  = String[]
const CALC_ARCH_SEL  = Ref(1)
const COMP_ARCH_SEL  = Ref(1)
function refrescar_calculos!()
    empty!(ARCHIVOS_CALC); append!(ARCHIVOS_CALC, lista_calculos())
    CALC_ARCH_SEL[] = clamp(CALC_ARCH_SEL[], 1, max(1, length(ARCHIVOS_CALC)))
    COMP_ARCH_SEL[] = clamp(COMP_ARCH_SEL[], 1, max(1, length(ARCHIVOS_CALC)))
end

# Guarda en la sesión (para Comparar) y en disco (JSON)
function guardar_en_sesion!(n, res)
    push!(HISTORIA, String(n) => res)
    ruta = guardar_resultado!(n, res)
    refrescar_calculos!()
    log!("Guardado «$n» (hay $(length(HISTORIA)) en la sesión) → $ruta")
    return ruta
end

function cargar_en_sesion!(archivo)
    n, res = cargar_resultado(joinpath(DIR_CALCULOS, archivo))
    push!(HISTORIA, n => res)
    log!("Cargado «$n» en la sesión.")
end

ruta_corta(p) = replace(String(p), ROOT => ".")

# Navegación
# (id, nombre, icono, grupo, constructor, init, descripción corta para Inicio)
const GRUPOS = ["", "1 · DATOS", "2 · MODELO", "3 · AJUSTE", "4 · VALIDACIÓN"]

const PAGINAS = [
    (id = :inicio, nombre = "Inicio",                icono = :inicio,   grupo = 1,
     pagina = () -> pagina_inicio(), init = () -> nothing),
    (id = :mat,    nombre = "Materiales y fichas",   icono = :materiales, grupo = 2,
     pagina = () -> pagina_materiales(), init = () -> asegurar_catalogos!()),
    (id = :mc,     nombre = "Datos y Monte Carlo",   icono = :datos,    grupo = 2,
     pagina = () -> pagina_mc(),     init = () -> init_mc!()),
    (id = :img,    nombre = "Imagen de la placa",    icono = :imagen,   grupo = 2,
     pagina = () -> pagina_img(),    init = () -> init_img!()),
    (id = :calc,   nombre = "Modelo de absorción",   icono = :modelo,   grupo = 3,
     pagina = () -> pagina_modelo(), init = () -> init_cmp!()),
    (id = :comp,   nombre = "Comparar resultados",   icono = :comparar, grupo = 3,
     pagina = () -> pagina_comp(),   init = () -> refrescar_calculos!()),
    (id = :opt,    nombre = "Optimizador",           icono = :optim,    grupo = 4,
     pagina = () -> pagina_opt(),    init = () -> nothing),
    (id = :fit,    nombre = "Resultados del ajuste", icono = :result,   grupo = 4,
     pagina = () -> pagina_fit(),    init = () -> init_fit!()),
    (id = :fem,    nombre = "Validación FEM",        icono = :fem,      grupo = 5,
     pagina = () -> pagina_fem(),    init = () -> nothing),
]

function ir!(p::Symbol)
    PAGINA[] = p
    for pg in PAGINAS
        pg.id == p && seguro(pg.init)
    end
end

# Página: Inicio

const PASOS_INICIO = [
    (1, :mc,   "Residuo del techo",
     "Monte Carlo del residuo de absorción del techo a partir del T30 medido en las aulas 016/013.",
     "Resultados/MonteCarloTecho/"),
    (2, :calc, "Modelo de absorción",
     "Prueba parámetros del material y del plenum y mira α por tercios de octava al instante.",
     "Resultados/Calculos/"),
    (3, :opt,  "Ajuste conjunto",
     "Ajusta a la vez la ficha ISO 354 y el residuo del aula con planes de casos y barridos.",
     "Resultados/Optimizador/ajustes/"),
    (4, :fem,  "Validación FEM",
     "Comprueba el ajuste con el modelo de elementos finitos 2D (proceso aparte, Julia 1.10).",
     "…/fit_results_<plan>/fem/"),
]

function circulo_numero(n, col = AZUL)
    dl = CImGui.GetWindowDrawList()
    p  = CImGui.GetCursorScreenPos()
    r  = 15f0
    c  = ImVec2(p.x + r, p.y + r)
    CImGui.AddCircleFilled(dl, c, r, CImGui.ColorConvertFloat4ToU32(col))
    s = string(n)
    ts = con_fuente(() -> CImGui.CalcTextSize(s), 18f0; negrita = true)
    con_fuente(18f0; negrita = true) do
        CImGui.AddText(dl, ImVec2(c.x - ts.x / 2, c.y - ts.y / 2), CImGui.ColorConvertFloat4ToU32(BLANCO), s)
    end
    CImGui.Dummy(ImVec2(2r, 2r))
end

function fila_estado(nombre, ok, detalle)
    fila!(); col!(); texto(nombre)
    col!(); ok === nothing ? insignia("INFO", GRIS) : ok ? insignia("OK", VERDE) : insignia("REVISAR", NARANJA)
    col!(); texto_gris(detalle)
end

contar_dirs(p) = isdir(p) ? count(d -> isdir(joinpath(p, d)), readdir(p)) : 0

function pagina_inicio()
    cabecera_pagina("Simulador de absorción de un techo poroso suspendido",
        "Modelo Biot-JCAL de la placa porosa con cavidad de plenum acoplada, ajustado a la ficha " *
        "ISO 354 y al residuo de absorción del techo medido en aula (T30). Sigue los cuatro pasos " *
        "en orden; cada uno usa lo que produce el anterior.")

    w = ancho_col(4)
    for (i, (n, id, tit, desc, sale)) in enumerate(PASOS_INICIO)
        i > 1 && CImGui.SameLine(0f0, 12f0)
        tarjeta("paso$n"; ancho = w, alto = 205) do
            circulo_numero(n)
            CImGui.SameLine(); CImGui.AlignTextToFramePadding()
            con_fuente(() -> texto(tit), 18f0; negrita = true)
            CImGui.Spacing()
            gris_ajustado(desc)
            CImGui.Spacing()
            texto_gris(ic(:carpeta) * sale)
            CImGui.SetCursorPosY(CImGui.GetWindowHeight() - 46f0)
            btn_color("Abrir paso $n →##ir$n", AZUL; w = -1, h = 32) && ir!(id)
        end
    end

    CImGui.Spacing(); CImGui.Spacing()
    w2 = ancho_col(2)
    tarjeta("entorno", "Estado del entorno"; ancho = w2) do
        tabla("tab_entorno", [("Elemento", -2), ("Estado", 90), ("Detalle", -4)]) do
            v = VERSION
            fila_estado("Versión de Julia", v.major == 1 && v.minor == 11,
                        "$(v)" * (v.minor == 11 ? "" : " · se recomienda 1.11 (1.12 falla en ajustes largos)"))
            nt = Threads.nthreads()
            fila_estado("Hilos de cálculo", nt > 1,
                        nt > 1 ? "$nt hilos + $(Threads.nthreads(:interactive)) interactivo" :
                                 "solo 1 hilo: arranca con lanzar_gui.bat")
            fila_estado("Cálculos guardados", nothing, "$(length(lista_calculos())) en Resultados/Calculos")
            fila_estado("Ajustes del optimizador", nothing,
                        "$(contar_dirs(joinpath(RESULTADOS, "Optimizador", "ajustes"))) carpetas fit_results_*")
            fila_estado("MC del residuo", nothing,
                        "$(contar_dirs(joinpath(RESULTADOS, "MonteCarloTecho"))) ejecuciones")
        end
    end
    CImGui.SameLine(0f0, 12f0)
    tarjeta("arranque", "Cómo arrancar y dónde queda todo"; ancho = w2) do
        texto("Doble clic en lanzar_gui.bat, o desde SimuladorAbsorcion/:")
        CImGui.PushStyleColor(CImGui.ImGuiCol_Text, AZUL)
        texto("  julia +1.11 -t auto,1 --gcthreads=1 --project main_gui.jl")
        CImGui.PopStyleColor()
        CImGui.Spacing()
        gris_ajustado("Todos los resultados se guardan en Resultados/ (una carpeta con fecha por ejecución). " *
                      "El FEM usa su propio entorno en src/modos con Julia 1.10.")
        CImGui.Spacing()
        if CImGui.Checkbox("Guardar el registro automáticamente al cerrar o si hay un fallo", AUTOGUARDAR)
            guardar_cfg_autolog()
            log!(AUTOGUARDAR[] ? "Guardado automático del registro: ACTIVADO." :
                                 "Guardado automático del registro: DESACTIVADO.")
        end
        pista("Se guarda en Logs/ al cerrar. Además se autoguarda cada pocos segundos en " *
              "Logs/_autoguardado.txt por si Julia muere de golpe.")
    end
end

# Barra lateral

function boton_lateral(txt, activo)
    if activo
        CImGui.PushStyleColor(CImGui.ImGuiCol_Button, AZUL)
        CImGui.PushStyleColor(CImGui.ImGuiCol_ButtonHovered, AZUL)
        CImGui.PushStyleColor(CImGui.ImGuiCol_Text, BLANCO)
    else
        CImGui.PushStyleColor(CImGui.ImGuiCol_Button, ImVec4(0f0, 0f0, 0f0, 0f0))
        CImGui.PushStyleColor(CImGui.ImGuiCol_ButtonHovered, ImVec4(1f0, 1f0, 1f0, 0.08f0))
        CImGui.PushStyleColor(CImGui.ImGuiCol_Text, ImVec4(0.80f0, 0.84f0, 0.90f0, 1f0))
    end
    CImGui.PushStyleColor(CImGui.ImGuiCol_ButtonActive, AZUL_HOVER)
    CImGui.PushStyleColor(CImGui.ImGuiCol_Border, ImVec4(0f0, 0f0, 0f0, 0f0))
    r = btn(txt; w = -1, h = 38)
    CImGui.PopStyleColor(5)
    return r
end

function dibujar_sidebar()
    CImGui.Spacing()
    con_fuente(20f0; negrita = true) do
        texto_color(BLANCO, "Simulador")
        texto_color(BLANCO, "de absorción")
    end
    texto_color(ImVec4(0.55f0, 0.62f0, 0.72f0, 1f0), "Techo poroso · Biot-JCAL")
    CImGui.Spacing(); CImGui.Spacing()
    CImGui.PushStyleVar(CImGui.ImGuiStyleVar_ButtonTextAlign, ImVec2(0f0, 0.5f0))
    CImGui.PushStyleVar(CImGui.ImGuiStyleVar_FrameRounding, 6f0)
    grupo = 0
    for pg in PAGINAS
        if pg.grupo != grupo
            grupo = pg.grupo
            if !isempty(GRUPOS[grupo])
                CImGui.Spacing()
                con_fuente(13f0; negrita = true) do
                    texto_color(ImVec4(0.50f0, 0.57f0, 0.67f0, 1f0), "  " * GRUPOS[grupo])
                end
            end
        end
        boton_lateral("  " * ic(pg.icono) * pg.nombre * "##nav_" * string(pg.id), PAGINA[] == pg.id) && ir!(pg.id)
    end
    CImGui.PopStyleVar(2)

    # pie de la barra lateral
    y = CImGui.GetWindowHeight() - 52f0
    CImGui.GetCursorPosY() < y && CImGui.SetCursorPosY(y)
    col = ImVec4(0.50f0, 0.57f0, 0.67f0, 1f0)
    texto_color(col, "Julia $(VERSION.major).$(VERSION.minor).$(VERSION.patch)")
    texto_color(col, "$(Threads.nthreads()) hilos de cálculo")
end

function dibujar_pagina()
    for pg in PAGINAS
        pg.id == PAGINA[] || continue
        try
            pg.pagina()
        catch e
            msg = sprint(showerror, e)
            if msg != ULTIMO_ERR[]               # no inundar el log: un mensaje por error distinto
                ULTIMO_ERR[] = msg
                log!("[ERROR] página $(pg.id): " * msg)
            end
        end
    end
end

# Barra de estado, registro y consola

const SEL_CACHE = Dict{String,Any}()
const MAX_SEL   = 5000          # líneas mostradas; "Copiar todo" y "Guardar" usan todas

function log_seleccionable(id; max_lineas = MAX_SEL)
    ver = LOG_VER[]
    c = get(SEL_CACHE, id, nothing)
    if c === nothing || c.ver != ver
        lineas = lock(() -> LOG_HIST[max(1, end - max_lineas + 1):end], LOG_LOCK)
        u = codeunits(join(lineas, "\n"))
        b = zeros(UInt8, length(u) + 2)
        b[1:length(u)] .= u
        c = (ver = ver, buf = b, n = max(1, length(lineas)))
        SEL_CACHE[id] = c
    end
    alto = Float32(c.n * CImGui.GetTextLineHeight() + 12f0)
    CImGui.PushStyleColor(CImGui.ImGuiCol_FrameBg, ImVec4(0f0, 0f0, 0f0, 0f0))
    CImGui.PushStyleColor(CImGui.ImGuiCol_Border, ImVec4(0f0, 0f0, 0f0, 0f0))
    CImGui.InputTextMultiline("##sel_" * id, c.buf, length(c.buf),
                              ImVec2(-1f0, alto), CImGui.ImGuiInputTextFlags_ReadOnly)
    CImGui.PopStyleColor(2)
end

const CONSOLA_ABIERTA = Ref(false)
const ALTO_BARRA = 40f0
const ALTO_LOG   = 230f0

function ultima_linea_log()
    lock(LOG_LOCK) do
        for i in length(LOG_HIST):-1:max(1, length(LOG_HIST) - 30)
            isempty(strip(LOG_HIST[i])) || return LOG_HIST[i]
        end
        ""
    end
end

function dibujar_barra_estado()
    n_err = LOG_ERRORES[]
    ancho = 150f0 + 115f0 * 3 + (n_err > 0 ? 110f0 : 0f0)
    # El texto de estado va en una región recortada para no pisar los botones de la derecha
    CImGui.BeginChild("estado_txt", ImVec2(max(100f0, CImGui.GetWindowWidth() - ancho - 40f0),
                                           CImGui.GetFrameHeight()), 0, CImGui.ImGuiWindowFlags_NoScrollbar)
    CImGui.AlignTextToFramePadding()
    if OCUPADO[]
        CImGui.ProgressBar(-1f0 * Float32(CImGui.GetTime()), ImVec2(120f0, 0f0), "")
        CImGui.SameLine()
        CImGui.AlignTextToFramePadding()
        texto_negrita(TAREA_TIT[]; col = AZUL)
        CImGui.SameLine()
        texto_gris(@sprintf("%.0f s", time() - TAREA_T0[]))
        CImGui.SameLine(0f0, 20f0)
        l = ultima_linea_log()
        texto_gris(length(l) > 160 ? first(l, 157) * "…" : l)
    else
        s = STATUS[]
        if startswith(s, "[OK] ")
            texto_color(VERDE, ic(:ok) * s[6:end])
        elseif startswith(s, "[FALLO] ")
            texto_color(ROJO, ic(:error) * "Falló: " * s[9:end] * " — mira el registro")
        else
            texto_gris(s)
        end
    end
    CImGui.EndChild()
    CImGui.SameLine(CImGui.GetWindowWidth() - ancho)
    if n_err > 0
        insignia("$n_err error" * (n_err == 1 ? "" : "es"), ROJO); CImGui.SameLine()
    end
    if btn(ic(LOG_ABIERTO[] ? :abajo : :arriba) * "Registro##tog"; w = 140)
        LOG_ABIERTO[] = !LOG_ABIERTO[]
        LOG_ABIERTO[] && (LOG_ERRORES[] = 0)
    end
    pista("Mensajes y progreso de cada tarea")
    CImGui.SameLine(); btn(ic(:consola) * "Consola"; w = 105) && (CONSOLA_ABIERTA[] = true)
    pista("Abre el registro completo en una ventana aparte")
    CImGui.SameLine(); btn(ic(:copiar) * "Copiar"; w = 105) && copiar_log!()
    pista("Copia todo el registro al portapapeles")
    CImGui.SameLine(); btn(ic(:guardar) * "Guardar"; w = 105) && guardar_log!()
    pista("Guarda el registro en Logs/<fecha>_log.txt")
end

function dibujar_log()
    CImGui.PushStyleColor(CImGui.ImGuiCol_ChildBg, BLANCO)
    CImGui.BeginChild("log", ImVec2(0f0, 0f0), CImGui.ImGuiChildFlags_Borders)
    abajo = CImGui.GetScrollY() >= CImGui.GetScrollMaxY() - 1f0
    log_seleccionable("pie")
    abajo && CImGui.SetScrollHereY(1f0)
    CImGui.EndChild()
    CImGui.PopStyleColor()
end

function dibujar_consola()
    CONSOLA_ABIERTA[] || return
    CImGui.SetNextWindowSize(ImVec2(900f0, 500f0), CImGui.ImGuiCond_FirstUseEver)
    abierta = Ref(true)
    if CImGui.Begin("Registro completo", abierta, CImGui.ImGuiWindowFlags_None)
        btn(ic(:guardar) * "Guardar en .txt") && guardar_log!();  CImGui.SameLine()
        btn(ic(:copiar) * "Copiar todo")      && copiar_log!();   CImGui.SameLine()
        ir_inicio = btn("Ir al principio");                       CImGui.SameLine()
        ir_final  = btn("Ir al final");                           CImGui.SameLine()
        btn(ic(:borrar) * "Limpiar") && limpiar_log!()
        CImGui.Separator()

        CImGui.BeginChild("consola_log", ImVec2(0f0, 0f0))
        abajo = CImGui.GetScrollY() >= CImGui.GetScrollMaxY() - 1f0
        log_seleccionable("consola"; max_lineas = 20000)
        if ir_inicio
            CImGui.SetScrollY(0f0)
        elseif ir_final || abajo
            CImGui.SetScrollHereY(1f0)      # sigue el final si ya estabas abajo
        end
        CImGui.EndChild()
    end
    CImGui.End()
    CONSOLA_ABIERTA[] = abierta[]
end

# Ventana principal y arranque

const IMPLOT_OK = Ref(false)
const ERRORES_VISTOS = Ref(0)

# Modo demostración (para capturas): GUI_DEMO="calc,opt,fit" recorre esas páginas cada 10 s
const DEMO = filter(!isempty, split(get(ENV, "GUI_DEMO", ""), ','))
const DEMO_T = Ref(0.0)
const DEMO_EJECUTADOS = Set{Int}()
const DEMO_FIN = Ref(false)                 # "...+fin": baja hasta el final de la página
function paso_demo!()
    isempty(DEMO) && return
    DEMO_T[] == 0.0 && (DEMO_T[] = time())
    i = Int(fld(time() - DEMO_T[], 10.0)) + 1
    i <= length(DEMO) || return
    tok = String(strip(DEMO[i]))
    # extras del modo demo: "opted", "opt:Parámetros" (pestaña del caso), "mc:2" (paso), "...+log"
    LOG_ABIERTO[] = endswith(tok, "+log"); tok = replace(tok, "+log" => "")
    DEMO_FIN[] = endswith(tok, "+fin"); tok = replace(tok, "+fin" => "")
    # "mc:1+run": ejecuta una vez el paso elegido (prueba de punta a punta sin pulsar botones)
    if endswith(tok, "+run")
        tok = replace(tok, "+run" => "")
        if !(i in DEMO_EJECUTADOS) && !OCUPADO[]
            push!(DEMO_EJECUTADOS, i)
            diferir!(() -> startswith(tok, "img") ? ejecutar_imagen!() : ejecutar_paso!(MC_PASOS[MC_SEL[]]), 10)
        end
    end
    if startswith(tok, "opt:")
        OPT_TAB_FORZAR[] = 2; CASO_TAB_FORZAR[] = tok[5:end]; tok = "opt"
    elseif tok == "calc:avanzado"
        CMP_AVANZADO[] = true; tok = "calc"
    elseif tok == "calc:tabla"
        CMP_TAB_FORZAR[] = true; tok = "calc"
    elseif startswith(tok, "mc:")
        MC_SEL[] = parse(Int, tok[4:end]); tok = "mc"
    elseif startswith(tok, "fit:")        # "fit:geometria": resultados de ese plan
        FIT_INIT[] || init_fit!()
        k = findfirst(p -> basename(p) == "fit_results_" * tok[5:end], FIT_RUTAS)
        k !== nothing && k != FIT_DIR[] && (FIT_DIR[] = k; refrescar_casos!())
        tok = "fit"
    elseif startswith(tok, "img:")
        IMG_PASO_FORZAR[] = parse(Int, tok[5:end]); tok = "img"
    elseif startswith(tok, "mat:")
        MAT_TAB_FORZAR[] = parse(Int, tok[5:end]); tok = "mat"
    end
    tok == "opted" && (OPT_TAB_FORZAR[] = 2; tok = "opt")
    p = Symbol(tok)
    PAGINA[] == p || ir!(p)
    # páginas que necesitan el optimizador: se carga solo
    if p in (:opt, :fem) && AJUSTE[] === nothing && !OCUPADO[] && !("ajuste.jl" in CARGADOS)
        tarea("Cargando optimizador"; hilo = false, then = _ -> init_ajuste!()) do
            cargar("ajuste.jl", :Ajuste)
        end
    end
end

function ui()
    FRAME[] += 1
    drenar!()
    paso_demo!()
    if time() - AUTOGUARDADO_T[] > 5.0       # autoguardado periódico (si está activado)
        AUTOGUARDADO_T[] = time()
        autoguardar_log!()
        volcar_stderr!()                     # lo que haya en el buffer de stderr, a disco
    end
    # Si llega un error nuevo, se despliega el registro para que no pase desapercibido
    if LOG_ERRORES[] > ERRORES_VISTOS[]
        LOG_ABIERTO[] = true
    end
    ERRORES_VISTOS[] = LOG_ERRORES[]

    io = unsafe_load(CImGui.GetIO())
    CImGui.SetNextWindowPos(ImVec2(0f0, 0f0))
    CImGui.SetNextWindowSize(io.DisplaySize)
    flags = CImGui.ImGuiWindowFlags_NoTitleBar | CImGui.ImGuiWindowFlags_NoResize |
            CImGui.ImGuiWindowFlags_NoMove | CImGui.ImGuiWindowFlags_NoCollapse |
            CImGui.ImGuiWindowFlags_NoBringToFrontOnFocus | CImGui.ImGuiWindowFlags_NoScrollbar
    CImGui.PushStyleVar(CImGui.ImGuiStyleVar_WindowPadding, ImVec2(0f0, 0f0))
    CImGui.PushStyleVar(CImGui.ImGuiStyleVar_ItemSpacing, ImVec2(0f0, 0f0))
    CImGui.Begin("principal", C_NULL, flags)
    CImGui.PopStyleVar(2)

    alto_pie = ALTO_BARRA + (LOG_ABIERTO[] ? ALTO_LOG : 0f0)
    alto = CImGui.GetContentRegionAvail().y - alto_pie

    # barra lateral (oscura)
    CImGui.PushStyleColor(CImGui.ImGuiCol_ChildBg, LATERAL)
    CImGui.PushStyleVar(CImGui.ImGuiStyleVar_WindowPadding, ImVec2(14f0, 14f0))
    CImGui.BeginChild("sidebar", ImVec2(250f0, alto + alto_pie), CImGui.ImGuiChildFlags_AlwaysUseWindowPadding)
    CImGui.PopStyleVar()
    dibujar_sidebar()
    CImGui.EndChild()
    CImGui.PopStyleColor()
    CImGui.SameLine()

    # contenido + pie a la derecha
    CImGui.BeginGroup()
    CImGui.PushStyleVar(CImGui.ImGuiStyleVar_WindowPadding, ImVec2(24f0, 20f0))
    CImGui.BeginChild("contenido", ImVec2(0f0, alto), CImGui.ImGuiChildFlags_AlwaysUseWindowPadding)
    CImGui.PopStyleVar()
    dibujar_pagina()
    DEMO_FIN[] && CImGui.SetScrollY(CImGui.GetScrollMaxY())
    CImGui.EndChild()

    CImGui.PushStyleColor(CImGui.ImGuiCol_ChildBg, BLANCO)
    CImGui.PushStyleVar(CImGui.ImGuiStyleVar_WindowPadding, ImVec2(14f0, 6f0))
    CImGui.BeginChild("pie", ImVec2(0f0, alto_pie), CImGui.ImGuiChildFlags_Borders |
                      CImGui.ImGuiChildFlags_AlwaysUseWindowPadding, CImGui.ImGuiWindowFlags_NoScrollbar)
    CImGui.PopStyleVar()
    CImGui.PushStyleVar(CImGui.ImGuiStyleVar_ItemSpacing, ImVec2(8f0, 6f0))
    dibujar_barra_estado()
    LOG_ABIERTO[] && dibujar_log()
    CImGui.PopStyleVar()
    CImGui.EndChild()
    CImGui.PopStyleColor()
    CImGui.EndGroup()

    CImGui.End()
    dibujar_consola()
end

# Arranque
function main()
    ctx  = CImGui.CreateContext()
    pctx = ImPlot.CreateContext()
    aplicar_tema!()
    cargar_fuentes!()
    abrir_stderr!()
    atexit(() -> (guardar_log_cierre!("salida"); cerrar_stderr!()))   # si Julia sale por cualquier otra vía
    motivo = "cierre"
    ir!(:inicio)
    try
        t = CImGui.render(ui, ctx; window_size = (1500, 960),
                          window_title = "Simulador de absorción — Biot-JCAL")
        t isa Task && wait(t)
    catch e
        motivo = e isa InterruptException ? "interrumpido" : "crash"
        log!("[CRASH] " * sprint(showerror, e, catch_backtrace()))
        rethrow()
    finally
        try; ImPlot.DestroyContext(pctx); catch; end
        guardar_log_cierre!(motivo)
        cerrar_stderr!()
    end
end
