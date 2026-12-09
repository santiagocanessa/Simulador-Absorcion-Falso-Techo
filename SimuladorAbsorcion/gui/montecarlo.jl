# gui/montecarlo.jl: página "Datos y Monte Carlo": un panel por script de src/scripts/ (aire, Eyring/Sabine, residuo, modelo acoplado).
# Lee: Datos/materiales (aulas) y las ejecuciones anteriores. Escribe: Resultados/<panel>/<carpeta con fecha>/ (JSON de parámetros y salidas del script)

# Piezas comunes de los paneles

# Barra superior: cargar los parámetros de una ejecución anterior
function barra_ejecuciones!(id, carpetas, sel, cargar, refrescar, restablecer)
    tarjeta("ejec_" * id) do
        CImGui.AlignTextToFramePadding(); texto(ic(:historial) * "Partir de una ejecución anterior")
        CImGui.SameLine()
        combo!("##carp_" * id, isempty(carpetas) ? ["(todavía no hay ejecuciones)"] : carpetas, sel; w = -390)
        CImGui.SameLine()
        CImGui.BeginDisabled(isempty(carpetas))
        btn(ic(:abrir) * "Cargar##" * id; w = 115) && seguro(() -> cargar(carpetas[sel[]]))
        CImGui.EndDisabled()
        pista("Rellena el formulario con los parámetros guardados de esa ejecución")
        CImGui.SameLine(); btn(ic(:refrescar) * "Releer##" * id; w = 115) && refrescar()
        CImGui.SameLine(); btn(ic(:reset) * "Por defecto##" * id; w = -FLT_MIN) && restablecer()
        pista("Vuelve a los valores por defecto")
    end
    CImGui.Spacing()
end

# Grupos de parámetros como tarjetas con tabla, de dos en dos
function tarjetas_grupos!(id, grupos, bufs)
    dos = CImGui.GetContentRegionAvail().x >= 900f0      # en pantallas estrechas, una columna
    w = dos ? ancho_col(2) : 0f0
    for (i, (nombre, campos)) in enumerate(grupos)
        dos && iseven(i) && CImGui.SameLine(0f0, 12f0)
        tarjeta(id * "_g$i", nombre; ancho = w) do
            tabla_param(id * "_t$i", campos, bufs; ancho_valor = 110)
        end
    end
    CImGui.Spacing()
end

# Etiquetas de banda a partir de una lista "125,250,..." guardada en un buffer
function bandas_de(buf)
    vs = [tryparse(Float64, strip(s)) for s in split(replace(buf_str(buf), ';' => ','), ',') if !isempty(strip(s))]
    return [v === nothing ? "?" : banda_corta(v) for v in vs]
end

# Bandas de un buffer como enteros (las que no se entienden se ignoran)
function bandas_int(buf)
    vs = [tryparse(Float64, strip(s)) for s in split(replace(buf_str(buf), ';' => ','), ',') if !isempty(strip(s))]
    return [Int(round(v)) for v in vs if v !== nothing]
end

# Fila de la lista de bandas (texto) encima de una rejilla
function fila_lista_bandas!(id, etq, buf)
    tabla(id, [("", 210), ("", -1)]; cabecera = false, flags = CImGui.ImGuiTableFlags_SizingStretchProp) do
        fila!(); col!(); CImGui.AlignTextToFramePadding(); texto(etq)
        pista("Lista separada por comas. Cambiarla cambia las columnas de la tabla de abajo.")
        col!(); llenar!(); CImGui.InputText("##" * id, buf, length(buf))
    end
end

# Tarjeta final: opciones, prefijo de los archivos y dónde se guardan
function tarjeta_salida!(id, bools, bools_ref, nombre_buf, dir, prefijo_carpeta)
    tarjeta("sal_" * id, "Salida") do
        tabla("sal_t_" * id, [("", -3), ("", -4)]; cabecera = false) do
            for (k, txt, _) in bools
                fila!(); col!(); CImGui.AlignTextToFramePadding(); texto(txt)
                col!(); CImGui.Checkbox("##" * id * "_" * string(k), bools_ref[k])
            end
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Prefijo de los archivos")
            col!(); llenar!(); CImGui.InputText("##" * id * "_nombre", nombre_buf, length(nombre_buf))
        end
        texto_gris(ic(:carpeta) * "Cada ejecución crea " * ruta_corta(joinpath(dir, prefijo_carpeta * "_<fecha>")))
    end
end

# Panel: absorción del aire por octava (aire_espectro.jl)

const AIRE_CAMPOS = [
    (:T,      "Temperatura del aula, T [K]",          "294.5"),
    (:T0,     "Temperatura de referencia, T₀ [K]",    "293.15"),
    (:p0,     "Presión de referencia, p₀ [Pa]",       "101325.0"),
    (:P,      "Presión atmosférica, P [Pa]",          "93700.0"),
    (:hr,     "Humedad relativa, hr [%]",             "50"),
    (:T01,    "Punto triple del agua, T₀₁ [K]",       "273.16"),
    (:V,      "Volumen del aula, V [m³]",             "354.375"),
    (:f_min,  "Espectro: frecuencia mínima [Hz]",     "125"),
    (:f_paso, "Espectro: paso [Hz]",                  "10"),
    (:f_max,  "Espectro: frecuencia máxima [Hz]",     "10000")]
const AIRE_VEC = [
    (:freqs_banda, "Bandas [Hz]",           "125,250,500,1000,2000,4000"),
    (:T30_medido,  "T30 medido [s]",        "1.5,1.31,0.97,1.18,1.26,1.13")]
const AIRE_BUFS   = Dict{Symbol,Vector{UInt8}}()
const AIRE_NOMBRE = Ref(nuevo_buf("aire_espectro"; n = 64))
const DIR_AIRE = joinpath(RESULTADOS, "AbsorcionAire")
ruta_aire_ultimos() = joinpath(DIR_AIRE, "ultimos_params.json")

const AIRE_CARPETAS = String[]
const AIRE_CARP_SEL = Ref(1)

es_aire(sc) = basename(String(sc.file)) == "aire_espectro.jl"

# Carpetas AbsorcionAire_<fecha> que contienen un *_params.json (las más nuevas primero)
function refrescar_aire!()
    empty!(AIRE_CARPETAS)
    if isdir(DIR_AIRE)
        ok(d) = isdir(joinpath(DIR_AIRE, d)) &&
                any(endswith("_params.json"), readdir(joinpath(DIR_AIRE, d)))
        append!(AIRE_CARPETAS, sort(filter(ok, readdir(DIR_AIRE)); rev = true))
    end
    AIRE_CARP_SEL[] = clamp(AIRE_CARP_SEL[], 1, max(1, length(AIRE_CARPETAS)))
end

# Rellena las cajas desde un JSON ya leído (o con los valores por defecto si d === nothing)
function aplicar_aire!(d)
    for (k, _, def) in AIRE_CAMPOS
        v = d !== nothing && haskey(d, k) ? string(d[k]) : def
        AIRE_BUFS[k] = nuevo_buf(v; n = 64)
    end
    for (k, _, def) in AIRE_VEC
        v = d !== nothing && haskey(d, k) ? join(string.(collect(d[k])), ",") : def
        AIRE_BUFS[k] = nuevo_buf(v; n = 256)
    end
end

function init_aire!(; defaults = false)
    d = nothing
    if !defaults && isfile(ruta_aire_ultimos())
        d = try JSON3.read(read(ruta_aire_ultimos(), String)) catch; nothing end
    end
    aplicar_aire!(d)
    refrescar_aire!()
end

function cargar_aire!(carpeta)
    dir = joinpath(DIR_AIRE, carpeta)
    fs  = filter(endswith("_params.json"), readdir(dir))
    isempty(fs) && error("No hay *_params.json en $dir")
    aplicar_aire!(JSON3.read(read(joinpath(dir, first(fs)), String)))
    log!("Parámetros cargados desde «$carpeta».")
end

function panel_aire()
    isempty(AIRE_BUFS) && init_aire!()
    barra_ejecuciones!("aire", AIRE_CARPETAS, AIRE_CARP_SEL, cargar_aire!, refrescar_aire!,
                       () -> init_aire!(; defaults = true))
    tarjetas_grupos!("aire", [("Aire (ISO 9613-1) y aula", AIRE_CAMPOS[1:7]),
                              ("Rejilla del espectro", AIRE_CAMPOS[8:10])], AIRE_BUFS)
    tarjeta("aire_t30", "T30 medido por banda") do
        fila_lista_bandas!("aire_fb", "Bandas [Hz]", AIRE_BUFS[:freqs_banda])
        rejilla_bandas!("aire_rej", bandas_de(AIRE_BUFS[:freqs_banda]), [("T30 medido [s]", AIRE_BUFS[:T30_medido])])
    end
    CImGui.Spacing()
    tarjeta_salida!("aire", [], Dict{Symbol,Base.RefValue{Bool}}(), AIRE_NOMBRE[], DIR_AIRE, "AbsorcionAire")
end

function leer_aire()
    d = Dict{String,Any}()
    for (k, txt, _) in AIRE_CAMPOS
        v = tryparse(Float64, replace(strip(buf_str(AIRE_BUFS[k])), ',' => '.'))
        v === nothing && error("Valor no válido en «$txt»")
        d[string(k)] = v
    end
    for (k, txt, _) in AIRE_VEC
        partes = split(replace(buf_str(AIRE_BUFS[k]), ';' => ','), [',', ' ']; keepempty = false)
        v = tryparse.(Float64, partes)
        (isempty(v) || any(isnothing, v)) && error("Lista no válida en «$txt»")
        d[string(k)] = Float64.(v)
    end
    length(d["freqs_banda"]) == length(d["T30_medido"]) ||
        error("Bandas y T30 deben tener el mismo número de valores")
    (0 <= d["hr"] <= 100)          || error("hr debe estar entre 0 y 100")
    d["T"] > 0 && d["T0"] > 0 && d["T01"] > 0 || error("Las temperaturas deben ser > 0 K")
    d["f_paso"] > 0 && d["f_max"] > d["f_min"] || error("Rango de frecuencias no válido")
    return d
end

function ejecutar_aire!(sc)
    d = try
        leer_aire()
    catch e
        avisar!("mc", "Revisa los datos: " * (e isa ErrorException ? e.msg : sprint(showerror, e))); return
    end
    base = nombre_archivo(buf_str(AIRE_NOMBRE[]))
    isempty(base) && (base = "aire_espectro")
    carpeta = joinpath(DIR_AIRE, "AbsorcionAire_" * Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS"))
    d["salida"] = carpeta
    d["nombre"] = base
    script   = joinpath(SRC, sc.file)
    proyecto = dirname(Base.active_project())
    tarea("Aire: " * basename(carpeta); then = _ -> refrescar_aire!()) do
        isfile(script) || error("Falta el archivo: $script")
        mkpath(carpeta)
        ruta_p = joinpath(carpeta, base * "_params.json")
        for r in (ruta_p, ruta_aire_ultimos())
            open(r, "w") do io; JSON3.pretty(io, d); end
        end
        println("Parámetros guardados en ", ruta_p)
        cmd = Cmd(`$(Base.julia_cmd()) --project=$proyecto $script $ruta_p`; dir = ROOT)
        run(pipeline(cmd; stderr = stdout))
        println("Listo. Resultados en ", carpeta)
    end
end

# Panel: aire con Monte Carlo, Sobol y Spearman (aire_montecarlo.jl)

const MCA_ARCHIVO = "aire_montecarlo.jl"
es_mca(sc) = basename(String(sc.file)) == MCA_ARCHIVO
const DIR_MCA = joinpath(RESULTADOS, "MonteCarloAire")
ruta_mca_ultimos() = joinpath(DIR_MCA, "ultimos_params.json")

const MCA_GRUPOS = [
    ("Muestreo", [
        (:N,         "Número de muestras, N",              "20000"),
        (:seed,      "Semilla aleatoria",                  "1"),
        (:sobol_exp, "Sobol: exponente k (N = 2ᵏ)",        "13"),
        (:nboot,     "Sobol: remuestreos bootstrap",       "200")]),
    ("Distribuciones de entrada", [
        (:T_min,   "Temperatura mínima (uniforme) [K]",    "288.15"),
        (:T_max,   "Temperatura máxima (uniforme) [K]",    "300.15"),
        (:P_med,   "Presión, mediana (log-normal) [Pa]",   "93700"),
        (:P_sigma, "Presión, σ del logaritmo (log-normal)", "0.03"),
        (:hr_min,  "Humedad mínima (uniforme) [%]",        "20"),
        (:hr_max,  "Humedad máxima (uniforme) [%]",        "60")]),
    ("Rejilla de cálculo", [
        (:f_min,  "Frecuencia mínima [Hz]",  "220"),
        (:f_paso, "Paso [Hz]",               "10"),
        (:f_max,  "Frecuencia máxima [Hz]",  "4500")])]
const MCA_NUM  = [c for (_, cs) in MCA_GRUPOS for c in cs]
const MCA_VEC  = [(:bandas, "Tercios de octava a evaluar [Hz]",
                   "250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000")]
const MCA_BOOL = [(:hacer_sobol, "Calcular Sobol (lento)",              true),
                  (:figuras,     "Generar figuras (requiere CairoMakie)", true)]

const MCA_BUFS      = Dict{Symbol,Vector{UInt8}}()
const MCA_BOOLS     = Dict{Symbol,Base.RefValue{Bool}}()
const MCA_NOMBRE    = Ref(nuevo_buf("aire_montecarlo"; n = 64))
const MCA_CARPETAS  = String[]
const MCA_CARP_SEL  = Ref(1)

fmtnum(v) = v isa Real && isinteger(v) ? string(Int(round(v))) : string(v)

function refrescar_mca!()
    empty!(MCA_CARPETAS)
    if isdir(DIR_MCA)
        ok(d) = isdir(joinpath(DIR_MCA, d)) &&
                any(endswith("_params.json"), readdir(joinpath(DIR_MCA, d)))
        append!(MCA_CARPETAS, sort(filter(ok, readdir(DIR_MCA)); rev = true))
    end
    MCA_CARP_SEL[] = clamp(MCA_CARP_SEL[], 1, max(1, length(MCA_CARPETAS)))
end

function aplicar_mca!(d)
    for (k, _, def) in MCA_NUM
        MCA_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ? fmtnum(d[k]) : def; n = 64)
    end
    for (k, _, def) in MCA_VEC
        MCA_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ?
                                join(fmtnum.(collect(d[k])), ",") : def; n = 256)
    end
    for (k, _, def) in MCA_BOOL
        MCA_BOOLS[k] = Ref(d !== nothing && haskey(d, k) ? d[k] === true : def)
    end
end

function init_mca!(; defaults = false)
    d = nothing
    if !defaults && isfile(ruta_mca_ultimos())
        d = try JSON3.read(read(ruta_mca_ultimos(), String)) catch; nothing end
    end
    aplicar_mca!(d)
    refrescar_mca!()
end

function cargar_mca!(carpeta)
    dir = joinpath(DIR_MCA, carpeta)
    fs  = filter(endswith("_params.json"), readdir(dir))
    isempty(fs) && error("No hay *_params.json en $dir")
    aplicar_mca!(JSON3.read(read(joinpath(dir, first(fs)), String)))
    log!("Parámetros cargados desde «$carpeta».")
end

function panel_mca()
    isempty(MCA_BUFS) && init_mca!()
    barra_ejecuciones!("mca", MCA_CARPETAS, MCA_CARP_SEL, cargar_mca!, refrescar_mca!,
                       () -> init_mca!(; defaults = true))
    tarjetas_grupos!("mca", MCA_GRUPOS, MCA_BUFS)
    tarjeta("mca_b", "Bandas") do
        fila_lista_bandas!("mca_fb", "Tercios de octava [Hz]", MCA_BUFS[:bandas])
    end
    CImGui.Spacing()
    tarjeta_salida!("mca", MCA_BOOL, MCA_BOOLS, MCA_NOMBRE[], DIR_MCA, "MonteCarloAire")
end

function leer_mca()
    d = Dict{String,Any}()
    for (k, txt, _) in MCA_NUM
        v = tryparse(Float64, replace(strip(buf_str(MCA_BUFS[k])), ',' => '.'))
        v === nothing && error("Valor no válido en «$txt»")
        d[string(k)] = v
    end
    for (k, txt, _) in MCA_VEC
        partes = split(replace(buf_str(MCA_BUFS[k]), ';' => ','), [',', ' ']; keepempty = false)
        v = tryparse.(Float64, partes)
        (isempty(v) || any(isnothing, v)) && error("Lista no válida en «$txt»")
        d[string(k)] = Float64.(v)
    end
    for (k, _, _) in MCA_BOOL
        d[string(k)] = MCA_BOOLS[k][]
    end
    d["N"] >= 10                          || error("N debe ser al menos 10")
    1 <= d["sobol_exp"] <= 20             || error("k de Sobol debe estar entre 1 y 20")
    d["nboot"] >= 1                       || error("Los remuestreos bootstrap deben ser ≥ 1")
    d["T_min"] > 0 && d["T_max"] > d["T_min"]   || error("Rango de T no válido (K, mín < máx)")
    d["P_med"] > 0 && d["P_sigma"] > 0    || error("P mediana y sigma deben ser > 0")
    0 <= d["hr_min"] < d["hr_max"] <= 100 || error("Rango de hr no válido (0–100, mín < máx)")
    d["f_paso"] > 0 && d["f_max"] > d["f_min"]  || error("Rango de frecuencias no válido")
    b = d["bandas"]
    (d["f_min"] <= minimum(b) * 2^(-1/6) && d["f_max"] >= maximum(b) * 2^(1/6)) ||
        error("La rejilla f_min–f_max no cubre las bandas (necesita fc·2^(±1/6))")
    return d
end

function ejecutar_mca!(sc)
    d = try
        leer_mca()
    catch e
        avisar!("mc", "Revisa los datos: " * (e isa ErrorException ? e.msg : sprint(showerror, e))); return
    end
    base = nombre_archivo(buf_str(MCA_NOMBRE[]))
    isempty(base) && (base = "aire_montecarlo")
    carpeta = joinpath(DIR_MCA, "MonteCarloAire_" * Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS"))
    d["salida"] = carpeta
    d["nombre"] = base
    script   = joinpath(SRC, sc.file)
    proyecto = dirname(Base.active_project())
    tarea("Monte Carlo aire: " * basename(carpeta); then = _ -> refrescar_mca!()) do
        isfile(script) || error("Falta el archivo: $script")
        mkpath(carpeta)
        ruta_p = joinpath(carpeta, base * "_params.json")
        for r in (ruta_p, ruta_mca_ultimos())
            open(r, "w") do io; JSON3.pretty(io, d); end
        end
        println("Parámetros guardados en ", ruta_p)
        cmd = Cmd(`$(Base.julia_cmd()) --threads=auto --project=$proyecto $script $ruta_p`; dir = ROOT)
        run(pipeline(cmd; stderr = stdout))
        println("Listo. Resultados en ", carpeta)
    end
end

# Panel: techo por Eyring y Sabine (techo_eyring_sabine.jl)

const TES_ARCHIVO = "techo_eyring_sabine.jl"
es_tes(sc) = basename(String(sc.file)) == TES_ARCHIVO
const DIR_TES = joinpath(RESULTADOS, "TechoEyringSabine")
ruta_tes_ultimos() = joinpath(DIR_TES, "ultimos_params.json")

const TES_GRUPOS = [
    ("Aire (ISO 9613-1)", [
        (:T,   "Temperatura del aula, T [K]",          "294.5"),
        (:T0,  "Temperatura de referencia, T₀ [K]",    "293.15"),
        (:p0,  "Presión de referencia, p₀ [Pa]",       "101325.0"),
        (:P,   "Presión atmosférica, P [Pa]",          "93700.0"),
        (:hr,  "Humedad relativa, hr [%]",             "50"),
        (:T01, "Punto triple del agua, T₀₁ [K]",       "273.16")])]
const TES_NUM = [c for (_, cs) in TES_GRUPOS for c in cs]
# El volumen, las superficies y su alfa salen del aula elegida (página "Materiales y fichas")
const TES_VEC = [
    (:freqs_banda,      "Bandas [Hz]",                     "125,250,500,1000,2000,4000"),
    (:T30_medido,       "T30 medido [s]",                  "1.5,1.31,0.97,1.18,1.26,1.13")]
const TES_AULA = Ref("Aula 016")
const TES_BOOL = [(:figuras, "Generar figuras (PNG + PDF)", true)]

const TES_BUFS     = Dict{Symbol,Vector{UInt8}}()
const TES_BOOLS    = Dict{Symbol,Base.RefValue{Bool}}()
const TES_NOMBRE   = Ref(nuevo_buf("techo_eyring_sabine"; n = 64))
const TES_CARPETAS = String[]
const TES_CARP_SEL = Ref(1)

function refrescar_tes!()
    empty!(TES_CARPETAS)
    if isdir(DIR_TES)
        ok(d) = isdir(joinpath(DIR_TES, d)) &&
                any(endswith("_params.json"), readdir(joinpath(DIR_TES, d)))
        append!(TES_CARPETAS, sort(filter(ok, readdir(DIR_TES)); rev = true))
    end
    TES_CARP_SEL[] = clamp(TES_CARP_SEL[], 1, max(1, length(TES_CARPETAS)))
end

function aplicar_tes!(d)
    for (k, _, def) in TES_NUM
        TES_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ? fmtnum(d[k]) : def; n = 64)
    end
    for (k, _, def) in TES_VEC
        TES_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ?
                                join(fmtnum.(collect(d[k])), ",") : def; n = 256)
    end
    for (k, _, def) in TES_BOOL
        TES_BOOLS[k] = Ref(d !== nothing && haskey(d, k) ? d[k] === true : def)
    end
    aula_de_json!(TES_AULA, d)
end

# Recupera el aula elegida de un JSON de parámetros; los anteriores al catálogo no la tienen y se mantiene la elegida
function aula_de_json!(ref, d)
    d === nothing && return
    haskey(d, :aula) && haskey(d[:aula], :nombre) && (ref[] = String(d[:aula][:nombre]))
end

function init_tes!(; defaults = false)
    d = nothing
    if !defaults && isfile(ruta_tes_ultimos())
        d = try JSON3.read(read(ruta_tes_ultimos(), String)) catch; nothing end
    end
    aplicar_tes!(d)
    refrescar_tes!()
end

function cargar_tes!(carpeta)
    dir = joinpath(DIR_TES, carpeta)
    fs  = filter(endswith("_params.json"), readdir(dir))
    isempty(fs) && error("No hay *_params.json en $dir")
    aplicar_tes!(JSON3.read(read(joinpath(dir, first(fs)), String)))
    log!("Parámetros cargados desde «$carpeta».")
end

function panel_tes()
    isempty(TES_BUFS) && init_tes!()
    barra_ejecuciones!("tes", TES_CARPETAS, TES_CARP_SEL, cargar_tes!, refrescar_tes!,
                       () -> init_tes!(; defaults = true))
    tarjeta("tes_aula", "Aula: volumen, superficies y materiales") do
        selector_aula!("tes", TES_AULA; bandas = bandas_int(TES_BUFS[:freqs_banda]))
    end
    CImGui.Spacing()
    tarjeta("tes_b", "T30 medido por banda") do
        fila_lista_bandas!("tes_fb", "Bandas [Hz]", TES_BUFS[:freqs_banda])
        rejilla_bandas!("tes_rej", bandas_de(TES_BUFS[:freqs_banda]),
                        [(t, TES_BUFS[k]) for (k, t, _) in TES_VEC[2:end]])
    end
    CImGui.Spacing()
    tarjetas_grupos!("tes", TES_GRUPOS, TES_BUFS)
    tarjeta_salida!("tes", TES_BOOL, TES_BOOLS, TES_NOMBRE[], DIR_TES, "TechoEyringSabine")
end

function leer_tes()
    d = Dict{String,Any}()
    for (k, txt, _) in TES_NUM
        v = tryparse(Float64, replace(strip(buf_str(TES_BUFS[k])), ',' => '.'))
        v === nothing && error("Valor no válido en «$txt»")
        d[string(k)] = v
    end
    for (k, txt, _) in TES_VEC
        partes = split(replace(buf_str(TES_BUFS[k]), ';' => ','), [',', ' ']; keepempty = false)
        v = tryparse.(Float64, partes)
        (isempty(v) || any(isnothing, v)) && error("Lista no válida en «$txt»")
        d[string(k)] = Float64.(v)
    end
    for (k, _, _) in TES_BOOL
        d[string(k)] = TES_BOOLS[k][]
    end
    nb = length(d["freqs_banda"])
    for (k, txt, _) in TES_VEC
        length(d[string(k)]) == nb ||
            error("«$txt» debe tener $nb valores (uno por banda)")
    end
    (0 <= d["hr"] <= 100)                     || error("hr debe estar entre 0 y 100")
    d["T"] > 0 && d["T0"] > 0 && d["T01"] > 0 || error("Las temperaturas deben ser > 0 K")
    d["P"] > 0 && d["p0"] > 0                 || error("P y p0 deben ser > 0")
    all(>(0), d["T30_medido"])                || error("T30 debe ser > 0")
    d["aula"] = aula_script(TES_AULA[], Int.(round.(d["freqs_banda"])))
    return d
end

function ejecutar_tes!(sc)
    d = try
        leer_tes()
    catch e
        avisar!("mc", "Revisa los datos: " * (e isa ErrorException ? e.msg : sprint(showerror, e))); return
    end
    base = nombre_archivo(buf_str(TES_NOMBRE[]))
    isempty(base) && (base = "techo_eyring_sabine")
    carpeta = joinpath(DIR_TES, "TechoEyringSabine_" * Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS"))
    d["salida"] = carpeta
    d["nombre"] = base
    script   = joinpath(SRC, sc.file)
    proyecto = dirname(Base.active_project())
    tarea("Techo Eyring/Sabine: " * basename(carpeta); then = _ -> refrescar_tes!()) do
        isfile(script) || error("Falta el archivo: $script")
        mkpath(carpeta)
        ruta_p = joinpath(carpeta, base * "_params.json")
        for r in (ruta_p, ruta_tes_ultimos())
            open(r, "w") do io; JSON3.pretty(io, d); end
        end
        println("Parámetros guardados en ", ruta_p)
        cmd = Cmd(`$(Base.julia_cmd()) --project=$proyecto $script $ruta_p`; dir = ROOT)
        run(pipeline(cmd; stderr = stdout))
        println("Listo. Resultados en ", carpeta)
    end
end

# Panel: Monte Carlo del residuo del techo con dos aulas (mc_residuo_dos_aulas.jl)

const MRT_ARCHIVO = "mc_residuo_dos_aulas.jl"     # antes se llamaba montecarlo_residuo_techo.jl
es_mrt(sc) = basename(String(sc.file)) == MRT_ARCHIVO
const DIR_MRT = joinpath(RESULTADOS, "MonteCarloResiduoTecho")
ruta_mrt_ultimos() = joinpath(DIR_MRT, "ultimos_params.json")

const MRT_GRUPOS = [
    ("Muestreo", [
        (:N,    "Número de muestras, N", "100000"),
        (:seed, "Semilla aleatoria",     "7")]),
    ("Incertidumbres (relativas)", [
        (:T30_rel_sd, "T30: σ relativa (normal)",              "0.03"),
        (:V_rel_sd,   "Volumen: σ relativa (normal)",          "0.02"),
        (:S_rel_sd,   "Superficies: σ relativa (normal)",      "0.03"),
        (:alpha_rel,  "α de los materiales: ± relativo (uniforme)", "0.25"),
        (:k_sabine,   "Constante de Sabine (0.159–0.161)",     "0.159")]),
    ("Clima (aire, ISO 9613-1)", [
        (:T_min,  "Temperatura mínima (uniforme) [K]",  "299.15"),
        (:T_max,  "Temperatura máxima (uniforme) [K]",  "303.15"),
        (:P_med,  "Presión media (normal) [Pa]",        "93700"),
        (:P_sd,   "Presión, desviación (normal) [Pa]",  "1000"),
        (:hr_min, "Humedad mínima (uniforme) [%]",      "14"),
        (:hr_max, "Humedad máxima (uniforme) [%]",      "26")])]
const MRT_NUM = [c for (_, cs) in MRT_GRUPOS for c in cs]

# Volúmenes, superficies y alfa salen de las dos aulas elegidas (página "Materiales y fichas")
const MRT_VEC = [
    (:bandas,          "Bandas de octava [Hz]",     "250,500,1000,2000,4000"),
    (:T30_016,         "T30 aula 016 [s]",          "1.21,0.93,1.08,1.17,1.02"),
    (:T30_013,         "T30 aula 013 [s]",          "1.46,0.99,1.19,1.51,1.21")]
const MRT_AULA_016 = Ref("Aula 016")
const MRT_AULA_013 = Ref("Aula 013")

const MRT_STR = [
    (:datos_dir,    "Carpeta con los CSV del modelo", joinpath(ROOT, "Datos")),
    (:csv_resumen,  "Resumen del modelo por tercios",  "bandas_tercios_resumen.csv"),
    (:csv_muestras, "Muestras de α del modelo por tercios", "muestras_alpha_tercios.csv")]

const MRT_BOOL = [(:figuras, "Generar figuras (requiere CairoMakie)", true)]

const MRT_BUFS     = Dict{Symbol,Vector{UInt8}}()
const MRT_BOOLS    = Dict{Symbol,Base.RefValue{Bool}}()
const MRT_NOMBRE   = Ref(nuevo_buf("montecarlo_residuo_techo"; n = 64))
const MRT_CARPETAS = String[]
const MRT_CARP_SEL = Ref(1)

function refrescar_mrt!()
    empty!(MRT_CARPETAS)
    if isdir(DIR_MRT)
        ok(d) = isdir(joinpath(DIR_MRT, d)) &&
                any(endswith("_params.json"), readdir(joinpath(DIR_MRT, d)))
        append!(MRT_CARPETAS, sort(filter(ok, readdir(DIR_MRT)); rev = true))
    end
    MRT_CARP_SEL[] = clamp(MRT_CARP_SEL[], 1, max(1, length(MRT_CARPETAS)))
end

function aplicar_mrt!(d)
    for (k, _, def) in MRT_NUM
        MRT_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ? fmtnum(d[k]) : def; n = 64)
    end
    for (k, _, def) in MRT_VEC
        MRT_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ?
                                join(fmtnum.(collect(d[k])), ",") : def; n = 512)
    end
    for (k, _, def) in MRT_STR
        MRT_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ? String(d[k]) : def; n = 512)
    end
    for (k, _, def) in MRT_BOOL
        MRT_BOOLS[k] = Ref(d !== nothing && haskey(d, k) ? d[k] === true : def)
    end
    carpeta_datos_local!(MRT_BUFS)
    if d !== nothing && haskey(d, :aulas)
        haskey(d[:aulas], Symbol("016")) && (MRT_AULA_016[] = String(d[:aulas][Symbol("016")][:nombre]))
        haskey(d[:aulas], Symbol("013")) && (MRT_AULA_013[] = String(d[:aulas][Symbol("013")][:nombre]))
    else
        aula_de_json!(MRT_AULA_016, d)
    end
end

# Una carpeta de datos guardada en otro ordenador no existe aquí: se vuelve a la del proyecto
function carpeta_datos_local!(bufs)
    s = strip(buf_str(bufs[:datos_dir]))
    if !isempty(s) && !isdir(s)
        bufs[:datos_dir] = nuevo_buf(joinpath(ROOT, "Datos"); n = 512)
        log!("[!] La carpeta de datos «$s» no existe en este equipo; se usa $(joinpath(ROOT, "Datos")).")
    end
end

function init_mrt!(; defaults = false)
    d = nothing
    if !defaults && isfile(ruta_mrt_ultimos())
        d = try JSON3.read(read(ruta_mrt_ultimos(), String)) catch; nothing end
    end
    aplicar_mrt!(d)
    refrescar_mrt!()
end

function cargar_mrt!(carpeta)
    dir = joinpath(DIR_MRT, carpeta)
    fs  = filter(endswith("_params.json"), readdir(dir))
    isempty(fs) && error("No hay *_params.json en $dir")
    aplicar_mrt!(JSON3.read(read(joinpath(dir, first(fs)), String)))
    log!("Parámetros cargados desde «$carpeta».")
end

function panel_mrt()
    isempty(MRT_BUFS) && init_mrt!()
    barra_ejecuciones!("mrt", MRT_CARPETAS, MRT_CARP_SEL, cargar_mrt!, refrescar_mrt!,
                       () -> init_mrt!(; defaults = true))
    tarjeta("mrt_aulas", "Aulas: volumen, superficies y materiales",
            sub = "Un mismo material comparte su factor aleatorio en las dos aulas (error sistemático), " *
                  "así que debe tener el mismo α en ambas.") do
        selector_aula!("mrt016", MRT_AULA_016; etiqueta = "Aula pequeña (016)", bandas = bandas_int(MRT_BUFS[:bandas]))
        CImGui.Spacing(); CImGui.Separator(); CImGui.Spacing()
        selector_aula!("mrt013", MRT_AULA_013; etiqueta = "Aula grande (013)", bandas = bandas_int(MRT_BUFS[:bandas]))
    end
    CImGui.Spacing()
    tarjeta("mrt_b", "T30 medido por octava") do
        fila_lista_bandas!("mrt_fb", "Bandas de octava [Hz]", MRT_BUFS[:bandas])
        rejilla_bandas!("mrt_rej", bandas_de(MRT_BUFS[:bandas]),
                        [(t, MRT_BUFS[k]) for (k, t, _) in MRT_VEC[2:end]])
    end
    CImGui.Spacing()
    tarjeta("mrt_datos", "Datos del modelo para la comparación",
            sub = "Salida del MC del modelo acoplado (paso 2). Si no existen, se omite la comparación.") do
        tabla_param("mrt_str", MRT_STR, MRT_BUFS; ancho_valor = -5)
    end
    CImGui.Spacing()
    tarjetas_grupos!("mrt", MRT_GRUPOS, MRT_BUFS)
    tarjeta_salida!("mrt", MRT_BOOL, MRT_BOOLS, MRT_NOMBRE[], DIR_MRT, "MonteCarloResiduoTecho")
end

function leer_mrt()
    d = Dict{String,Any}()
    for (k, txt, _) in MRT_NUM
        v = tryparse(Float64, replace(strip(buf_str(MRT_BUFS[k])), ',' => '.'))
        v === nothing && error("Valor no válido en «$txt»")
        d[string(k)] = v
    end
    for (k, txt, _) in MRT_VEC
        partes = split(replace(buf_str(MRT_BUFS[k]), ';' => ','), [',', ' ']; keepempty = false)
        v = tryparse.(Float64, partes)
        (isempty(v) || any(isnothing, v)) && error("Lista no válida en «$txt»")
        d[string(k)] = Float64.(v)
    end
    for (k, txt, _) in MRT_STR
        s = strip(buf_str(MRT_BUFS[k]))
        isempty(s) && error("«$txt» está vacío")
        d[string(k)] = String(s)
    end
    for (k, _, _) in MRT_BOOL
        d[string(k)] = MRT_BOOLS[k][]
    end

    nb = length(d["bandas"])
    for (k, txt, _) in MRT_VEC
        length(d[string(k)]) == nb ||
            error("«$txt» debe tener $nb valores (uno por banda)")
    end
    d["N"] >= 10                                   || error("N debe ser al menos 10")
    all(d[string(k)] >= 0 for k in (:T30_rel_sd, :V_rel_sd, :S_rel_sd, :alpha_rel)) ||
        error("Las incertidumbres deben ser ≥ 0")
    0 <= d["alpha_rel"] < 1                        || error("α ± relativo debe estar en [0, 1)")
    d["k_sabine"] > 0                              || error("La constante de Sabine debe ser > 0")
    d["T_min"] > 0 && d["T_max"] > d["T_min"]      || error("Rango de T no válido (K, mín < máx)")
    d["P_med"] > 0 && d["P_sd"] > 0                || error("P media y desviación deben ser > 0")
    0 <= d["hr_min"] < d["hr_max"] <= 100          || error("Rango de hr no válido (0–100)")
    all(>(0), d["bandas"])                         || error("Las bandas deben ser > 0")
    bandas = Int.(round.(d["bandas"]))
    d["aulas"] = Dict("016" => aula_script(MRT_AULA_016[], bandas),
                      "013" => aula_script(MRT_AULA_013[], bandas))
    all(>(0), d["T30_016"]) && all(>(0), d["T30_013"]) || error("T30 debe ser > 0")
    for (k, txt, _) in MRT_VEC
        startswith(string(k), "alpha_") || continue
        all(a -> 0 <= a <= 1, d[string(k)]) || error("«$txt» debe estar entre 0 y 1")
    end
    return d
end

function ejecutar_mrt!(sc)
    d = try
        leer_mrt()
    catch e
        avisar!("mc", "Revisa los datos: " * (e isa ErrorException ? e.msg : sprint(showerror, e))); return
    end
    base = nombre_archivo(buf_str(MRT_NOMBRE[]))
    isempty(base) && (base = "montecarlo_residuo_techo")
    carpeta = joinpath(DIR_MRT, "MonteCarloResiduoTecho_" * Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS"))
    d["salida"] = carpeta
    d["nombre"] = base
    script   = joinpath(SRC, sc.file)
    proyecto = dirname(Base.active_project())
    tarea("MC residuo techo: " * basename(carpeta); then = _ -> refrescar_mrt!()) do
        isfile(script) || error("Falta el archivo: $script")
        for f in (d["csv_resumen"], d["csv_muestras"])
            isfile(joinpath(d["datos_dir"], f)) ||
                println("[AVISO] No existe ", joinpath(d["datos_dir"], f),
                        ": se omitirá la comparación con el modelo.")
        end
        mkpath(carpeta)
        ruta_p = joinpath(carpeta, base * "_params.json")
        for r in (ruta_p, ruta_mrt_ultimos())
            open(r, "w") do io; JSON3.pretty(io, d); end
        end
        println("Parámetros guardados en ", ruta_p)
        cmd = Cmd(`$(Base.julia_cmd()) --project=$proyecto $script $ruta_p`; dir = ROOT)
        run(pipeline(cmd; stderr = stdout))
        println("Listo. Resultados en ", carpeta)
    end
end

# Panel: MC del residuo del techo por tercios y octavas (mc_residuo_016.jl)

const MCT_ARCHIVO = "mc_residuo_016.jl"
es_mct(sc) = basename(String(sc.file)) == MCT_ARCHIVO
const DIR_MCT = joinpath(RESULTADOS, "MonteCarloTecho")
ruta_mct_ultimos() = joinpath(DIR_MCT, "ultimos_params.json")

const MCT_GRUPOS = [
    ("Muestreo", [
        (:N,    "Número de muestras, N", "20000"),
        (:seed, "Semilla aleatoria",     "1")]),
    ("Incertidumbre (distribuciones a priori)", [
        (:V_sigma_rel, "Volumen: σ relativa (normal truncada ±10 %)", "0.01"),
        (:k_sigma,     "Factor de los materiales: σ (log-normal, media 1)", "0.25")]),
    ("Aire (ISO 9613-1)", [
        (:T,   "Temperatura del aula, T [K]",          "294.5"),
        (:T0,  "Temperatura de referencia, T₀ [K]",    "293.15"),
        (:p0,  "Presión de referencia, p₀ [Pa]",       "101325.0"),
        (:P,   "Presión atmosférica, P [Pa]",          "93700.0"),
        (:hr,  "Humedad relativa, hr [%]",             "50"),
        (:T01, "Punto triple del agua, T₀₁ [K]",       "273.16")])]
const MCT_NUM = [c for (_, cs) in MCT_GRUPOS for c in cs]

# El volumen, las superficies y su alfa salen del aula elegida (página "Materiales y fichas")
const MCT_AULA = Ref("Aula 016")
const MCT_VEC = [
    (:t30_medio18,      "T30 medio de respaldo [s]",
     "1.43,1.50,1.66,1.50,1.31,1.18,1.10,0.97,0.98,1.07,1.18,1.21,1.24,1.26,1.20,1.16,1.13,1.11")]
const MCT_NVEC = Dict(:t30_medio18 => 18)       # el resto: 6 valores

const MCT_STR = [
    (:datos_dir, "Carpeta de datos", joinpath(ROOT, "Datos")),
    (:t30_csv,   "T30 por posición (20 posiciones × 18 tercios)", "T30_posiciones_tercios.csv")]
const MCT_FORMULA_OPC = ["eyring", "sabine", "fitzroy_kuttruff"]
const MCT_FORMULA_SEL = Ref(1)
const MCT_INTERP_OPC = ["loglin", "escalon"]
const MCT_MODO_OPC   = ["media", "posicion"]
const MCT_INTERP_SEL = Ref(1)
const MCT_MODO_SEL   = Ref(1)
const MCT_BOOL = [(:figuras, "Generar figuras (requiere CairoMakie)", true)]

const MCT_BUFS     = Dict{Symbol,Vector{UInt8}}()
const MCT_BOOLS    = Dict{Symbol,Base.RefValue{Bool}}()
const MCT_NOMBRE   = Ref(nuevo_buf("mc_residuo_016"; n = 64))
const MCT_CARPETAS = String[]
const MCT_CARP_SEL = Ref(1)

function refrescar_mct!()
    empty!(MCT_CARPETAS)
    if isdir(DIR_MCT)
        ok(d) = isdir(joinpath(DIR_MCT, d)) &&
                any(endswith("_params.json"), readdir(joinpath(DIR_MCT, d)))
        append!(MCT_CARPETAS, sort(filter(ok, readdir(DIR_MCT)); rev = true))
    end
    MCT_CARP_SEL[] = clamp(MCT_CARP_SEL[], 1, max(1, length(MCT_CARPETAS)))
end

function aplicar_mct!(d)
    for (k, _, def) in MCT_NUM
        MCT_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ? fmtnum(d[k]) : def; n = 64)
    end
    for (k, _, def) in MCT_VEC
        MCT_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ?
                                join(fmtnum.(collect(d[k])), ",") : def; n = 512)
    end
    for (k, _, def) in MCT_STR
        MCT_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ? String(d[k]) : def; n = 512)
    end
    for (k, _, def) in MCT_BOOL
        MCT_BOOLS[k] = Ref(d !== nothing && haskey(d, k) ? d[k] === true : def)
    end
    MCT_INTERP_SEL[] = d !== nothing && haskey(d, :mat_interp) ?
        something(findfirst(==(String(d[:mat_interp])), MCT_INTERP_OPC), 1) : 1
    MCT_MODO_SEL[] = d !== nothing && haskey(d, :t30_modo) ?
        something(findfirst(==(String(d[:t30_modo])), MCT_MODO_OPC), 1) : 1
    MCT_FORMULA_SEL[] = d !== nothing && haskey(d, :formula) ?
        something(findfirst(==(String(d[:formula])), MCT_FORMULA_OPC), 1) : 1
    carpeta_datos_local!(MCT_BUFS)
    aula_de_json!(MCT_AULA, d)
end

function init_mct!(; defaults = false)
    d = nothing
    if !defaults && isfile(ruta_mct_ultimos())
        d = try JSON3.read(read(ruta_mct_ultimos(), String)) catch; nothing end
    end
    aplicar_mct!(d)
    refrescar_mct!()
end

function cargar_mct!(carpeta)
    dir = joinpath(DIR_MCT, carpeta)
    fs  = filter(endswith("_params.json"), readdir(dir))
    isempty(fs) && error("No hay *_params.json en $dir")
    aplicar_mct!(JSON3.read(read(joinpath(dir, first(fs)), String)))
    log!("Parámetros cargados desde «$carpeta».")
end

const VER_INTERP  = ["Log-lineal", "Escalón"]
const VER_T30MODO = ["T30 medio", "Por posición"]
const VER_FORMULA = ["Eyring", "Sabine", "Fitzroy-Kuttruff"]
const TERCIOS_18  = ["100", "125", "160", "200", "250", "315", "400", "500", "630", "800",
                     "1k", "1.25k", "1.6k", "2k", "2.5k", "3.15k", "4k", "5k"]

function panel_mct()
    isempty(MCT_BUFS) && init_mct!()
    barra_ejecuciones!("mct", MCT_CARPETAS, MCT_CARP_SEL, cargar_mct!, refrescar_mct!,
                       () -> init_mct!(; defaults = true))
    tarjeta("mct_aula", "Aula: volumen, superficies y materiales",
            sub = "Cada superficie tiene su propio factor aleatorio en el Monte Carlo (k_<superficie>). " *
                  "Para Fitzroy-Kuttruff hace falta al menos una superficie del grupo «pared».") do
        selector_aula!("mct", MCT_AULA)
    end
    CImGui.Spacing()
    tarjeta("mct_datos", "Datos de entrada y método") do
        tabla_param("mct_str", MCT_STR, MCT_BUFS; ancho_valor = -5)
        tabla("mct_opc", [("Parámetro", -3), ("Valor", -5), ("Unidad", 70)]; cabecera = false) do
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Fórmula del residuo")
            pista("Fórmula de reverberación con la que se despeja la absorción del techo.")
            col!(); combo!("##mct_formula", VER_FORMULA, MCT_FORMULA_SEL; w = -FLT_MIN); col!()
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Interpolación de octavas a tercios")
            pista("Cómo se pasan los α de los materiales (por octava) a tercios de octava.")
            col!(); combo!("##mct_interp", VER_INTERP, MCT_INTERP_SEL; w = -FLT_MIN); col!()
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Incertidumbre del T30")
            pista("T30 medio: dispersión del promedio. Por posición: se muestrea entre las 20 posiciones medidas.")
            col!(); combo!("##mct_modo", VER_T30MODO, MCT_MODO_SEL; w = -FLT_MIN); col!()
        end
    end
    CImGui.Spacing()
    tarjetas_grupos!("mct", MCT_GRUPOS, MCT_BUFS)
    tarjeta("mct_t30", "T30 medio de respaldo [s]",
            sub = "Solo se usa si no existe el CSV de T30 por posición.") do
        rejilla_bandas!("mct_rej18", TERCIOS_18, [("T30 [s]", MCT_BUFS[:t30_medio18])]; ancho_etq = 90)
    end
    CImGui.Spacing()
    tarjeta_salida!("mct", MCT_BOOL, MCT_BOOLS, MCT_NOMBRE[], DIR_MCT, "MonteCarloTecho")
end

function leer_mct()
    d = Dict{String,Any}()
    for (k, txt, _) in MCT_NUM
        v = tryparse(Float64, replace(strip(buf_str(MCT_BUFS[k])), ',' => '.'))
        v === nothing && error("Valor no válido en «$txt»")
        d[string(k)] = v
    end
    for (k, txt, _) in MCT_VEC
        partes = split(replace(buf_str(MCT_BUFS[k]), ';' => ','), [',', ' ']; keepempty = false)
        v = tryparse.(Float64, partes)
        (isempty(v) || any(isnothing, v)) && error("Lista no válida en «$txt»")
        n = get(MCT_NVEC, k, 6)
        length(v) == n || error("«$txt» debe tener $n valores")
        d[string(k)] = Float64.(v)
    end
    for (k, txt, _) in MCT_STR
        s = strip(buf_str(MCT_BUFS[k]))
        isempty(s) && error("«$txt» está vacío")
        d[string(k)] = String(s)
    end
    for (k, _, _) in MCT_BOOL
        d[string(k)] = MCT_BOOLS[k][]
    end
    d["mat_interp"] = MCT_INTERP_OPC[MCT_INTERP_SEL[]]
    d["t30_modo"]   = MCT_MODO_OPC[MCT_MODO_SEL[]]
    d["formula"]    = MCT_FORMULA_OPC[MCT_FORMULA_SEL[]]

    d["N"] >= 10                              || error("N debe ser al menos 10")
    d["V_sigma_rel"] > 0 && d["k_sigma"] > 0  || error("Las sigmas deben ser > 0")
    (0 <= d["hr"] <= 100)                     || error("hr debe estar entre 0 y 100")
    d["T"] > 0 && d["T0"] > 0 && d["T01"] > 0 || error("Las temperaturas deben ser > 0 K")
    d["P"] > 0 && d["p0"] > 0                 || error("P y p0 deben ser > 0")
    all(>(0), d["t30_medio18"])               || error("T30 debe ser > 0")
    d["aula"] = aula_script(MCT_AULA[], OCT_CATALOGO)
    d["formula"] == "fitzroy_kuttruff" &&
        !any(s -> s["grupo_fk"] == "pared", d["aula"]["superficies"]) &&
        error("Fitzroy-Kuttruff necesita al menos una superficie del grupo «pared» en el aula")
    return d
end

function ejecutar_mct!(sc)
    d = try
        leer_mct()
    catch e
        avisar!("mc", "Revisa los datos: " * (e isa ErrorException ? e.msg : sprint(showerror, e))); return
    end
    base = nombre_archivo(buf_str(MCT_NOMBRE[]))
    isempty(base) && (base = "mc_residuo_016")
    carpeta = joinpath(DIR_MCT, "MonteCarloTecho_" * Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS"))
    d["salida"] = carpeta
    d["nombre"] = base
    script   = joinpath(SRC, sc.file)
    proyecto = dirname(Base.active_project())
    tarea("Monte Carlo techo: " * basename(carpeta); then = _ -> refrescar_mct!()) do
        isfile(script) || error("Falta el archivo: $script")
        isfile(joinpath(d["datos_dir"], d["t30_csv"])) ||
            println("[AVISO] No existe ", joinpath(d["datos_dir"], d["t30_csv"]),
                    ": se usará la dispersión emulada (IC aproximados).")
        mkpath(carpeta)
        ruta_p = joinpath(carpeta, base * "_params.json")
        for r in (ruta_p, ruta_mct_ultimos())
            open(r, "w") do io; JSON3.pretty(io, d); end
        end
        println("Parámetros guardados en ", ruta_p)
        cmd = Cmd(`$(Base.julia_cmd()) --threads=auto --project=$proyecto $script $ruta_p`; dir = ROOT)
        run(pipeline(cmd; stderr = stdout))
        println("Listo. Resultados en ", carpeta)
    end
end

# Panel: MC del modelo acoplado (mc_acoplado.jl)

const ACO_ARCHIVO = "mc_acoplado.jl"
es_aco(sc) = basename(String(sc.file)) == ACO_ARCHIVO
const DIR_ACO = joinpath(RESULTADOS, "MonteCarloAcoplado")
const DIR_AJU = joinpath(RESULTADOS, "Optimizador", "ajustes")
ruta_aco_ultimos() = joinpath(DIR_ACO, "ultimos_params.json")

const ACO_GRUPOS = [
    ("Muestreo", [
        (:N,    "Número de muestras, N", "2000"),
        (:seed, "Semilla aleatoria",     "1")]),
    ("Ajuste del optimizador", [
        (:h_mm, "Espesor de la losa, h (0 = el del CSV o 15 mm) [mm]", "0")]),
    ("Extras del modelo (0 = no se aplica; distinto de 0 pisa el valor del caso)", [
        (:Rf,       "Resistencia de la cara, Rf [N·s/m³]",           "0"),
        (:dloss,    "Pérdidas del aire del plenum, δ",               "0"),
        (:film_par, "Película en paralelo Rf‖ms (1 = sí)",           "0"),
        (:tau,      "Cara por áreas: fracción abierta, τ",           "0"),
        (:b_cara,   "Cara por áreas: anchura de rendija, b [m]",     "0"),
        (:t_cara,   "Cara por áreas: profundidad, t [m]",            "0"),
        (:m_cara,   "Cara por áreas: masa de la piel, m [kg/m²]",    "0"),
        (:Rc,       "Nervio: resistencia de acoplo, Rc [Rayl]",      "0"),
        (:mc,       "Nervio: masa de acoplo, mc [kg/m²]",            "0"),
        (:wn,       "Nervio: anchura efectiva, wn (0 = auto) [mm]",  "0"),
        (:PA,       "Borde: perímetro/área, P_e/A_c [1/m]",          "0"),
        (:Re,       "Borde: resistencia, Re [Pa·s/m²]",              "0"),
        (:me,       "Borde: masa, me [kg/m³]",                       "0"),
        (:frame,    "Marco elástico de Biot (1 = sí)",               "0")])]
const ACO_NUM = [c for (_, cs) in ACO_GRUPOS for c in cs]

const ACO_STR = [
    (:residuo_base,    "Prefijo de los CSV del residuo",          "mc_residuo_016_residuo_techo"),
    (:formula_residuo, "Fórmula del residuo",                     "eyring"),
    (:modelo_dir,      "Carpeta del modelo (vacío = automática)", "")]
const ACO_FORMULAS = ["eyring", "sabine", "fk"]
const VER_FORMULAS = ["Eyring", "Sabine", "Fitzroy-Kuttruff"]
const VER_ACO_MODO = ["Monte Carlo", "Comprobar el caso fijo", "Barrido de dA", "Listar carpetas de ajustes"]
const VER_ACO_CONV = ["Como el ajuste", "Fina"]
const VER_ACO_RES  = ["Completa", "Rápida"]
const ACO_BOOL = [(:figuras, "Generar figuras (requiere CairoMakie)", true)]

# Incertidumbres: semiancho relativo u de cada parámetro (0 = fijo). Se muestrea Uniform(c(1-u), c(1+u)); el script lo recibe como u_<parámetro>
const ACO_INC = [
    (:h,      "h  espesor de la losa",                      0.10),
    (:sigma,  "σ  resistividad al flujo",                   0.60),
    (:phi,    "φ  porosidad",                               0.032),
    (:alpha,  "α∞  tortuosidad",                            0.125),
    (:lambda, "Λ  longitud característica viscosa",         0.30),
    (:rL,     "rL = Λ'/Λ",                                  0.50),
    (:rK,     "rK = k0'·σ/η",                               0.50),
    (:ms,     "ms  masa de la cara (sin cara por áreas)",   0.38),
    (:tau,    "τ  fracción abierta",                        0.08),
    (:b_cara, "b  anchura de rendija",                      0.08),
    (:m_cara, "m  masa de la piel",                         0.08),
    (:dA,     "dA",                                         0.0),
    (:d2,     "d2",                                         0.0),
    (:fv,     "fv",                                         0.0),
    (:f2,     "f2",                                         0.0),
    (:th0,    "θ0",                                         0.0),
    (:sig_th, "σθ",                                         0.0),
    (:th_min, "θmín",                                       0.0)]
const ACO_INC_CAB = Dict(
    :h   => "Losa porosa",
    :tau => "Cara por áreas (solo si τ > 0 en el caso)",
    :dA  => "Geometría de la cavidad (mejor fija)",
    :th0 => "Ángulos de incidencia")
const ACO_UNIT = Dict(:sigma => "N·s/m⁴", :lambda => "µm", :h => "mm", :ms => "g/m²",
    :b_cara => "µm", :m_cara => "g/m²", :dA => "mm", :d2 => "mm",
    :th0 => "°", :sig_th => "°", :th_min => "°")
# Columna de la tabla del optimizador de la que sale el centro de cada parámetro
const ACO_COL = Dict(:sigma => "sigma", :phi => "phi", :alpha => "alpha_inf",
    :lambda => "lambda_um", :ms => "ms_g", :tau => "tau_f", :b_cara => "b_f_um",
    :m_cara => "m_f_g", :dA => "da_mm", :d2 => "d2_mm", :fv => "fv", :f2 => "f2",
    :th0 => "th0", :sig_th => "sth", :th_min => "thmin")
# Centros por defecto (sin ajuste elegido)
const ACO_CENTRO_DEF = Dict(:sigma => 2500.0, :phi => 0.92, :alpha => 1.6, :lambda => 36.0,
    :rL => 2.0, :ms => 65.0, :dA => 900.0, :d2 => 500.0, :fv => 0.10, :f2 => 0.45,
    :th0 => 45.0, :sig_th => 16.0, :th_min => 30.0)

const ACO_MODO_OPC = ["mc", "check", "barrido", "ajustes"]
const ACO_CONV_OPC = ["ajuste", "fino"]
const ACO_RES_OPC  = ["full", "fast"]
const ACO_MODO_SEL = Ref(1)
const ACO_CONV_SEL = Ref(1)
const ACO_RES_SEL  = Ref(1)

const ACO_BUFS      = Dict{Symbol,Vector{UInt8}}()
const ACO_BOOLS     = Dict{Symbol,Base.RefValue{Bool}}()
const ACO_NOMBRE    = Ref(nuevo_buf("mc_acoplado"; n = 64))
const ACO_FILTRO    = Ref(nuevo_buf(""; n = 64))
const ACO_CARPETAS  = String[]          # ejecuciones anteriores de este panel
const ACO_CARP_SEL  = Ref(1)
const ACO_RESID     = String[]          # carpetas MonteCarloTecho_* con el residuo
const ACO_RESID_SEL = Ref(1)
const ACO_AJU       = String[]          # carpetas de ajustes (1 = ninguno)
const ACO_AJU_SEL   = Ref(1)
const ACO_CSVS_P    = String[]          # CSV con columnas "caso" y "sigma"
const ACO_CSVP_SEL  = Ref(1)
const ACO_CSVS_R    = String[]          # CSV resumen (1 = ninguno)
const ACO_CSVR_SEL  = Ref(1)
const ACO_CASOS     = String[]          # nombres de todos los casos del CSV de parámetros
const ACO_CASO      = Ref("")           # caso elegido
const ACO_TP        = Ref{Any}(nothing) # (cabecera, filas) del CSV de parámetros
const ACO_TR        = Ref{Any}(nothing) # (cabecera, filas) del CSV resumen
const ACO_INFO      = String[]          # texto con los datos del caso elegido

# Lectura de CSV (respeta comillas)
function csv_campos_gui(l)
    out = String[]; buf = IOBuffer(); q = false
    for c in l
        if c == '"';            q = !q
        elseif c == ',' && !q;  push!(out, String(take!(buf)))
        else;                   print(buf, c)
        end
    end
    push!(out, String(take!(buf)))
    return String.(strip.(out))
end

function leer_csv_gui(path)
    ls = filter(!isempty, strip.(readlines(path)))
    length(ls) < 2 && return (String[], Vector{String}[])
    h = lowercase.(csv_campos_gui(lstrip(ls[1], '\ufeff')))
    filas = filter(f -> length(f) == length(h), [csv_campos_gui(l) for l in ls[2:end]])
    return (h, filas)
end

function _fila_caso(t, nombre)
    t === nothing && return nothing
    h, filas = t
    ic = findfirst(==("caso"), h); ic === nothing && return nothing
    i = findfirst(f -> f[ic] == nombre, filas); i === nothing && return nothing
    return Dict(zip(h, filas[i]))
end

function actualizar_info_aco!()
    empty!(ACO_INFO)
    fila = _fila_caso(ACO_TP[], ACO_CASO[])
    fila === nothing && return
    g(k) = get(fila, k, "?")
    push!(ACO_INFO, "σ=$(g("sigma"))  φ=$(g("phi"))  α∞=$(g("alpha_inf"))  Λ=$(g("lambda_um")) µm  k0'=$(g("k0p_e10"))e-10")
    push!(ACO_INFO, "dA=$(g("da_mm")) mm  d2=$(g("d2_mm")) mm  fv=$(g("fv"))  f2=$(g("f2"))  Lp=$(g("lp_m")) m  p=$(g("curve_p"))  δ=$(g("dloss"))")
    push!(ACO_INFO, "cara=$(g("cara"))  τ=$(g("tau_f"))  b=$(g("b_f_um")) µm  m=$(g("m_f_g")) g  t=$(g("t_f_mm")) mm")
    fr = _fila_caso(ACO_TR[], ACO_CASO[])
    if fr !== nothing
        h(k) = get(fr, k, "?")
        push!(ACO_INFO, "Resumen: rmse_aula=$(h("rmse_aula"))  rmse_ficha=$(h("rmse_ficha"))  pérdida=$(h("perdida"))  pico=$(h("pico_hz")) Hz")
    end
end

# Carga los nombres de los casos y las dos tablas según los CSV elegidos
function cargar_casos_aco!()
    empty!(ACO_CASOS); ACO_TP[] = nothing; ACO_TR[] = nothing
    if ACO_AJU_SEL[] > 1
        dir = joinpath(DIR_AJU, ACO_AJU[ACO_AJU_SEL[]])
        if !isempty(ACO_CSVS_P)
            t = try leer_csv_gui(joinpath(dir, ACO_CSVS_P[ACO_CSVP_SEL[]])) catch; nothing end
            if t !== nothing
                ACO_TP[] = t
                ic = findfirst(==("caso"), t[1])
                ic === nothing || append!(ACO_CASOS, [f[ic] for f in t[2]])
            end
        end
        if ACO_CSVR_SEL[] > 1
            ACO_TR[] = try leer_csv_gui(joinpath(dir, ACO_CSVS_R[ACO_CSVR_SEL[]])) catch; nothing end
        end
    end
    ACO_CASO[] in ACO_CASOS || (ACO_CASO[] = isempty(ACO_CASOS) ? "" : ACO_CASOS[1])
    actualizar_info_aco!()
end

function _sel_texto!(sel, lista, d, clave)
    (d !== nothing && haskey(d, clave)) || return
    s = String(d[clave]); isempty(s) && return
    i = findfirst(==(basename(rstrip(s, ['\\', '/']))), lista)
    i === nothing || (sel[] = i)
end
function _sel_opc!(sel, opc, d, clave)
    (d !== nothing && haskey(d, clave)) || return
    i = findfirst(==(String(d[clave])), opc)
    i === nothing || (sel[] = i)
end

# Clasifica los CSV de la carpeta de ajuste: con "sigma" son parámetros; sin ella, resumen
function escanear_ajuste_aco!(d = nothing)
    empty!(ACO_CSVS_P); empty!(ACO_CSVS_R); push!(ACO_CSVS_R, "(ninguno)")
    if ACO_AJU_SEL[] > 1
        dir = joinpath(DIR_AJU, ACO_AJU[ACO_AJU_SEL[]])
        for f in sort(readdir(dir))
            endswith(lowercase(f), ".csv") || continue
            h = try first(leer_csv_gui(joinpath(dir, f))) catch; String[] end
            "caso" in h || continue
            "sigma" in h ? push!(ACO_CSVS_P, f) : push!(ACO_CSVS_R, f)
        end
    end
    ACO_CSVP_SEL[] = 1
    ACO_CSVR_SEL[] = length(ACO_CSVS_R) > 1 ? 2 : 1
    _sel_texto!(ACO_CSVP_SEL, ACO_CSVS_P, d, :ajuste_params_csv)
    _sel_texto!(ACO_CSVR_SEL, ACO_CSVS_R, d, :ajuste_resumen_csv)
    cargar_casos_aco!()
end

function refrescar_aco!()
    empty!(ACO_CARPETAS)
    if isdir(DIR_ACO)
        ok(d) = isdir(joinpath(DIR_ACO, d)) &&
                any(endswith("_params.json"), readdir(joinpath(DIR_ACO, d)))
        append!(ACO_CARPETAS, sort(filter(ok, readdir(DIR_ACO)); rev = true))
    end
    empty!(ACO_RESID)
    if isdir(DIR_MCT)
        ok2(d) = isdir(joinpath(DIR_MCT, d)) &&
                 any(f -> occursin("residuo_techo_resumen", f), readdir(joinpath(DIR_MCT, d)))
        append!(ACO_RESID, sort(filter(ok2, readdir(DIR_MCT)); rev = true))
    end
    empty!(ACO_AJU); push!(ACO_AJU, "(ninguno: caso final por defecto)")
    if isdir(DIR_AJU)
        carp = filter(d -> isdir(joinpath(DIR_AJU, d)), readdir(DIR_AJU))
        sort!(carp; by = d -> mtime(joinpath(DIR_AJU, d)), rev = true)
        append!(ACO_AJU, carp)
    end
    ACO_CARP_SEL[]  = clamp(ACO_CARP_SEL[],  1, max(1, length(ACO_CARPETAS)))
    ACO_RESID_SEL[] = clamp(ACO_RESID_SEL[], 1, max(1, length(ACO_RESID)))
    ACO_AJU_SEL[]   = clamp(ACO_AJU_SEL[],   1, length(ACO_AJU))
end

function aplicar_aco!(d)
    refrescar_aco!()
    for (k, _, def) in ACO_NUM
        ACO_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ? fmtnum(d[k]) : def; n = 64)
    end
    for (k, _, def) in ACO_STR
        ACO_BUFS[k] = nuevo_buf(d !== nothing && haskey(d, k) ? String(d[k]) : def; n = 512)
    end
    for (k, _, def) in ACO_INC
        s = Symbol("u_", k)
        ACO_BUFS[s] = nuevo_buf(d !== nothing && haskey(d, s) ? fmtnum(d[s]) : string(def); n = 64)
    end
    for (k, _, def) in ACO_BOOL
        ACO_BOOLS[k] = Ref(d !== nothing && haskey(d, k) ? d[k] === true : def)
    end
    ACO_MODO_SEL[] = 1; ACO_CONV_SEL[] = 1; ACO_RES_SEL[] = 1; ACO_AJU_SEL[] = 1
    _sel_opc!(ACO_MODO_SEL, ACO_MODO_OPC, d, :modo)
    _sel_opc!(ACO_CONV_SEL, ACO_CONV_OPC, d, :conv)
    _sel_opc!(ACO_RES_SEL,  ACO_RES_OPC,  d, :res)
    _sel_texto!(ACO_RESID_SEL, ACO_RESID, d, :residuo_dir)
    _sel_texto!(ACO_AJU_SEL,   ACO_AJU,   d, :ajuste_dir)
    ACO_CASO[] = d !== nothing && haskey(d, :caso) ? String(d[:caso]) : ""
    escanear_ajuste_aco!(d)
end

function init_aco!(; defaults = false)
    d = nothing
    if !defaults && isfile(ruta_aco_ultimos())
        d = try JSON3.read(read(ruta_aco_ultimos(), String)) catch; nothing end
    end
    aplicar_aco!(d)
end

function cargar_aco!(carpeta)
    dir = joinpath(DIR_ACO, carpeta)
    fs  = filter(endswith("_params.json"), readdir(dir))
    isempty(fs) && error("No hay *_params.json en $dir")
    aplicar_aco!(JSON3.read(read(joinpath(dir, first(fs)), String)))
    log!("Parámetros cargados desde «$carpeta».")
end

function reset_inc!()
    for (k, _, def) in ACO_INC
        ACO_BUFS[Symbol("u_", k)] = nuevo_buf(string(def); n = 64)
    end
end

# Centro del parámetro (del caso elegido, o el por defecto) para mostrar el rango que se muestrea
function centro_aco(k)
    fila = _fila_caso(ACO_TP[], ACO_CASO[])
    g(c) = fila === nothing ? nothing : tryparse(Float64, get(fila, c, ""))
    if k == :h
        v = tryparse(Float64, replace(strip(buf_str(ACO_BUFS[:h_mm])), ',' => '.'))
        return (v !== nothing && v > 0) ? v : 15.0
    elseif k == :rK
        return nothing
    elseif k == :rL && fila !== nothing
        a, b = g("lambda_um"), g("lambdap_um")
        return (a !== nothing && b !== nothing && a != 0) ? b / a : nothing
    end
    if fila !== nothing && haskey(ACO_COL, k)
        v = g(ACO_COL[k])
        return v
    end
    return get(ACO_CENTRO_DEF, k, nothing)
end

function fila_inc!(k, txt)
    cab = get(ACO_INC_CAB, k, nothing)
    if cab !== nothing
        fila!(); CImGui.TableSetBgColor(CImGui.ImGuiTableBgTarget_RowBg0,
                                        CImGui.ColorConvertFloat4ToU32(AZUL_SUAVE))
        col!(); texto_negrita(cab); col!(); col!()
    end
    buf = ACO_BUFS[Symbol("u_", k)]
    fila!(); col!(); CImGui.AlignTextToFramePadding(); texto(txt)
    col!(); llenar!(); CImGui.InputText("##aco_u_" * string(k), buf, length(buf))
    col!(); CImGui.AlignTextToFramePadding()
    u = tryparse(Float64, replace(strip(buf_str(buf)), ',' => '.'))
    c = centro_aco(k); un = get(ACO_UNIT, k, "")
    if c === nothing || !isfinite(c)
        texto_gris("centro desconocido")
    elseif u === nothing || u <= 0
        texto_gris("fijo en $(round(c, sigdigits = 5)) $un")
    else
        texto("$(round(c * (1 - u), sigdigits = 4)) … $(round(c * (1 + u), sigdigits = 4)) $un")
    end
end

function fila_opcion!(etq, id, ver, sel, tip = "")
    fila!(); col!(); CImGui.AlignTextToFramePadding(); texto(etq); pista(tip)
    col!(); combo!(id, ver, sel; w = -FLT_MIN)
end

const ACO_FORMULA_SEL = Ref(1)

function panel_aco()
    isempty(ACO_BUFS) && init_aco!()
    barra_ejecuciones!("aco", ACO_CARPETAS, ACO_CARP_SEL, cargar_aco!,
                       () -> (refrescar_aco!(); escanear_ajuste_aco!()), () -> init_aco!(; defaults = true))

    w = ancho_col(2)
    tarjeta("aco_que", "Qué ejecutar"; ancho = w) do
        tabla("aco_t_que", [("Opción", -3), ("Valor", -4)]; cabecera = false) do
            fila_opcion!("Modo", "##aco_modo", VER_ACO_MODO, ACO_MODO_SEL,
                         "Monte Carlo: propaga las incertidumbres de abajo.\n" *
                         "Comprobar el caso fijo: evalúa el caso sin incertidumbre (debe coincidir con el optimizador).\n" *
                         "Barrido de dA: varía la profundidad del plenum.\nListar: muestra qué lee de cada carpeta de ajustes.")
            fila_opcion!("Convención de bandas", "##aco_conv", VER_ACO_CONV, ACO_CONV_SEL)
            fila_opcion!("Resolución de la cavidad", "##aco_res", VER_ACO_RES, ACO_RES_SEL,
                         "Rápida reduce modos y armónicos (para pruebas).")
        end
        tabla("aco_t_mue", [("Opción", -3), ("Valor", -4)]; cabecera = false) do
            for (k, txt, _) in ACO_GRUPOS[1][2]
                fila!(); col!(); CImGui.AlignTextToFramePadding(); texto(txt)
                col!(); llenar!(); CImGui.InputText("##aco_" * string(k), ACO_BUFS[k], length(ACO_BUFS[k]))
            end
        end
    end
    CImGui.SameLine(0f0, 12f0)
    tarjeta("aco_res", "1 · Residuo del aula"; ancho = w) do
        ACO_FORMULA_SEL[] = something(findfirst(==(lowercase(strip(buf_str(ACO_BUFS[:formula_residuo])))), ACO_FORMULAS), 1)
        tabla("aco_t_res", [("Opción", -4), ("Valor", -5)]; cabecera = false) do
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Ejecución del MC")
            col!(); combo!("##aco_resid", isempty(ACO_RESID) ? ["(ninguna: ejecuta antes el paso 1)"] : ACO_RESID,
                           ACO_RESID_SEL; w = -FLT_MIN)
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Prefijo de los CSV")
            col!(); llenar!(); CImGui.InputText("##aco_residuo_base", ACO_BUFS[:residuo_base], length(ACO_BUFS[:residuo_base]))
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Fórmula del residuo")
            col!(); combo!("##aco_formula", VER_FORMULAS, ACO_FORMULA_SEL; w = -FLT_MIN) &&
                (ACO_BUFS[:formula_residuo] = nuevo_buf(ACO_FORMULAS[ACO_FORMULA_SEL[]]; n = 512))
        end
        if !isempty(ACO_RESID)
            dir  = joinpath(DIR_MCT, ACO_RESID[ACO_RESID_SEL[]])
            base = strip(buf_str(ACO_BUFS[:residuo_base]))
            for (suf, et) in (("_resumen", "Octavas"), ("_tercios", "Tercios"))
                f = base * suf * ".csv"
                isfile(joinpath(dir, f)) ? insignia("ENCONTRADO", VERDE) : insignia("NO ENCONTRADO", ROJO)
                CImGui.SameLine(); texto_gris(et * ": " * f)
            end
        end
    end
    CImGui.Spacing()

    tarjeta("aco_opt", "2 · Caso del optimizador",
            sub = "Las distribuciones se centran en los parámetros del caso elegido.") do
        tabla("aco_t_opt", [("Opción", -2), ("Valor", -5)]; cabecera = false) do
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Carpeta de ajuste")
            col!(); combo!("##aco_aju", ACO_AJU, ACO_AJU_SEL; w = -FLT_MIN) && (ACO_CASO[] = ""; escanear_ajuste_aco!())
            if ACO_AJU_SEL[] > 1
                fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("CSV de parámetros")
                col!(); combo!("##aco_csvp", isempty(ACO_CSVS_P) ? ["(ninguno con columnas caso + sigma)"] : ACO_CSVS_P,
                               ACO_CSVP_SEL; w = -FLT_MIN) && cargar_casos_aco!()
                fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("CSV resumen (opcional)")
                col!(); combo!("##aco_csvr", ACO_CSVS_R, ACO_CSVR_SEL; w = -FLT_MIN) && cargar_casos_aco!()
            end
        end
        if ACO_AJU_SEL[] > 1
            filtro = lowercase(strip(buf_str(ACO_FILTRO[])))
            lista  = isempty(filtro) ? ACO_CASOS : filter(n -> occursin(filtro, lowercase(n)), ACO_CASOS)
            entrada!("##aco_filtro", ACO_FILTRO[]; w = 300, pista = "Filtrar casos por texto")
            CImGui.SameLine(); insignia("$(length(lista)) de $(length(ACO_CASOS)) casos", AZUL)
            if isempty(lista)
                texto_gris("Ningún caso coincide.")
            else
                if !(ACO_CASO[] in lista)
                    ACO_CASO[] = lista[1]; actualizar_info_aco!()
                end
                tabla("aco_casos", [("Caso", -1)]; alto = min(32f0 + 26f0 * length(lista), 170f0)) do
                    for (i, n) in enumerate(lista)
                        fila!(); col!()
                        CImGui.Selectable(n * "##ac$i", n == ACO_CASO[]) &&
                            (ACO_CASO[] = n; actualizar_info_aco!())
                    end
                end
                if !isempty(ACO_INFO)
                    CImGui.PushStyleColor(CImGui.ImGuiCol_ChildBg, ImVec4(0.96f0, 0.97f0, 0.99f0, 1f0))
                    CImGui.BeginChild("aco_info", ImVec2(0f0, 0f0), CImGui.ImGuiChildFlags_Borders |
                                      CImGui.ImGuiChildFlags_AutoResizeY | CImGui.ImGuiChildFlags_AlwaysUseWindowPadding)
                    for l in ACO_INFO
                        texto(l)
                    end
                    CImGui.EndChild()
                    CImGui.PopStyleColor()
                end
            end
        else
            gris_ajustado("Sin carpeta de ajuste se usa el caso final por defecto y los rangos de la memoria.")
        end
    end
    CImGui.Spacing()

    tarjeta("aco_inc", "3 · Incertidumbres de los parámetros",
            sub = "Cada parámetro se muestrea uniforme entre centro·(1 − u) y centro·(1 + u). u = 0 lo deja fijo.") do
        tabla("aco_t_inc", [("Parámetro", -3), ("± relativo, u", 110), ("Rango que se muestrea", -3)]) do
            for (k, txt, _) in ACO_INC
                fila_inc!(k, txt)
            end
        end
        btn(ic(:reset) * "Restablecer incertidumbres"; w = 260) && reset_inc!()
    end
    CImGui.Spacing()

    for (nombre, campos) in ACO_GRUPOS[2:end]
        if startswith(nombre, "Extras")
            CImGui.CollapsingHeader("Extras del modelo (avanzado)") || continue
            gris_ajustado("0 = no se aplica; un valor distinto de 0 sustituye al del caso.")
        else
            seccion(nombre)
        end
        tabla_param("aco_" * string(hash(nombre) % 10000), campos, ACO_BUFS)
    end
    CImGui.Spacing()
    tarjeta("aco_sal", "Salida") do
        tabla("aco_t_sal", [("", -3), ("", -5)]; cabecera = false) do
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Carpeta del modelo (vacío = automática)")
            col!(); llenar!(); CImGui.InputText("##aco_modelo_dir", ACO_BUFS[:modelo_dir], length(ACO_BUFS[:modelo_dir]))
            for (k, txt, _) in ACO_BOOL
                fila!(); col!(); CImGui.AlignTextToFramePadding(); texto(txt)
                col!(); CImGui.Checkbox("##aco_" * string(k), ACO_BOOLS[k])
            end
            fila!(); col!(); CImGui.AlignTextToFramePadding(); texto("Prefijo de los archivos")
            col!(); llenar!(); CImGui.InputText("##aco_nombre", ACO_NOMBRE[], length(ACO_NOMBRE[]))
        end
        texto_gris(ic(:carpeta) * "Cada ejecución crea " * ruta_corta(joinpath(DIR_ACO, "MonteCarloAcoplado_<fecha>")))
    end
end

function leer_aco()
    d = Dict{String,Any}()
    for (k, txt, _) in ACO_NUM
        v = tryparse(Float64, replace(strip(buf_str(ACO_BUFS[k])), ',' => '.'))
        v === nothing && error("Valor no válido en «$txt»")
        d[string(k)] = v
    end
    for (k, txt, _) in ACO_STR
        s = strip(buf_str(ACO_BUFS[k]))
        (isempty(s) && k != :modelo_dir) && error("«$txt» está vacío")
        d[string(k)] = String(s)
    end
    for (k, _, _) in ACO_BOOL
        d[string(k)] = ACO_BOOLS[k][]
    end
    d["modo"] = ACO_MODO_OPC[ACO_MODO_SEL[]]
    d["conv"] = ACO_CONV_OPC[ACO_CONV_SEL[]]
    d["res"]  = ACO_RES_OPC[ACO_RES_SEL[]]
    d["residuo_dir"] = isempty(ACO_RESID) ? "" : joinpath(DIR_MCT, ACO_RESID[ACO_RESID_SEL[]])
    d["ajustes_dir"] = DIR_AJU

    if ACO_AJU_SEL[] > 1
        isempty(ACO_CSVS_P) &&
            error("La carpeta de ajuste no tiene un CSV de parámetros (con columnas «caso» y «sigma»)")
        isempty(ACO_CASO[]) && error("Elige un caso del optimizador")
        pcsv = ACO_CSVS_P[ACO_CSVP_SEL[]]
        rcsv = ACO_CSVR_SEL[] > 1 ? ACO_CSVS_R[ACO_CSVR_SEL[]] : ""
        d["ajuste_dir"]         = joinpath(DIR_AJU, ACO_AJU[ACO_AJU_SEL[]])
        d["ajuste_params_csv"]  = pcsv
        d["ajuste_resumen_csv"] = rcsv
        d["ajuste_csvs"]        = filter(!isempty, [rcsv, pcsv])   # parámetros al final: más decimales, gana
        d["caso"]               = ACO_CASO[]
    else
        d["ajuste_dir"] = ""; d["ajuste_params_csv"] = ""; d["ajuste_resumen_csv"] = ""
        d["ajuste_csvs"] = String[]; d["caso"] = ""
    end

    d["N"] >= 10 && d["seed"] >= 0              || error("N debe ser ≥ 10 y la semilla ≥ 0")
    d["h_mm"] >= 0                              || error("h debe ser ≥ 0")
    0 <= d["tau"] < 1                           || error("τ debe estar en [0, 1)")
    d["dloss"] >= 0 && d["Rf"] >= 0             || error("δ y Rf deben ser ≥ 0")
    all(d[string(k)] in (0.0, 1.0) for k in (:film_par, :frame)) ||
        error("«Película en paralelo» y «Marco de Biot» solo admiten 0 o 1")
    if d["tau"] > 0
        d["b_cara"] > 0 && d["t_cara"] > 0 && d["m_cara"] > 0 ||
            error("Con τ > 0 hacen falta b, t y m de la cara por áreas")
    end
    lowercase(d["formula_residuo"]) in ("eyring", "sabine", "fk") ||
        error("La fórmula del residuo debe ser eyring, sabine o fk")

    for (k, txt, _) in ACO_INC
        v = tryparse(Float64, replace(strip(buf_str(ACO_BUFS[Symbol("u_", k)])), ',' => '.'))
        (v !== nothing && 0 <= v < 1) ||
            error("Incertidumbre de «$txt»: debe ser un número en [0, 1) (0 = fijo)")
        d["u_" * string(k)] = v
    end
    d["modo"] == "mc" && !any(d["u_" * string(k)] > 0 for (k, _, _) in ACO_INC) &&
        error("Todas las incertidumbres son 0: no hay nada que muestrear")
    return d
end

function ejecutar_aco!(sc)
    d = try
        leer_aco()
    catch e
        avisar!("mc", "Revisa los datos: " * (e isa ErrorException ? e.msg : sprint(showerror, e))); return
    end
    d["modo"] in ("mc", "check", "barrido") && isempty(d["residuo_dir"]) &&
        log!("[AVISO] No hay carpeta de residuo: se usarán los valores de reserva en octavas.")
    base = nombre_archivo(buf_str(ACO_NOMBRE[]))
    isempty(base) && (base = "mc_acoplado")
    carpeta = joinpath(DIR_ACO, "MonteCarloAcoplado_" * Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS"))
    d["salida"] = carpeta
    d["nombre"] = base
    script   = joinpath(SRC, sc.file)
    proyecto = dirname(Base.active_project())
    tarea("MC acoplado: " * basename(carpeta); then = _ -> refrescar_aco!()) do
        isfile(script) || error("Falta el archivo: $script")
        mkpath(carpeta)
        ruta_p = joinpath(carpeta, base * "_params.json")
        for r in (ruta_p, ruta_aco_ultimos())
            open(r, "w") do io; JSON3.pretty(io, d); end
        end
        println("Parámetros guardados en ", ruta_p)
        cmd = Cmd(`$(Base.julia_cmd()) --threads=auto --project=$proyecto $script $ruta_p`; dir = ROOT)
        run(pipeline(cmd; stderr = stdout))
        println("Listo. Resultados en ", carpeta)
    end
end

# Página: Datos y Monte Carlo. Cada script tiene su panel, en el orden del flujo de trabajo

const MC_PASOS = [
    (paso = "1", archivo = MCT_ARCHIVO, panel = :mct,
     titulo = "Residuo del techo (aula 016)",
     desc = "Monte Carlo del residuo de absorción del techo por tercios y octavas a partir del T30 medido. " *
            "Es el objetivo «aula» del optimizador.",
     lee = "Datos/T30_posiciones_tercios.csv y el aula del catálogo", escribe = "Resultados/MonteCarloTecho/"),
    (paso = "2", archivo = ACO_ARCHIVO, panel = :aco,
     titulo = "MC del modelo acoplado",
     desc = "Propaga la incertidumbre del material y de la cara a través del mismo modelo que el optimizador " *
            "(capa exacta, cara por áreas, Paris y pérdidas del plenum), centrado en un caso ajustado.",
     lee = "Resultados/MonteCarloTecho/ y Resultados/Optimizador/ajustes/", escribe = "Resultados/MonteCarloAcoplado/"),
    (paso = "3", archivo = MRT_ARCHIVO, panel = :mrt,
     titulo = "Residuo en dos aulas + comparación",
     desc = "Residuo del techo en las aulas 016 y 013 y su compatibilidad con el modelo del paso 2.",
     lee = "Datos/ (CSV del modelo) y dos aulas del catálogo", escribe = "Resultados/MonteCarloResiduoTecho/"),
    (paso = "+", archivo = TES_ARCHIVO, panel = :tes,
     titulo = "Techo: Eyring frente a Sabine",
     desc = "Absorción del techo despejada con Eyring y con Sabine a partir del T30, para ver cuánto difieren.",
     lee = "El aula del catálogo", escribe = "Resultados/TechoEyringSabine/"),
    (paso = "+", archivo = "aire_espectro.jl", panel = :aire,
     titulo = "Absorción del aire",
     desc = "Absorción del aire (ISO 9613-1) por banda y comparación del área de absorción total con la de los materiales.",
     lee = "—", escribe = "Resultados/AbsorcionAire/"),
    (paso = "+", archivo = MCA_ARCHIVO, panel = :mca,
     titulo = "Aire: Monte Carlo y sensibilidad",
     desc = "Incertidumbre de la absorción del aire con T, P y hr aleatorias; índices de Sobol y correlación de Spearman.",
     lee = "—", escribe = "Resultados/MonteCarloAire/"),
]

const MC_SEL = Ref(1)
init_mc!() = (MC_SEL[] = clamp(MC_SEL[], 1, length(MC_PASOS)))

script_de(p) = (file = joinpath("scripts", p.archivo), nombre = p.titulo)

function panel_de!(p)
    p.panel === :mct  ? panel_mct()  : p.panel === :aco ? panel_aco() :
    p.panel === :mrt  ? panel_mrt()  : p.panel === :tes ? panel_tes() :
    p.panel === :aire ? panel_aire() : panel_mca()
end

function ejecutar_paso!(p)
    sc = script_de(p)
    isfile(joinpath(SRC, sc.file)) || return avisar!("mc", "No se encuentra el script $(sc.file).")
    quitar_aviso!("mc")
    p.panel === :mct  ? ejecutar_mct!(sc)  : p.panel === :aco ? ejecutar_aco!(sc) :
    p.panel === :mrt  ? ejecutar_mrt!(sc)  : p.panel === :tes ? ejecutar_tes!(sc) :
    p.panel === :aire ? ejecutar_aire!(sc) : ejecutar_mca!(sc)
end

function lista_pasos!()
    CImGui.PushStyleVar(CImGui.ImGuiStyleVar_SelectableTextAlign, ImVec2(0f0, 0.5f0))
    sep = false
    for (i, p) in enumerate(MC_PASOS)
        if p.paso == "+" && !sep
            CImGui.Spacing(); texto_gris("Complementarios"); sep = true
        elseif i == 1
            texto_gris("Flujo principal")
        end
        CImGui.PushID(i)
        sel = MC_SEL[] == i
        y0 = CImGui.GetCursorPosY()
        CImGui.Selectable("##paso", sel, 0, ImVec2(0f0, 50f0)) && (MC_SEL[] = i)
        pista(p.archivo)
        CImGui.SetCursorPosY(y0 + 7f0)
        CImGui.SetCursorPosX(CImGui.GetCursorPosX() + 6f0)
        p.paso == "+" ? insignia(" + ", GRIS) : insignia(" " * p.paso * " ", AZUL)
        CImGui.SameLine()
        CImGui.BeginGroup()
        texto_negrita(p.titulo; col = sel ? AZUL : TEXTO_COL)
        texto_gris(p.archivo)
        CImGui.EndGroup()
        CImGui.SetCursorPosY(y0 + 54f0)
        CImGui.Dummy(ImVec2(0f0, 0f0))      # ImGui exige un elemento tras mover el cursor
        CImGui.PopID()
    end
    CImGui.PopStyleVar()
end

function pagina_mc()
    cabecera_pagina("Datos y Monte Carlo",
        "Prepara las entradas del ajuste. Sigue los pasos 1 → 2 → 3 y después ve al Optimizador. " *
        "Cada ejecución guarda sus parámetros en un JSON junto a los resultados, así que puedes repetirla luego.")
    MC_SEL[] = clamp(MC_SEL[], 1, length(MC_PASOS))
    p = MC_PASOS[MC_SEL[]]

    CImGui.BeginChild("mc_lista", ImVec2(290f0, 0f0))
    tarjeta("mc_pasos") do
        lista_pasos!()
    end
    CImGui.EndChild()
    CImGui.SameLine(0f0, 16f0)

    CImGui.BeginChild("mc_panel", ImVec2(0f0, 0f0))
    tarjeta("mc_cab") do
        p.paso == "+" ? insignia("COMPLEMENTARIO", GRIS) : insignia("PASO " * p.paso, AZUL)
        CImGui.SameLine(); texto_grande(p.titulo, 21f0)
        gris_ajustado(p.desc)
        CImGui.Spacing()
        insignia("LEE", AZUL); CImGui.SameLine(); texto_gris(p.lee)
        CImGui.SameLine(0f0, 24f0)
        insignia("ESCRIBE", VERDE); CImGui.SameLine(); texto_gris(p.escribe)
        CImGui.Spacing()
        btn_accion(ic(:play) * "Ejecutar " * p.archivo; w = 360, h = 38) && seguro(() -> ejecutar_paso!(p))
        pista("Valida los datos, guarda el JSON de parámetros y lanza el script en un proceso aparte.")
        mostrar_aviso("mc")
    end
    CImGui.Spacing()
    panel_de!(p)
    CImGui.Spacing()
    btn_accion(ic(:play) * "Ejecutar " * p.archivo; w = 360, h = 38) && seguro(() -> ejecutar_paso!(p))
    mostrar_aviso("mc")
    CImGui.EndChild()
end
