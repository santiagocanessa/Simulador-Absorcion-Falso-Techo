# catalogo_materiales.jl: catálogos de materiales, aulas y fichas (Datos/materiales/*.json), sin GUI.
# Lo usan la página "Materiales y fichas" y los paneles de Monte Carlo para preparar el "aula" de los scripts.
# materiales.json: nombre, alpha (6 octavas 125-4k, null = sin dato), scattering, fuente, notas.
# aulas.json: nombre, V, dimensiones, condiciones, T30 por tercios y superficies (nombre, material, S, S_x, grupo_fk, techo).
# fichas.json: producto, fabricante, alpha (6 octavas), fuente.

const DIR_MATERIALES = joinpath(ROOT, "Datos", "materiales")
const OCT_CATALOGO   = [125, 250, 500, 1000, 2000, 4000]
const RUTA_CAT = Dict(:materiales => joinpath(DIR_MATERIALES, "materiales.json"),
                      :aulas      => joinpath(DIR_MATERIALES, "aulas.json"),
                      :fichas     => joinpath(DIR_MATERIALES, "fichas.json"))

# JSON3 a Dict/Vector normales (editables)
a_julia(x::JSON3.Object) = Dict{String,Any}(String(k) => a_julia(v) for (k, v) in x)
a_julia(x::JSON3.Array)  = Any[a_julia(v) for v in x]
a_julia(x::AbstractString) = String(x)
a_julia(x) = x

existe_catalogo(tipo) = isfile(RUTA_CAT[tipo])
leer_catalogo(tipo) = existe_catalogo(tipo) ? a_julia(JSON3.read(read(RUTA_CAT[tipo], String))) : Any[]

function guardar_catalogo(tipo, lista)
    mkpath(DIR_MATERIALES)
    ruta = RUTA_CAT[tipo]
    tmp = ruta * ".tmp"
    open(io -> JSON3.pretty(io, lista), tmp, "w")
    mv(tmp, ruta; force = true)
    return ruta
end

# Identificador de una superficie a partir de su nombre ("Paredes X" -> "paredes_x").
# Nombra las columnas de salida y los factores k_<id> del MC.
function id_superficie(nombre)
    s = lowercase(strip(String(nombre)))
    for (a, b) in ("á" => "a", "é" => "e", "í" => "i", "ó" => "o", "ú" => "u", "ü" => "u", "ñ" => "n")
        s = replace(s, a => b)
    end
    s = strip(replace(s, r"[^a-z0-9]+" => "_"), '_')
    return isempty(s) ? "superficie" : String(s)
end

valor_alpha(x) = x === nothing ? nothing : (x isa Real ? (isfinite(x) ? Float64(x) : nothing) : nothing)

buscar(lista, clave, nombre) = findfirst(d -> get(d, clave, "") == nombre, lista)

# Prepara un aula para un script copiando el alfa de cada superficie del catálogo,
# para que la ejecución sea reproducible aunque el catálogo cambie después.
function aula_para_script(aula, materiales; bandas = OCT_CATALOGO)
    nom = get(aula, "nombre", "?")
    V = aula["V"]
    (V isa Real && V > 0) || error("El aula «$nom» no tiene un volumen válido")
    sups = aula["superficies"]
    isempty(sups) && error("El aula «$nom» no tiene superficies")
    count(s -> get(s, "techo", false) === true, sups) == 1 ||
        error("El aula «$nom» debe tener exactamente una superficie marcada como techo")
    out = Any[]
    ids = String[]
    for s in sups
        nombre = String(s["nombre"])
        id = id_superficie(nombre)
        id in ids && error("El aula «$nom» tiene dos superficies con el mismo nombre («$nombre»)")
        push!(ids, id)
        S = s["S"]
        (S isa Real && S > 0) || error("«$nombre» (aula «$nom»): la superficie debe ser > 0 m²")
        d = Dict{String,Any}("id" => id, "nombre" => nombre, "S" => Float64(S),
                             "grupo_fk" => get(s, "grupo_fk", "horizontal"))
        sx = get(s, "S_x", nothing)
        if sx isa Real
            0 <= sx <= S || error("«$nombre» (aula «$nom»): la parte en el plano X debe estar entre 0 y S")
            d["S_x"] = Float64(sx)
        end
        if get(s, "techo", false) === true
            d["techo"] = true
        else
            mat = String(get(s, "material", ""))
            isempty(mat) && error("«$nombre» (aula «$nom») no tiene material asignado")
            i = buscar(materiales, "nombre", mat)
            i === nothing && error("«$nombre» (aula «$nom»): el material «$mat» no está en el catálogo")
            alpha = Any[valor_alpha(x) for x in materiales[i]["alpha"]]
            for f in bandas
                j = findfirst(==(f), OCT_CATALOGO)
                j === nothing && error("Los materiales solo tienen α por octavas (125…4000 Hz); $f Hz no es una de ellas")
                alpha[j] === nothing && error("El material «$mat» no tiene α en $f Hz (lo usa «$nombre», aula «$nom»)")
                0 <= alpha[j] <= 1 || error("El material «$mat» tiene α fuera de [0, 1] en $f Hz")
            end
            d["material"] = mat
            d["alpha"] = alpha
        end
        push!(out, d)
    end
    return Dict{String,Any}("nombre" => nom, "V" => Float64(V), "bandas_alpha" => OCT_CATALOGO,
                            "superficies" => out)
end

# Área de absorción A = S alfa de cada superficie por octava (tablas de la GUI)
function areas_absorcion(aula, materiales)
    filas = Tuple{String,Vector{Union{Nothing,Float64}}}[]
    for s in aula["superficies"]
        get(s, "techo", false) === true && continue
        i = buscar(materiales, "nombre", get(s, "material", ""))
        S = get(s, "S", 0.0)
        a = i === nothing ? fill(nothing, 6) : [valor_alpha(x) for x in materiales[i]["alpha"]]
        push!(filas, (String(s["nombre"]), [x === nothing || !(S isa Real) ? nothing : S * x for x in a]))
    end
    return filas
end

# Fichas en el formato del optimizador: producto => 6 valores
function fichas_objetivo(fichas, productos)
    out = Dict{String,Any}()
    for p in productos
        i = buscar(fichas, "producto", p)
        i === nothing && error("La ficha «$p» no está en el catálogo")
        a = [valor_alpha(x) for x in fichas[i]["alpha"]]
        any(isnothing, a) && error("La ficha «$p» no tiene los 6 valores de α (125…4000 Hz)")
        out[p] = Float64.(a)
    end
    return out
end
# Catálogo inicial con los datos del TFG (se crea si no hay JSON en Datos/materiales/).
# Ojo: el residuo, el ajuste y la validación de la 013 usaron otro alfa para el suelo, la
# puerta (1 kHz) y las ventanas. Se guardan como materiales "(cálculo del residuo)" y son
# los que usan las aulas, para reproducir los números del TFG.
function catalogo_inicial()
    mat(n, a, s, f; notas = "") = Dict{String,Any}("nombre" => n, "alpha" => Any[a...],
                                                   "scattering" => s, "fuente" => f, "notas" => notas)
    tabla = "TFG, tabla de absorción por octavas y scattering (Recuero; ventanas: Cox)"
    calc  = "Valores con los que se calcularon el residuo, el ajuste y la validación en la 013 " *
            "(mc_residuo_016.jl, validacion_013_techo.jl)"
    difiere = "No coincide con la tabla del TFG; es el valor que reproduce sus resultados."
    materiales = Any[
        mat("Paredes (ladrillo revocado)",         [0.02, 0.02, 0.03, 0.04, 0.05, 0.05], 0.35, tabla),
        mat("Suelo (cerámico/mármol)",             [0.01, 0.01, 0.01, 0.02, 0.02, 0.01], 0.15, tabla),
        mat("Tarima (madera 0,3 cm, cámara 5 cm)", [0.25, 0.34, 0.18, 0.10, 0.10, 0.06], 0.15, tabla),
        mat("Puertas (madera + 20 % vidrio)",      [0.136, 0.136, 0.109, 0.086, 0.052, 0.044], 0.25, tabla;
            notas = "Promedio ponderado madera/vidrio con un 20 % de vidrio."),
        mat("Ventanas (4 mm)",                     [0.35, 0.22, 0.10, 0.12, 0.07, 0.04], 0.15, tabla),
        mat("Sillas con mesas",                    [0.08, 0.12, 0.15, 0.17, 0.18, 0.20], 0.50, tabla),
        mat("Perfiles",                            [0.01, 0.02, 0.02, 0.02, 0.02, 0.02], nothing, tabla;
            notas = "Perfiles de aluminio en T de 24 mm (Johnston)."),
        mat("Luminarias",                          [0.05, 0.05, 0.05, 0.05, 0.001, 0.001], 0.35, tabla;
            notas = "Referencia de vidrio liso."),
        mat("Techo (caso final)",                  [0.391, 0.344, 0.482, 0.443, 0.322, 0.243], 0.15, tabla;
            notas = "Absorción del caso final del ajuste, usada en RAVEN y CadnaR. En el residuo el techo es la incógnita."),
        mat("Suelo (cálculo del residuo)",         [0.01, 0.01, 0.01, 0.01, 0.01, 0.01], 0.15, calc; notas = difiere),
        mat("Puertas (cálculo del residuo)",       [0.136, 0.136, 0.109, 0.09, 0.052, 0.044], 0.25, calc; notas = difiere),
        mat("Ventanas (cálculo del residuo)",      [0.3, 0.2, 0.1, 0.07, 0.05, 0.02], 0.15, calc; notas = difiere),
    ]
    sup(n, m, S, g; techo = false, S_x = nothing) =
        Dict{String,Any}("nombre" => n, "material" => m, "S" => S, "S_x" => S_x,
                         "grupo_fk" => g, "techo" => techo)
    # Mismo orden de superficies que el código del TFG (orden de sumas, factores k_i y columnas)
    superficies(St, Ssu, Spa, Sve, Spu, Ssi, Sta, Spe, Slu) = Any[
        sup("Suelo", "Suelo (cálculo del residuo)", Ssu, "horizontal"),
        sup("Techo", "", St, "horizontal"; techo = true),
        sup("Paredes", "Paredes (ladrillo revocado)", Spa, "pared"; S_x = 94.5),
        sup("Ventanas", "Ventanas (cálculo del residuo)", Sve, "pared"),
        sup("Puerta", "Puertas (cálculo del residuo)", Spu, "pared"),
        sup("Sillas", "Sillas con mesas", Ssi, "horizontal"),
        sup("Tarima", "Tarima (madera 0,3 cm, cámara 5 cm)", Sta, "horizontal"),
        sup("Perfiles", "Perfiles", Spe, "horizontal"),
        sup("Luminaria", "Luminarias", Slu, "horizontal")]
    aulas = Any[
        Dict{String,Any}("nombre" => "Aula 016", "V" => 354.375, "dimensiones" => "7,5 × 10,5 × 4,5 m",
            "descripcion" => "Aula de referencia del TFG (residuo, ajuste y caso final)",
            "T_C" => 21.5, "HR" => 50.0, "P" => 93700.0,
            "T30_tercios" => Any[1.43, 1.50, 1.66, 1.50, 1.31, 1.18, 1.10, 0.97, 0.98,
                                 1.07, 1.18, 1.21, 1.24, 1.26, 1.20, 1.16, 1.13, 1.11],
            "superficies" => superficies(64.86, 15.95, 164.37, 13.5, 4.98, 48.6, 20.7, 6.45, 8.64)),
        Dict{String,Any}("nombre" => "Aula 013", "V" => 724.5, "dimensiones" => "15 × 10,5 × 4,5 m",
            "descripcion" => "Aula de validación del TFG (V con la geometría real; techo bruto 157,5 m² " *
                             "= 131,87 de placas + 11,23 de perfiles + 14,4 de luminarias)",
            "T_C" => 20.5, "HR" => 40.0, "P" => 93700.0,
            "T30_tercios" => Any[1.49, 1.44, 1.71, 1.67, 1.45, 1.29, 1.16, 0.99, 1.06,
                                 1.25, 1.27, 1.49, 1.58, 1.56, 1.49, 1.36, 1.24, 1.15],
            "superficies" => superficies(131.87, 61.0, 214.39, 10.35, 6.72, 76.3, 24.66, 11.23, 14.4)),
    ]
    ficha(p, fab, a, nota) = Dict{String,Any}("producto" => p, "fabricante" => fab, "alpha" => Any[a...],
        "fuente" => "Ficha técnica del fabricante (ISO 354), TFG cap. Ajuste. " * nota)
    fichas = Any[
        ficha("Tatra", "Armstrong", [0.40, 0.35, 0.50, 0.70, 0.70, 0.75],
              "Ficha usada en el caso final (montaje E-600, ±7 %)."),
        ficha("Thermatex", "AMF Thermatex (modelo feinFresko)", [0.45, 0.40, 0.50, 0.70, 0.80, 0.75],
              "Solo en las dos primeras etapas del ajuste (media con Tatra, envolvente ±20 %).")]
    return (materiales = materiales, aulas = aulas, fichas = fichas)
end
