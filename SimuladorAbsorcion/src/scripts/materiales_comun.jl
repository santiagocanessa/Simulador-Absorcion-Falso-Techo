# materiales_comun.jl: lee las superficies de un aula para los scripts del residuo.
# Formato: "aula": {"nombre", "V", "bandas_alpha", "superficies": [{"id", "nombre", "material", "S",
# "grupo_fk", "alpha", "techo", "S_x"}]}. La superficie con techo = true es la incógnita.
# El orden de la lista es el de las sumas, los factores del MC y las columnas de salida.
# También acepta el formato antiguo de claves fijas (S_suelo, alpha_ladrillo...).

struct Superficie
    id::String
    nombre::String
    material::String
    S::Float64
    S_x::Float64            # NaN si no se reparte entre los planos X e Y
    grupo_fk::Symbol        # :pared o :horizontal
    techo::Bool
    fb::Vector{Float64}     # bandas en las que está definido alpha
    alpha::Vector{Float64}  # NaN = sin dato
end

const BANDAS_MATERIAL = [125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0]

_num(x) = x === nothing ? NaN : Float64(x)

function leer_aula(a)
    fb = haskey(a, :bandas_alpha) ? Float64.(collect(a[:bandas_alpha])) : BANDAS_MATERIAL
    sups = Superficie[]
    for s in a[:superficies]
        techo = get(s, :techo, false) === true
        alpha = techo || !haskey(s, :alpha) ? fill(NaN, length(fb)) : _num.(collect(s[:alpha]))
        length(alpha) == length(fb) ||
            error("La superficie «$(s[:nombre])» tiene $(length(alpha)) valores de α y hay $(length(fb)) bandas")
        push!(sups, Superficie(String(s[:id]), String(s[:nombre]), String(get(s, :material, "")),
                               Float64(s[:S]), _num(get(s, :S_x, nothing)),
                               Symbol(get(s, :grupo_fk, "horizontal")), techo, fb, alpha))
    end
    count(s -> s.techo, sups) == 1 || error("El aula «$(get(a, :nombre, "?"))» debe tener exactamente una superficie marcada como techo")
    ids = [s.id for s in sups]
    length(unique(ids)) == length(ids) || error("Hay superficies repetidas en el aula: $(join(ids, ", "))")
    for s in sups
        s.S > 0 || error("La superficie «$(s.nombre)» debe tener S > 0")
        isnan(s.S_x) || 0 <= s.S_x <= s.S || error("«$(s.nombre)»: S_x debe estar entre 0 y S")
    end
    return (nombre = String(get(a, :nombre, "aula")), V = Float64(a[:V]), sups = sups)
end

# alpha de una superficie en las bandas pedidas (dentro de sus bandas)
function alpha_en(s::Superficie, bandas)
    map(bandas) do f
        i = findfirst(x -> isapprox(x, f; rtol = 1e-6), s.fb)
        i === nothing && error("El material «$(s.material)» ($(s.nombre)) no tiene α en $(f) Hz")
        v = s.alpha[i]
        isnan(v) && error("El material «$(s.material)» ($(s.nombre)) no tiene dato de α en $(f) Hz")
        v
    end
end

techo_de(aula)     = only(filter(s -> s.techo, aula.sups))
no_techo(aula)     = filter(s -> !s.techo, aula.sups)
suma_izq(itr)      = foldl(+, itr; init = 0.0)       # siempre de izquierda a derecha, para que las sumas den lo mismo que antes

# Formato antiguo de mc_residuo_016.jl y techo_eyring_sabine.jl (8 materiales fijos)
function aula_antigua_016(D, fb; V = Float64(D[:V]))
    f(k) = Float64(D[k]); v(k) = Float64.(collect(D[k]))
    sx = haskey(D, :S_paredes_X) ? f(:S_paredes_X) : 94.5
    sup(id, nom, mat, S, g, a; S_x = NaN) =
        Superficie(id, nom, mat, S, S_x, g, false, fb, a)
    sups = [
        sup("suelo",     "Suelo",      "suelo_cer",  f(:S_suelo),     :horizontal, v(:alpha_suelo_cer)),
        Superficie("techo", "Techo", "", f(:S_techo), NaN, :horizontal, true, fb, fill(NaN, length(fb))),
        sup("paredes",   "Paredes",    "ladrillo",   f(:S_paredes),   :pared,      v(:alpha_ladrillo); S_x = sx),
        sup("ventanas",  "Ventanas",   "ventanas",   f(:S_ventanas),  :pared,      v(:alpha_ventanas)),
        sup("puerta",    "Puerta",     "puerta",     f(:S_puerta),    :pared,      v(:alpha_puerta)),
        sup("sillas",    "Sillas",     "sillas",     f(:S_sillas),    :horizontal, v(:alpha_sillas)),
        sup("tarima",    "Tarima",     "tarima_mad", f(:S_tarima),    :horizontal, v(:alpha_tarima_mad)),
        sup("perfiles",  "Perfiles",   "perfiles",   f(:S_perfiles),  :horizontal, v(:alpha_perfiles)),
        sup("luminaria", "Luminarias", "luminaria",  f(:S_luminaria), :horizontal, v(:alpha_luminaria)),
    ]
    return (nombre = "aula (formato antiguo)", V = V, sups = sups)
end

# Formato antiguo de mc_residuo_dos_aulas.jl (superficies con sufijo _016/_013)
function aula_antigua_dos(D, a, fb)
    f(k) = Float64(D[k])
    mats = (:paredes, :suelo, :ventanas, :puerta, :sillas, :tarima)
    sups = [Superficie(string(m), uppercasefirst(string(m)), string(m), f(Symbol("S_", m, "_", a)),
                       NaN, :horizontal, false, fb, Float64.(collect(D[Symbol("alpha_", m)])))
            for m in mats]
    push!(sups, Superficie("techo", "Techo", "", f(Symbol("S_techo_", a)), NaN, :horizontal, true,
                           fb, fill(NaN, length(fb))))
    return (nombre = "aula $a (formato antiguo)", V = f(Symbol("V_", a)), sups = sups)
end
