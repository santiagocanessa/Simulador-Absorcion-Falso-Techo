# aire_espectro.jl: absorción del aire (ISO 9613-1) en espectro continuo y por bandas, frente a la A total medida.
# Lee: el JSON de parámetros de la GUI (o los valores por defecto). Escribe: Resultados/AbsorcionAire/<carpeta>/

ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")   # sin ventana: solo se guardan archivos
using Plots, JSON3, Dates

const PARAMS_DEF = Dict{Symbol,Any}(
    :T   => 294.65,     # Temperatura del aula [K] (21.5 ºC)
    :T0  => 293.15,     # Temperatura de referencia [K]
    :p0  => 101325.0,   # Presión de referencia [Pa]
    :P   => 93700.0,    # Presión atmosférica media en Valladolid [Pa]
    :hr  => 50.0,       # Humedad relativa [%]
    :T01 => 273.16,     # Punto triple del agua [K]
    :V   => 354.375,    # Volumen del aula 016 [m^3]
    :f_min  => 125.0, :f_paso => 10.0, :f_max => 10000.0,
    :freqs_banda => [125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0],
    :T30_medido  => [1.5, 1.31, 0.97, 1.18, 1.26, 1.13],
    :salida => normpath(joinpath(@__DIR__, "..", "..", "Resultados")),
    :nombre => "aire_espectro",
)

function leer_params(args)
    p = copy(PARAMS_DEF)
    if !isempty(args) && isfile(args[1])
        d = JSON3.read(read(args[1], String))
        for (k, v) in pairs(d)
            p[Symbol(k)] = v isa JSON3.Array     ? Float64.(collect(v)) :
                           v isa Real            ? Float64(v) :
                           v isa AbstractString  ? String(v) : v
        end
    end
    return p
end

# Presión de vapor de saturación
Psat(T, p0, T01) = p0 * 10.0^(-6.8346 * (T01 / T)^1.261 + 4.6151)

# Frecuencias de relajación del oxígeno y del nitrógeno
FRO(h, P, p0) = (P / p0) * (24.0 + 4.04e4 * h * (0.02 + h) / (0.391 + h))
FRN(h, P, T, p0, T0) = (P / p0) * (T / T0)^(-0.5) *
                       (9.0 + 280.0 * h * exp(-4.17 * ((T / T0)^(-1/3) - 1.0)))

# ISO 9613-1 (dB/m)
function absorcion_aire(f, frO, frN, T, P, p0, T0)
    termo_clasico = 1.84e-11 * (P/p0)^(-1) * (T/T0)^0.5
    termo_relax   = (T/T0)^(-5/2) * (0.01275 * exp(-2239.1/T) / (frO + f^2/frO) +
                                     0.1068  * exp(-3352.0/T) / (frN + f^2/frN))
    return 8.686 * f^2 * (termo_clasico + termo_relax)
end

etiq(f) = isinteger(f) ? string(Int(f)) : string(f)

function main(args = ARGS)
    p = leer_params(args)
    T, T0, p0, P, hr, T01, V = (p[k] for k in (:T, :T0, :p0, :P, :hr, :T01, :V))
    freqs_banda = Float64.(p[:freqs_banda])
    T30_medido  = Float64.(p[:T30_medido])
    length(freqs_banda) == length(T30_medido) ||
        error("Bandas y T30 deben tener la misma longitud")

    salida = String(p[:salida]); mkpath(salida)
    base   = joinpath(salida, String(p[:nombre]))

    psat = Psat(T, p0, T01)
    println("Presión de vapor de saturación: ", psat, " Pa")
    h = hr * (psat / p0) / (P / p0)
    println("Concentración molar h: ", h)
    frO = FRO(h, P, p0)
    frN = FRN(h, P, T, p0, T0)
    println("Frecuencia de relajación del nitrógeno: ", frN)
    println("Frecuencia de relajación del oxígeno: ", frO)

    # Espectro continuo
    freqs = p[:f_min]:p[:f_paso]:p[:f_max]
    alpha = [absorcion_aire(f, frO, frN, T, P, p0, T0) for f in freqs]

    p1 = plot(freqs, alpha, label = "Absorción por aire", lw = 2.5,
        xlabel = "Frecuencia (Hz)", ylabel = "Coeficiente de absorción del aire, α (dB/m)",
        title = "Absorción atmosférica ISO 9613-1", xaxis = :log10,
        xlims = (100, 10500), grid = true)
    savefig(p1, base * "_espectro_absorcion_aire.png")
    savefig(p1, base * "_espectro_absorcion_aire.pdf")

    # Por bandas
    A_total_medido = [0.161 * V / t for t in T30_medido]
    alpha_banda    = [absorcion_aire(f, frO, frN, T, P, p0, T0) for f in freqs_banda]
    m_banda        = alpha_banda ./ 4.343
    termino_aire   = [4 * m * V for m in m_banda]
    A_materiales   = A_total_medido .- termino_aire

    println("\nBanda (Hz) | A_total (medida) | Término aire (4mV) | A_materiales")
    for i in eachindex(freqs_banda)
        println(etiq(freqs_banda[i]), " | ", round(A_total_medido[i], digits = 2), " | ",
                round(termino_aire[i], digits = 2), " | ", round(A_materiales[i], digits = 2))
    end

    p3 = plot(freqs_banda, [A_total_medido A_materiales],
        label = ["A total (Sabine directo de T30)" "A materiales (aire restado)"],
        lw = 2.5, marker = :circle, xlabel = "Frecuencia (Hz)",
        ylabel = "Absorción (sabins, m²)", title = "A total vs A materiales (aire restado)",
        xaxis = :log10, xticks = (freqs_banda, etiq.(freqs_banda)),
        xlims = (100, 8500), grid = true)
    savefig(p3, base * "_A_total_vs_A_materiales.pdf")
    savefig(p3, base * "_A_total_vs_A_materiales.png")

    # Resultados en CSV
    open(base * "_resumen.csv", "w") do io
        println(io, "magnitud,valor,unidad")
        println(io, "fecha,", Dates.now(), ",")
        println(io, "psat,", psat, ",Pa")
        println(io, "h,", h, ",%")
        println(io, "frO,", frO, ",Hz")
        println(io, "frN,", frN, ",Hz")
    end

    open(base * "_bandas.csv", "w") do io
        println(io, "f_Hz,alpha_dB_m,A_total_m2,termino_aire_m2,A_materiales_m2")
        for i in eachindex(freqs_banda)
            println(io, join((freqs_banda[i], alpha_banda[i], A_total_medido[i],
                              termino_aire[i], A_materiales[i]), ","))
        end
    end

    open(base * "_espectro.csv", "w") do io
        println(io, "f_Hz,alpha_dB_m")
        for (f, a) in zip(freqs, alpha)
            println(io, f, ",", a)
        end
    end
    println("Guardado en: ", salida)
end

const ESTE_ARCHIVO = @__FILE__()
if !isempty(PROGRAM_FILE) && normpath(abspath(PROGRAM_FILE)) == normpath(ESTE_ARCHIVO)
    main()
end
