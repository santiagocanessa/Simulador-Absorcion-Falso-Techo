# techo_eyring_sabine.jl: alfa del techo del aula 016 a partir del T30 medido, por Eyring y por Sabine.
# Lee: el JSON de parámetros que escribe la GUI. Escribe: Resultados/TechoEyringSabine/<carpeta>/

ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")   # sin ventana: solo se guardan archivos
using JSON3, Plots

isempty(ARGS) && error("Uso: julia techo_eyring_sabine.jl <ruta_params.json>")
const D = JSON3.read(read(ARGS[1], String))

num(k) = Float64(D[k])
vec(k) = Float64.(collect(D[k]))

# Parámetros
T, T0, p0, P, hr, T01 = num(:T), num(:T0), num(:p0), num(:P), num(:hr), num(:T01)

freqs_banda = vec(:freqs_banda)
T30_medido  = vec(:T30_medido)
nb = length(freqs_banda)

# Superficies del aula: lista "aula" o las 8 claves fijas del formato antiguo
include(joinpath(@__DIR__, "materiales_comun.jl"))
const AULA = haskey(D, :aula) ? leer_aula(D[:aula]) : aula_antigua_016(D, freqs_banda; V = num(:V))
V = AULA.V
SUP = no_techo(AULA)                                   # todas menos el techo, en orden
S_techo = techo_de(AULA).S
alpha_sup = [alpha_en(s, freqs_banda) for s in SUP]   # alfa de cada superficie en las bandas

hacer_figuras = get(D, :figuras, true) === true
salida = String(D[:salida])
nombre = String(D[:nombre])
mkpath(salida)

# Absorción del aire (ISO 9613-1)
function Psat(T)
    C = -6.8346 * (T01 / T)^1.261 + 4.6151
    return p0 * 10.0^C
end

psat = Psat(T)
h = hr * (psat / p0) / (P / p0)   # concentración molar de vapor de agua (%)

FRO(h, P)    = (P / p0) * (24.0 + 4.04e4 * h * (0.02 + h) / (0.391 + h))
FRN(h, P, T) = (P / p0) * (T / T0)^(-0.5) *
               (9.0 + 280.0 * h * exp(-4.17 * ((T / T0)^(-1/3) - 1.0)))

frO = FRO(h, P)
frN = FRN(h, P, T)

function absorcion_aire(f, frO, frN, T, P)   # dB/m
    termo_clasico = 1.84e-11 * (P / p0)^(-1) * (T / T0)^0.5
    termo_relax   = (T / T0)^(-5/2) * (
        0.01275 * exp(-2239.1 / T) / (frO + f^2 / frO) +
        0.1068  * exp(-3352.0 / T) / (frN + f^2 / frN))
    return 8.686 * f^2 * (termo_clasico + termo_relax)
end

S_total = suma_izq(s.S for s in AULA.sups)

alpha_aire_banda = [absorcion_aire(f, frO, frN, T, P) for f in freqs_banda]  # dB/m
m_banda          = alpha_aire_banda ./ 4.343                                 # 1/m
termino_aire     = 4 .* m_banda .* V                                         # m^2

# Absorción de los materiales conocidos (sin el techo)
A_sup = [s.S .* a for (s, a) in zip(SUP, alpha_sup)]    # una por superficie
A_otros_materiales = A_sup[1]
for j in 2:length(A_sup)
    global A_otros_materiales = A_otros_materiales .+ A_sup[j]
end

# Eyring: T = 0.161 V / (-S ln(1 - alfa media) + 4mV)
X_eyring        = 0.161 * V ./ T30_medido .- termino_aire        # = -S ln(1 - alfa media)
alpha_medio     = 1 .- exp.(-X_eyring ./ S_total)
A_total_eyr     = S_total .* alpha_medio
A_techo_eyr     = A_total_eyr .- A_otros_materiales
alpha_techo_eyr = A_techo_eyr ./ S_techo

# Sabine: T = 0.161 V / (A + 4mV)
A_total_sab     = 0.161 * V ./ T30_medido .- termino_aire
A_techo_sab     = A_total_sab .- A_otros_materiales
alpha_techo_sab = A_techo_sab ./ S_techo

# Consola
println("Banda | ᾱ medio | A_total(Eyring) | Aire 4mV | Otros mat. | A_techo(Eyr) | α_techo(Eyr) | α_techo(Sab)")
for i in 1:nb
    println(freqs_banda[i], " | ",
            round(alpha_medio[i], digits=3), " | ",
            round(A_total_eyr[i], digits=2), " | ",
            round(termino_aire[i], digits=2), " | ",
            round(A_otros_materiales[i], digits=2), " | ",
            round(A_techo_eyr[i], digits=2), " | ",
            round(alpha_techo_eyr[i], digits=3), " | ",
            round(alpha_techo_sab[i], digits=3))
end

# CSV
function escribir_csv(ruta, cabecera, columnas)
    open(ruta, "w") do io
        println(io, join(cabecera, ","))
        for i in eachindex(columnas[1])
            println(io, join((string(c[i]) for c in columnas), ","))
        end
    end
    println("Escrito: ", ruta)
end

escribir_csv(joinpath(salida, nombre * "_resultados.csv"),
    ["f_Hz", "T30_s", "alpha_aire_dB_m", "m_1_m", "termino_aire_4mV_m2",
     "alpha_medio_Eyring", "A_total_Eyring_m2", "A_otros_materiales_m2",
     "A_techo_Eyring_m2", "alpha_techo_Eyring",
     "A_total_Sabine_m2", "A_techo_Sabine_m2", "alpha_techo_Sabine"],
    [freqs_banda, T30_medido, alpha_aire_banda, m_banda, termino_aire,
     alpha_medio, A_total_eyr, A_otros_materiales,
     A_techo_eyr, alpha_techo_eyr,
     A_total_sab, A_techo_sab, alpha_techo_sab])

escribir_csv(joinpath(salida, nombre * "_absorcion_por_material.csv"),
    vcat(["f_Hz"], ["A_" * s.id * "_m2" for s in SUP],
         ["A_techo_Eyring_m2", "A_techo_Sabine_m2", "A_aire_4mV_m2"]),
    vcat([freqs_banda], A_sup, [A_techo_eyr, A_techo_sab, termino_aire]))

open(joinpath(salida, nombre * "_resumen.txt"), "w") do io
    println(io, "S_total = ", S_total, " m²   V = ", V, " m³")
    println(io, "T = ", T, " K   P = ", P, " Pa   hr = ", hr, " %")
    println(io, "psat = ", psat, " Pa   h = ", h, " %   frO = ", frO, " Hz   frN = ", frN, " Hz")
end

# Figuras
if hacer_figuras
    p = plot(freqs_banda, alpha_techo_eyr,
        label  = "α techo (Eyring, aire incluido)",
        lw = 2.5, marker = :circle,
        xlabel = "Frecuencia (Hz)", ylabel = "Coeficiente de absorción, α",
        title  = "Techo: residuo de T30",
        xaxis  = :log10,
        xticks = (freqs_banda, string.(round.(Int, freqs_banda))),
        xlims  = (0.8 * minimum(freqs_banda), 2.1 * maximum(freqs_banda)),
        ylims  = (0, 1.05), grid = true, legend = :topright)
    plot!(p, freqs_banda, alpha_techo_sab,
        label = "α techo (Sabine, aire incluido)", lw = 2.5, ls = :dash, marker = :square)
    savefig(p, joinpath(salida, nombre * "_Eyring_vs_Sabine.png"))
    savefig(p, joinpath(salida, nombre * "_Eyring_vs_Sabine.pdf"))
    println("Figuras guardadas en ", salida)
end
