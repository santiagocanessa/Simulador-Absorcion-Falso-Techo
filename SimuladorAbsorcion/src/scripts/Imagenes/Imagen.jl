# Imagen.jl: cuenta los huecos macroscópicos (perforaciones y fisuras) de una placa a partir de una foto.
# Lee: la foto y los parámetros clave=valor que pasa la página "Imagen de la placa" (sin ellos, PARAMS).
# Escribe en Resultados/Imagenes/: <cara>.csv, <cara>_resumen.csv, _poros.csv, _bloques.csv,
# _sensibilidad.csv, _mascara.png, _detalle.png y _vista_<cara>/ (matrices en bruto para la GUI).
# Pasos: umbral adaptativo, recorte entre perfiles, limpieza de manchas pequeñas, etiquetado y clasificación.

using ImageMorphology, ImageBinarization, Statistics, Images, Printf, Dates

const PARAMS = Dict{String,Any}(
    "foto"         => joinpath(@__DIR__, "Test.jpg"),
    "cara"         => "aula",          # ficha o aula: nombre de los archivos de salida
    "x_izq"        => 61,              # bordes de la placa en la foto original [px]
    "x_der"        => 1958,
    "margen"       => 10,              # px que se quitan a cada lado al recortar
    "ancho_mm"     => 600.0,           # módulo de la placa
    "perfil_mm"    => 24.0,            # ancho del perfil que tapa la placa
    "umbral"       => 15.0,            # AdaptiveThreshold: percentage
    "min_area"     => 5,               # manchas más pequeñas se quitan [px]
    "area_max_mm2" => 6.0,             # perforación: área <= ...
    "llenado_min"  => 0.6,             # ... ocupa >= ... de su caja ...
    "elong_max"    => 1.6,             # ... y lados de la caja en proporción <= ...
    "bloques_f"    => 4,               # bloques para la desviación entre zonas
    "bloques_c"    => 6,
    "sens_umbral"  => "10,15,20",      # barrido de sensibilidad
    "sens_ruido"   => "3,5,10",
    "vista"        => true,            # escribir _vista_<cara>/ para la GUI
    "salida"       => normpath(joinpath(@__DIR__, "..", "..", "..", "Resultados", "Imagenes")),
)

# clave=valor desde la línea de comandos, convertido al tipo del valor por defecto
for a in ARGS
    k, v = split(a, '='; limit = 2)
    haskey(PARAMS, k) || error("Parámetro desconocido: $k")
    d = PARAMS[k]
    PARAMS[k] = d isa Bool ? parse(Bool, v) : d isa Int ? parse(Int, v) :
                d isa Float64 ? parse(Float64, replace(v, ',' => '.')) : String(v)
end
const P = PARAMS
lista(s) = parse.(Float64, split(s, ','; keepempty = false))
pct(v) = isinteger(v) ? Int(v) : v          # AdaptiveThreshold acepta el porcentaje entero

foto, cara = P["foto"], P["cara"]
x_izq, x_der, margen = P["x_izq"], P["x_der"], P["margen"]
isfile(foto) || error("No encuentro la foto: $foto")
println("Foto: $foto  ·  cara: $cara")

# Importar imagen
img = load(foto)
img_gris = Gray.(img)
size(img, 2) >= x_der - margen || error("x_der = $x_der queda fuera de la foto (ancho $(size(img, 2)) px)")
x_izq + margen < x_der - margen || error("x_izq debe ser menor que x_der")

# Umbral adaptativo con ventana adaptada a la imagen
umbral(p) = binarize(img, AdaptiveThreshold(img; percentage = pct(p)))
img_bin = umbral(P["umbral"])

# Poros a blanco (true), fondo a negro; se recorta el perfil de la izquierda y el perfil y la otra placa de la derecha
cols    = x_izq+margen:x_der-margen
binaria = (img_bin .< 0.5)[:, cols]
# Quitar ruido
poros = area_opening(binaria; min_area = P["min_area"])

# Escala de la foto
mm_por_px = (P["ancho_mm"] - P["perfil_mm"]) / (x_der - x_izq)

# Etiquetado y dimensiones de los huecos
etiquetas = label_components(poros)
areas     = component_lengths(etiquetas)[1:end]   # el índice 0 es el fondo
cajas     = component_boxes(etiquetas)[1:end]
centros   = component_centroids(etiquetas)[1:end]
n_poros   = length(areas)
d_eq      = 2 .* sqrt.(areas ./ pi)                # diámetro equivalente (px)

# Perforaciones: pequeñas, redondas y llenas. El resto son fisuras (solo se ve la sombra del borde)
function clasificar(areas, cajas)
    llenado = areas ./ prod.(size.(cajas))
    elong   = maximum.(size.(cajas)) ./ minimum.(size.(cajas))
    perf    = (areas .* mm_por_px^2 .<= P["area_max_mm2"]) .& (llenado .>= P["llenado_min"]) .&
              (elong .<= P["elong_max"])
    return llenado, elong, perf
end
llenado, elong, perf = clasificar(areas, cajas)

porosidad      = mean(poros)
porosidad_perf = sum(areas[perf]) / length(poros)
d_eq_mm        = d_eq .* mm_por_px                # diámetro equivalente en mm
areas_mm2      = areas .* mm_por_px^2             # área de cada poro en mm^2
area_cm2       = length(poros) * mm_por_px^2 / 100
d_perf_mm      = count(perf) > 0 ? mean(d_eq_mm[perf]) : NaN

println("Escala: $(round(mm_por_px, digits=3)) mm/px")
println("Poros: $n_poros (perforaciones $(count(perf)), fisuras $(n_poros - count(perf)))")
println("Fracción perforada: $(round(100*porosidad, digits=2)) %")
println("Fracción de perforaciones: $(round(100*porosidad_perf, digits=2)) %")
println("Diámetro medio perforaciones: $(round(d_perf_mm, digits=2)) mm")
println("Perforaciones por cm^2: $(round(count(perf) / area_cm2, digits=2))")

# Desviación entre zonas de la placa: bloques_f x bloques_c bloques
nf, nc  = P["bloques_f"], P["bloques_c"]
es_perf = map(l -> l > 0 && perf[l], etiquetas)
filas_b = round.(Int, range(0, size(poros, 1); length = nf + 1))
cols_b  = round.(Int, range(0, size(poros, 2); length = nc + 1))
bloques = [mean(es_perf[filas_b[i]+1:filas_b[i+1], cols_b[j]+1:cols_b[j+1]]) for i in 1:nf, j in 1:nc]
ic95    = 1.96 * std(bloques) / sqrt(length(bloques))

println("Desviación entre bloques: $(round(100*std(bloques), digits=2)) % (CV $(round(100*std(bloques)/mean(bloques), digits=1)) %)")
println("IC95 de la media: ± $(round(100*ic95, digits=2)) %")

# Sensibilidad al umbral y al ruido quitado
sens = Tuple{Float64,Int,Float64}[]
for p in lista(P["sens_umbral"]), a in Int.(lista(P["sens_ruido"]))
    pb = area_opening((umbral(p) .< 0.5)[:, cols]; min_area = a)
    et = label_components(pb)
    ar = component_lengths(et)[1:end]
    cj = component_boxes(et)[1:end]
    pf = clasificar(ar, cj)[3]
    push!(sens, (p, a, sum(ar[pf]) / length(pb)))
    println("Umbral $(pct(p)) %, ruido $a px: perforaciones $(round(100*sens[end][3], digits=2)) %")
end

# Guardar para comparar ficha y aula
dir = P["salida"]
mkpath(dir)
open(joinpath(dir, "$(cara).csv"), "w") do io
    println(io, "porosidad,porosidad_perf,d_perf_mm,perf_cm2,desv_bloques")
    println(io, "$porosidad,$porosidad_perf,$d_perf_mm,$(count(perf) / area_cm2),$(std(bloques))")
end

open(joinpath(dir, "$(cara)_resumen.csv"), "w") do io
    println(io, "clave,valor")
    for (k, v) in (("fecha", Dates.format(now(), "yyyy-mm-dd HH:MM:SS")),
                   ("n_poros", n_poros), ("n_perf", count(perf)), ("n_fisuras", n_poros - count(perf)),
                   ("porosidad", porosidad), ("porosidad_perf", porosidad_perf),
                   ("porosidad_fisuras", porosidad - porosidad_perf),
                   ("d_perf_mm", d_perf_mm), ("d_perf_desv_mm", count(perf) > 1 ? std(d_eq_mm[perf]) : NaN),
                   ("perf_cm2", count(perf) / area_cm2), ("area_cm2", area_cm2), ("mm_por_px", mm_por_px),
                   ("desv_bloques", std(bloques)), ("cv_bloques", std(bloques) / mean(bloques)), ("ic95", ic95),
                   ("alto_px", size(poros, 1)), ("ancho_px", size(poros, 2)))
        println(io, k, ",", v)
    end
    for k in sort(collect(keys(P)))
        println(io, "p_", k, ",\"", P[k], "\"")
    end
end

open(joinpath(dir, "$(cara)_poros.csv"), "w") do io
    println(io, "id,area_px,area_mm2,d_eq_mm,llenado,elong,fila,col,fila0,col0,alto_px,ancho_px,perforacion")
    for i in 1:n_poros
        h, w = size(cajas[i]); c0 = first(cajas[i])        # esquina superior izquierda de la caja
        @printf(io, "%d,%d,%.5g,%.5g,%.5g,%.5g,%.1f,%.1f,%d,%d,%d,%d,%d\n", i, areas[i], areas_mm2[i], d_eq_mm[i],
                llenado[i], elong[i], centros[i][1], centros[i][2], c0[1], c0[2], h, w, perf[i])
    end
end

open(joinpath(dir, "$(cara)_bloques.csv"), "w") do io
    for i in 1:nf
        println(io, join(bloques[i, :], ","))
    end
end

open(joinpath(dir, "$(cara)_sensibilidad.csv"), "w") do io
    println(io, "umbral,min_area,porosidad_perf")
    for (p, a, v) in sens
        println(io, "$p,$a,$v")
    end
end

# Máscara sobre la foto: rojo perforaciones, azul fisuras
mascara = RGB.(img_gris[:, cols])
mascara[es_perf] .= RGB(0.85, 0.1, 0.1)
mascara[poros .& .!es_perf] .= RGB(0.1, 0.3, 0.9)
save(joinpath(dir, "$(cara)_mascara.png"), mascara)
# Detalle de unos 18 x 12 cm (filas 300:700, columnas 400:1000 del recorte) si la foto da para ello
fd = 300:min(700, size(mascara, 1)); cd = 401:min(1001, size(mascara, 2))
if length(fd) > 10 && length(cd) > 10
    save(joinpath(dir, "$(cara)_detalle.png"),
         hcat(RGB.(img_gris[fd, cd .+ (first(cols) - 1)]), fill(RGB(1.0, 1.0, 1.0), length(fd), 20), mascara[fd, cd]))
end

# Matrices en bruto para la GUI, que así no necesita librerías de imagen
if P["vista"]
    dv = joinpath(dir, "_vista_$(cara)")
    mkpath(dv)
    foto8 = reinterpret(UInt8, convert(Matrix{RGB{N0f8}}, RGB.(img)))      # 3 x alto x ancho
    write(joinpath(dv, "foto.u8"), foto8)
    write(joinpath(dv, "gris.u8"), reinterpret(UInt8, convert(Matrix{N0f8}, gray.(img_gris[:, cols]))))
    write(joinpath(dv, "binaria.u8"), UInt8.(binaria))
    write(joinpath(dv, "limpia.u8"), UInt8.(poros))
    write(joinpath(dv, "etiquetas.i32"), Int32.(etiquetas))
    open(joinpath(dv, "vista.csv"), "w") do io
        println(io, "alto,ancho,alto_foto,ancho_foto,col0,x_izq,x_der,mm_por_px")
        println(io, "$(size(poros, 1)),$(size(poros, 2)),$(size(img, 1)),$(size(img, 2)),$(first(cols)),$x_izq,$x_der,$mm_por_px")
    end
end
println("Resultados en ", dir)

if isfile(joinpath(dir, "ficha.csv")) && isfile(joinpath(dir, "aula.csv"))
    ficha = parse.(Float64, split(readlines(joinpath(dir, "ficha.csv"))[2], ','))
    aula  = parse.(Float64, split(readlines(joinpath(dir, "aula.csv"))[2], ','))
    println("Aula / ficha, perforaciones: $(round(aula[2] / ficha[2], digits=3)) (k_τ del ajuste 0.14)")
end
