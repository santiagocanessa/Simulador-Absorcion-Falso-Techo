# Ejemplos

Cada ejemplo cambia una sola cosa respecto a los parámetros por defecto y muestra su efecto en la absorción por tercios de octava. El código se ejecuta al generar esta documentación, así que las gráficas corresponden exactamente a la versión actual de `AbsorcionCore`. La teoría de cada efecto está enlazada en la documentación técnica.

```@setup ej
using Main.AbsorcionCore, CairoMakie

# rejilla logarítmica: suficiente para medias por tercio y mucho más rápida que la de la interfaz
base = merge(default_params(), (sim_mode = "Logaritmica", fmin = 50.0, nPun = 12.0))

const TICKS = ([63, 125, 250, 500, 1000, 2000, 4000], ["63", "125", "250", "500", "1k", "2k", "4k"])
function comparar(casos; titulo = "")
    fig = Figure(size = (760, 360))
    ax = Axis(fig[1, 1]; xscale = log10, xticks = TICKS, xlabel = "Frecuencia (Hz)",
              ylabel = "α por tercio de octava", title = titulo, limits = (nothing, (0, 1)))
    for (etiqueta, p) in casos
        r = compute_alpha(p)
        scatterlines!(ax, r.fb, r.ab; label = etiqueta, markersize = 7)
    end
    Legend(fig[2, 1], ax; orientation = :horizontal, framevisible = false)
    fig
end
```

En todos los ejemplos `base` son los parámetros por defecto con una rejilla de frecuencias más ligera, y `comparar` dibuja una curva por caso:

```julia
base = merge(default_params(), (sim_mode = "Logaritmica", fmin = 50.0, nPun = 12.0))
```

Los parámetros por defecto (`default_params()`) describen una placa de 15 mm con una película de pintura estanca de 90 g/m², sobre un forjado reticular con ``d_A=846`` mm y ``d_2=497`` mm, con incidencia ponderada como en el aula, plenum en columnas y aire del ensayo ISO (20 °C, 101 325 Pa).

## Profundidad del plenum

El aire del plenum actúa como un muelle detrás de la placa: cuanto más profundo, más baja la frecuencia a la que la placa absorbe bien. Aquí el plenum se trata como una columna de profundidad única (`fv = f2 = 0`) para ver el efecto limpio. Teoría: [modelo de columnas](@ref cap-cap-columnas).

```@example ej
casos = ["d_A = $(round(Int, d)) mm" => merge(base, (d_air = d, fv = 0.0, f2 = 0.0))
         for d in (200.0, 500.0, 846.0)]
comparar(casos)
```

## Forjado reticular: mezcla de profundidades

Bajo un forjado reticular la profundidad del plenum no es única: una fracción `fv` de la placa queda bajo el nervio (profundidad ``d_2``) y una fracción `f2` en la zona curva. El modelo de columnas mezcla las absorciones de cada profundidad, lo que suaviza los picos y valles de la columna única. Teoría: [perfil del plenum](@ref cap-sec-perfil).

```@example ej
casos = ["columna única" => merge(base, (fv = 0.0, f2 = 0.0)),
         "forjado (fv = 0,2, f₂ = 0,3)" => base]
comparar(casos)
```

## Ángulo de incidencia

En una sala el sonido no llega al techo de frente, así que el modelo promedia la absorción sobre los ángulos, con el peso gaussiano del aula o con el campo difuso de Paris. Frente a la incidencia normal, los promedios absorben algo menos en graves y algo más por encima de 1 kHz; la forma de la curva apenas cambia. Teoría: [promedios angulares](@ref cap-sec-promedios-def).

```@example ej
casos = ["normal"           => merge(base, (incidence = :normal,)),
         "ponderada (aula)" => merge(base, (incidence = :ponderada,)),
         "difusa (Paris)"   => merge(base, (incidence = :difusa,))]
comparar(casos)
```

## Película de pintura

La cara vista de la placa está pintada. Una película estanca (masa ``m_s`` en serie) refleja las altas frecuencias y la absorción cae por encima de 500 Hz. Una película permeable (``R_f`` en paralelo con la masa) deja pasar el aire y mantiene la absorción en agudos, incluso algo por encima de la placa sin pintar. Teoría: [la cara de la placa](@ref cap-cap-cara).

```@example ej
casos = ["sin película"           => merge(base, (Rf = 0.0, ms = 0.0)),
         "estanca, 150 g/m²"      => merge(base, (Rf = 0.0, ms = 150.0, film_par = 0.0)),
         "permeable, Rf = 400 Rayl" => merge(base, (Rf = 400.0, ms = 150.0, film_par = 1.0))]
comparar(casos)
```

## Resistividad al flujo

La resistividad ``\sigma`` controla cuánta energía disipa el aire al moverse por los poros. Con una placa tan fina (15 mm), una resistividad baja la deja casi transparente y absorbe poco; en este rango, cuanto mayor es ``\sigma``, más absorbe, sobre todo en graves. Teoría: [fluido equivalente JCAL](@ref cap-cap-material).

```@example ej
casos = ["σ = $(round(Int, s)) N·s/m⁴" => merge(base, (sigma = s,))
         for s in (4000.0, 12516.0, 40000.0)]
comparar(casos)
```

## Cavidad acoplada

El modelo de columnas supone que cada punto de la placa ve un plenum uniforme debajo. En el forjado real el aire se mueve también de lado entre las zonas profundas y las someras. Con `cav_on = 1` el plenum se resuelve como una cavidad 2D periódica de semicelda `cav_Lp` (la celda del ajuste mide 2 × 400 mm), con radiación de Floquet al aula. El acoplamiento lateral cambia sobre todo la absorción por debajo de 500 Hz; por encima las dos curvas casi coinciden. Teoría: [cavidad acoplada](@ref cap-cap-cavac).

```@example ej
casos = ["columnas" => base,
         "cavidad acoplada, Lp = 400 mm" => merge(base, (cav_on = 1.0, cav_Lp = 400.0))]
comparar(casos)
```

## Cara por áreas

En el optimizador la cara de la placa se describe por áreas: una fracción abierta ``\tau`` de rendijas de anchura ``b`` y profundidad ``t``, en paralelo con una piel pintada de masa ``m``. Repintar cierra rendijas (``\tau k_\tau``) y añade masa (``m+\Delta m``). Con los valores del caso final del ajuste, la impedancia de la cara repintada crece mucho más con la frecuencia (a 4 kHz es unas cuatro veces la de fábrica). Su equivalente de baja frecuencia (``R_f\approx12\eta t/(b^2\tau)``, ``m_s\approx m/(1-\tau)``) pasa de unos 1400 Rayl y 160 g/m² a unos 7900 Rayl y 240 g/m². Teoría: [cara por áreas](@ref cap-sec-cara-areas).

```@example ej
air = air_properties(20.0, 101325.0)
fabrica   = cara_areas(0.60, 22.6e-6, 2.0e-3, 0.0634, air)                     # tau, b, t, m
repintada = cara_areas(0.60 * 0.189, 22.6e-6, 2.0e-3 + 0.146 / 1400, 0.0634 + 0.146, air)

f = exp10.(range(log10(100), log10(5000); length = 80))
fig = Figure(size = (760, 330))
ax = Axis(fig[1, 1]; xscale = log10, xticks = TICKS, xlabel = "Frecuencia (Hz)", ylabel = "|Z_f| / ρ₀c₀")
for (etiqueta, c) in ("fábrica" => fabrica, "repintada" => repintada)
    lines!(ax, f, abs.(cara_impedance.(Ref(c), 2pi .* f)) ./ (air.rho0 * air.c0); label = etiqueta)
end
axislegend(ax; position = :lt)
fig
```

```@example ej
[(cara = n, Rf_Rayl = round(Int, cara_equivalente(c).Rf), ms_g_m2 = round(1000 * cara_equivalente(c).ms; digits = 1))
 for (n, c) in ("fábrica" => fabrica, "repintada" => repintada)]
```

## Propiedades del aire

`air_properties` da todas las magnitudes del aire a una temperatura y presión. El aula de las medidas (21,5 °C y 93 700 Pa en el aula 016, Valladolid) y el ensayo ISO 354 (20 °C y 101 325 Pa) tienen aires distintos. Teoría: [el aire](@ref cap-cap-aire).

```@example ej
aula, ficha = air_properties(21.5, 93700.0), air_properties(20.0, 101325.0)
redondea(x) = round(x; sigdigits = 5)
[(magnitud = k, aula = redondea(getfield(aula, k)), ficha = redondea(getfield(ficha, k)))
 for k in (:rho0, :c0, :eta, :gamma, :Pr)]
```
