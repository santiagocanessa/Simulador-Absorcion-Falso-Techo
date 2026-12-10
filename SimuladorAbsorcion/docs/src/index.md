# Simulador de absorción de un falso techo poroso

```@raw html
<div class="heroe">
  <p class="heroe-lema">
    Modelo físico de un techo suspendido de placas porosas sobre un plenum de aire, ajustado a la vez a la
    ficha ISO&nbsp;354 del fabricante y a la absorción medida en un aula, y verificado con elementos finitos.
  </p>
  <div class="heroe-botones">
    <a class="boton boton-principal" href="guia/guia02.html">Instalar y empezar</a>
    <a class="boton" href="ejemplos.html">Ejemplos</a>
    <a class="boton" href="tecnica/cap01.html">Documentación técnica</a>
    <a class="boton" href="https://github.com/santiagocanessa/Simulador-Absorcion-Falso-Techo">Código en GitHub</a>
  </div>
  <p class="heroe-pie">Julia 1.11 · interfaz gráfica CImGui/ImPlot · FEM con Gridap (Julia 1.10) · Windows</p>
</div>
```

## Qué hace

```@raw html
<div class="rasgos">
  <a class="rasgo" href="tecnica/cap04.html">
    <strong>Placa porosa Biot–JCAL</strong>
    <span>Fluido equivalente de Johnson–Champoux–Allard–Lafarge, esqueleto de Biot y doble porosidad opcional.</span>
  </a>
  <a class="rasgo" href="tecnica/cap05.html">
    <strong>Cara pintada</strong>
    <span>Película en serie o permeable, y cara por áreas: rendijas abiertas en paralelo con una piel pintada.</span>
  </a>
  <a class="rasgo" href="tecnica/cap07.html">
    <strong>Plenum acoplado 2D</strong>
    <span>Cavidad periódica del forjado reticular, resuelta por modos con radiación de Floquet al aula.</span>
  </a>
  <a class="rasgo" href="tecnica/cap08.html">
    <strong>Residuo medido con Monte Carlo</strong>
    <span>Absorción del techo despejada del T<sub>30</sub> con Sabine, Eyring o Fitzroy–Kuttruff, con su incertidumbre.</span>
  </a>
  <a class="rasgo" href="tecnica/cap09.html">
    <strong>Ajuste conjunto</strong>
    <span>Nelder–Mead multiarranque contra la ficha ISO 354 y el residuo del aula con el mismo material.</span>
  </a>
  <a class="rasgo" href="tecnica/cap10.html">
    <strong>Verificación con FEM</strong>
    <span>Modelo de elementos finitos independiente del plenum que comprueba el ajuste banda a banda.</span>
  </a>
</div>
```

## Un primer cálculo

El núcleo físico es el módulo `AbsorcionCore`, sin dependencias gráficas. Una llamada a `compute_alpha` con los parámetros por defecto da la curva ``\alpha(f)`` y sus medias por tercio de octava. La figura se genera con este mismo código cada vez que se construye la web.

```@raw html
<div class="codigo-figura">
<div class="codigo-figura-codigo">
<pre><code class="language-julia hljs">include("src/AbsorcionCore.jl")
using .AbsorcionCore, CairoMakie

p = merge(default_params(),
          (sim_mode = "Logaritmica", fmin = 50.0, nPun = 12.0))
r = compute_alpha(p)   # placa de 15 mm sobre el forjado

fig = Figure(size = (560, 340))
ax = Axis(fig[1, 1]; xscale = log10,
          xticks = [125, 250, 500, 1000, 2000, 4000],
          xlabel = "Frecuencia (Hz)", ylabel = "α")
lines!(ax, r.f, r.alpha; color = :gray60, label = "α(f)")
scatterlines!(ax, r.fb, r.ab; color = :black,
              label = "tercios de octava")
axislegend(ax; position = :rb)
fig</code></pre>
</div>
<div class="codigo-figura-figura">
<img src="assets/galeria/primer_calculo.png" alt="Absorción por defecto frente a la frecuencia">
</div>
</div>
```

El resultado es una tupla con nombre: `r.f` y `r.alpha` son la curva completa y `r.fb`, `r.ab` las bandas. El código se ejecuta desde `SimuladorAbsorcion/` en el REPL de Julia 1.11 con el entorno de la aplicación (`julia +1.11 --project`).

## Flujo de trabajo

La interfaz gráfica sigue estos cuatro pasos; cada uno lee lo que escribió el anterior.

```@raw html
<ol class="flujo">
  <li>
    <span class="flujo-num">1</span>
    <strong>Datos</strong>
    <span>Catálogo de materiales y aulas, y Monte Carlo del residuo del techo a partir del T<sub>30</sub> medido.</span>
    <a href="guia/guia04.html">Guía</a> · <a href="tecnica/cap08.html">Teoría</a>
  </li>
  <li>
    <span class="flujo-num">2</span>
    <strong>Modelo</strong>
    <span>Cálculo directo de α para cualquier combinación de placa, cara, plenum e incidencia.</span>
    <a href="guia/guia05.html">Guía</a> · <a href="tecnica/cap02.html">Teoría</a>
  </li>
  <li>
    <span class="flujo-num">3</span>
    <strong>Ajuste</strong>
    <span>Planes del optimizador contra la ficha y el residuo; resultados ordenados por pérdida.</span>
    <a href="guia/guia06.html">Guía</a> · <a href="tecnica/cap09.html">Teoría</a>
  </li>
  <li>
    <span class="flujo-num">4</span>
    <strong>Validación</strong>
    <span>FEM de los mejores casos, Monte Carlo del modelo y predicción del T<sub>30</sub> en otra aula.</span>
    <a href="guia/guia08.html">Guía</a> · <a href="tecnica/cap10.html">Teoría</a>
  </li>
</ol>
```

## Galería de ejemplos

Cada ejemplo cambia una sola parte del modelo. Las gráficas se calculan al construir la web; el código completo está en [Ejemplos](ejemplos.md).

```@raw html
<div class="galeria">
  <a class="galeria-item" href="ejemplos.html#Profundidad-del-plenum">
    <img src="assets/galeria/plenum.png" alt="">
    <strong>Profundidad del plenum</strong>
    <span>200, 500 y 846 mm de columna única.</span>
  </a>
  <a class="galeria-item" href="ejemplos.html#Forjado-reticular:-mezcla-de-profundidades">
    <img src="assets/galeria/forjado.png" alt="">
    <strong>Forjado reticular</strong>
    <span>Columna única frente a la mezcla de profundidades.</span>
  </a>
  <a class="galeria-item" href="ejemplos.html#Ángulo-de-incidencia">
    <img src="assets/galeria/incidencia.png" alt="">
    <strong>Ángulo de incidencia</strong>
    <span>Normal, ponderada del aula y difusa de Paris.</span>
  </a>
  <a class="galeria-item" href="ejemplos.html#Película-de-pintura">
    <img src="assets/galeria/pelicula.png" alt="">
    <strong>Película de pintura</strong>
    <span>Sin película, estanca y permeable.</span>
  </a>
  <a class="galeria-item" href="ejemplos.html#Cavidad-acoplada">
    <img src="assets/galeria/cavidad.png" alt="">
    <strong>Cavidad acoplada</strong>
    <span>Columnas independientes frente a la cavidad 2D.</span>
  </a>
  <a class="galeria-item" href="ejemplos.html#Cara-por-áreas">
    <img src="assets/galeria/cara.png" alt="">
    <strong>Cara por áreas</strong>
    <span>Impedancia de la cara de fábrica y de la repintada.</span>
  </a>
</div>
```

## Contenido

| Parte | Contenido |
|:--- |:--- |
| [Guía de uso](guia/guia01.md) | Instalación en Windows y recorrido por la interfaz gráfica, página a página, con capturas. |
| [Ejemplos](ejemplos.md) | Efecto de cada parte del modelo, con código ejecutable. |
| [Documentación técnica](tecnica/cap01.md) | Ecuaciones, algoritmos y su correspondencia con el código. |

Esta web se genera con [Documenter.jl](https://documenter.juliadocs.org) desde `SimuladorAbsorcion/docs/` (`julia +1.11 --project=docs docs/make.jl`).
