# [1. Introducción](@id cap-cap-intro)

## 1.1 Qué hace el programa

El proyecto es un conjunto de herramientas escritas en Julia para **predecir y ajustar la absorción acústica de un techo suspendido de placas porosas** (lana mineral, ``h=15`` mm) colgado bajo un forjado reticular, de modo que entre las placas y el forjado queda un *plenum* de profundidad variable (``0{,}5``–``0{,}9`` m). El objetivo final es explicar con un modelo físico el coeficiente de absorción “residual” del techo de dos aulas (016 y 013), es decir, la absorción que el techo debe tener para reproducir el tiempo de reverberación ``T_{30}`` medido, una vez descontada la del aire y la de todas las demás superficies.

El problema tiene tres piezas que el código resuelve por separado y luego conecta:

1. **El dato experimental** (capítulo [8](@ref cap-cap-residuo)): a partir de los ``T_{30}`` medidos (20 posiciones, 18 tercios de octava) se invierte una fórmula de reverberación (Sabine, Eyring o Fitzroy–Kuttruff) para obtener el ``\alpha`` del techo, y un Monte Carlo propaga la incertidumbre del volumen, de los ``\alpha`` tabulados de los demás materiales y de la dispersión del ``T_{30}`` entre posiciones. Resultado: el *residuo* por tercios con su intervalo 5–95 %.
2. **El modelo físico** (capítulos [3](@ref cap-cap-aire)–[7](@ref cap-cap-cavac)): un material poroso de Biot con fluido equivalente JCAL (Johnson–Champoux–Allard–Lafarge), con una cara pintada (película o “cara por áreas”), sobre un plenum que puede tratarse como columnas independientes (reacción local) o como una **cavidad 2D acoplada** periódica, resuelta modalmente con radiación de Floquet al aula.
3. **El ajuste** (capítulo [9](@ref cap-cap-fit)): un optimizador multiarranque (Nelder–Mead) ajusta a la vez la *ficha técnica* del fabricante (ensayo ISO 354 en cámara reverberante, por octavas) y el residuo del aula (por tercios), con el mismo material y dos estados de la cara de la placa (fábrica y repintada).

Un **modelo de elementos finitos** independiente (capítulo [10](@ref cap-cap-fem), Gridap/Gmsh) resuelve el mismo plenum por otra vía y sirve de verificación del optimizador. Una **interfaz gráfica** (CImGui/ImPlot, capítulo [12](@ref cap-cap-gui)) da acceso a todo: catálogo de materiales, Monte Carlo, modelo de absorción, editor de planes del optimizador, resultados, FEM y análisis de la foto de la placa.

## 1.2 Flujo de trabajo global

La figura 1.1 resume cómo circulan los datos entre los programas. El flujo recomendado es: *residuo MC* ``\rightarrow`` *optimizador* ``\rightarrow`` *FEM* ``\rightarrow`` *validación en la otra aula*.

![Figura](../assets/diagramas/flujo_global.svg)

*Figura 1.1. Flujo de datos entre los programas del proyecto. Las cápsulas verdes son datos de entrada, las cajas azules programas y las grises ficheros intermedios; la caja discontinua es un análisis aparte. Las flechas discontinuas son realimentaciones opcionales.*

## 1.3 Organización del repositorio

La aplicación vive en `SimuladorAbsorcion/`; el instalador para Windows está a su lado:

| **Ruta** | **Contenido** |
|:--- |:--- |
| `SimuladorAbsorcion/` | Aplicación: `main.jl`, `main_gui.jl`, `gui/`, `src/`, `Project.toml`/`Manifest.toml` (Julia 1.11). |
| `src/` | Núcleo físico, cavidad acoplada, optimizador y su envoltorio, autotest, lanzador supervisado, catálogo de materiales. |
| `src/modos/` | FEM (proyecto propio, Julia 1.10). |
| `src/scripts/` | Monte Carlo del residuo y del modelo, aire, validación en el aula 013, análisis de la foto de la placa y figuras. |
| `gui/` | Páginas de la interfaz CImGui. |
| `Datos/materiales/` | Catálogos `materiales.json`, `aulas.json` y `fichas.json` (materiales de las aulas, aulas medidas y fichas ISO 354). |
| `Resultados/` | Salidas: `MonteCarloTecho`, `MonteCarloAcoplado`, `MonteCarloResiduoTecho`, `MonteCarloAire`, `AbsorcionAire`, `TechoEyringSabine`, `Optimizador` (planes y ajustes), `Fit`, `Calculos`, `Imagenes`. No está en el repositorio: se crea al usar el simulador. |
| `Logs/` | Registro de cada sesión de la GUI y de cada plan lanzado. |
| `docs/` | Esta web (Documenter.jl, entorno propio). |
| `../instalador/` | Asistente de instalación para Windows (`lanzador.ps1`, `preparar.jl`), que se abre con `Iniciar simulador.bat`. |

*Estructura del repositorio.*

### Ficheros de la aplicación

| **Fichero** | **Función** |
|:--- |:--- |
| `src/AbsorcionCore.jl` | Módulo `AbsorcionCore`: aire, Biot–JCAL, películas y cara por áreas, absorción por ángulo, promedios angulares, perfil de plenum, bandas, `compute_alpha`. Sin gráficos. |
| `src/double_porosity.jl` | JCAL básico (`jcal_rho`, `jcal_K`) y extensión de doble porosidad (Olny–Boutin). |
| `src/cavidad_acoplada.jl` | Módulo `CavAc`: cavidad 2D del plenum con acoplamiento lateral, capa exacta, losa de Biot, cuadraturas, caché y pool LRU. |
| `src/fit_joint_v12.jl` | Optimizador conjunto ficha + aula (script autónomo). Planes predefinidos, pérdida, informe, salidas, reanudación. |
| `src/ajuste.jl` | Módulo `Ajuste`: carga el script anterior como texto, planes JSON, guardado en `Resultados/Fit`, lanzamiento del FEM y ciclo ajuste–FEM. |
| `src/autotest_fit.jl` | Autotest del solver acoplado y del ajuste (`RUN=autotest`). |
| `src/lanzar_plan.jl` | Supervisor que ejecuta un plan en un proceso hijo y lo relanza si muere por un fallo nativo. |
| `src/catalogo_materiales.jl` | Lectura, escritura y validación de los catálogos de `Datos/materiales/`; `catalogo_inicial()` contiene los datos de partida. |
| `src/validar_vs_fem.jl` | Comparación puntual de `CavAc` con un caso de `fem_entrada.csv` (herramienta antigua, ver §[11.3](@ref cap-sec-validacion-fem)). |
| `src/AbsorcionPlots.jl` | Gráficos GLMakie (siempre en un proceso aparte). |
| `src/absorcion_imgui.jl` | Página “Modelo de absorción” de la interfaz. |
| `src/modos/fem*.jl` | FEM: `fem.jl` (programa), `fem_config.jl`, `fem_solver.jl`, `fem_referencias.jl`, `fem_octavas.jl`, `fem_visual.jl`. |
| `src/scripts/mc_residuo_016.jl` | Monte Carlo del residuo del techo del aula 016 (capítulo [8](@ref cap-cap-residuo)). |
| `src/scripts/mc_residuo_dos_aulas.jl` | Residuo con las aulas 016 y 013 a la vez. |
| `src/scripts/mc_acoplado.jl` | Monte Carlo del modelo acoplado alrededor de un caso ajustado (§[8.7](@ref cap-sec-mc-modelo)). |
| `src/scripts/materiales_comun.jl` | Lectura de la lista de superficies de un aula para los scripts del residuo. |
| `src/scripts/techo_eyring_sabine.jl` | ``\alpha`` del techo por Eyring y Sabine, sin Monte Carlo. |
| `src/scripts/aire_espectro.jl, aire_montecarlo.jl` | Absorción del aire (ISO 9613-1) y su sensibilidad a T, P y HR. |
| `src/scripts/validacion013/` | Predicción del ``T_{30}`` del aula 013 y comparación de residuos 013/016. |
| `src/scripts/Imagenes/Imagen.jl` | Huecos macroscópicos de la cara de la placa a partir de una foto (entorno propio, §[8.8](@ref cap-sec-imagen)). |
| `src/scripts/figura_*.jl, figuras_mc_acoplado.jl` | Figuras de la memoria (CairoMakie). |
| `main.jl` | Menú de terminal y utilidades de carga perezosa (`cargar`, `llamar`). |
| `main_gui.jl, gui/*.jl` | Interfaz CImGui/ImPlot. |
| `lanzar_gui.bat` | Lanza la GUI con las opciones correctas de Julia 1.11. |

*Ficheros de código de la aplicación.*

## 1.4 Versiones de Julia y entornos

- **Aplicación**: Julia **1.11** con el entorno de `SimuladorAbsorcion/` (`Project.toml` + `Manifest.toml`). CImGui, ImPlot, GLFW, Optim y QuasiMonteCarlo están fijados en `[compat]` a las versiones para las que se escribió el código (ImPlot 1.x, GLFW 4.x y Optim 2.x cambian la API).
- **No usar Julia 1.12.6**: los ajustes largos morían con un `EXCEPTION_ACCESS_VIOLATION` en el bucle de marcado del recolector de memoria (no por falta de RAM), y 1.12 aceptaba en silencio redefiniciones de `const` que 1.11 rechaza.
- **FEM**: Julia **1.10** con su propio proyecto (`src/modos/Project.toml`: Gridap, GridapGmsh, Gmsh, Plots, CairoMakie). Se lanza siempre como proceso aparte.
