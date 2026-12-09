# [12. Interfaces](@id cap-cap-gui)

La interfaz principal es la GUI CImGui/ImPlot (`main_gui.jl`). El menú de terminal (`main.jl`) es anterior a ella: aporta las utilidades de carga que la GUI reutiliza y un acceso por texto a parte de las funciones.

## 12.1 Menú de terminal (`main.jl`)

`main.jl` carga `AbsorcionCore` y define las utilidades que usa toda la aplicación:

- `cargar(file, mod)`: **carga perezosa** de un módulo pesado (GLMakie en `AbsorcionPlots.jl`, `ajuste.jl`); un fichero cuenta como cargado solo si el `include` terminó sin error.
- `acceso(M, nombre)` y `llamar(...)`: acceso y llamada con `Base.invokelatest`, porque las funciones de un módulo cargado en tiempo de ejecución viven en un “mundo” más reciente (Julia ``\ge``1.12 es estricto con esto). **Las opciones nuevas del menú deben seguir este patrón.**
- Menú: 2) cálculo rápido con cambios `clave=valor` sobre `PARAMS` y gráfico GLMakie; 3) comparar resultados de la sesión; 4) optimizador (`Ajuste.lanzar` con un plan de `Ajuste.PLANES`); 6) scripts de datos y Monte Carlo (los que leen un JSON de parámetros, como `mc_residuo_016.jl`, se lanzan desde la GUI o a mano con ese JSON). Las opciones 1 (GUI GLMakie, `AbsorcionGUI.jl`) y 5 (dibujar `fit_results/*_octavas.csv`) corresponden a versiones anteriores y sus ficheros ya no existen; esas funciones las cubre la GUI.
- Los scripts de `src/scripts/` se incluyen cada uno en un **módulo anónimo nuevo** (comparten nombres como `main` o `BANDS`) con la raíz de la aplicación como carpeta de trabajo; los de tipo `:main` leen ``N`` de `ARGS`.

## 12.2 Interfaz gráfica CImGui/ImPlot (`main_gui.jl`)

### 12.2.1 Arranque y arquitectura

`lanzar_gui.bat` ejecuta `julia +1.11 -t auto,1 --gcthreads=1 --project main_gui.jl` (un hilo interactivo para la ventana y el marcado del recolector en un solo hilo). Sin Julia instalada, `Iniciar simulador.bat` (raíz del repositorio) abre el asistente de `instalador/`, que descarga Julia portátil, prepara los entornos y lanza la GUI. `main_gui.jl` incluye `main.jl` y después, en este orden, `gui/nucleo.jl` (que debe ir primero), `gui/calculo.jl`, `gui/ajuste_fem.jl`, `gui/montecarlo.jl`, `gui/materiales.jl`, `gui/imagen.jl` y `src/absorcion_imgui.jl`.

![Figura](../assets/tecnica/fig21.svg)

*Arquitectura de la GUI: el trabajo largo nunca corre en el hilo de la ventana.*

- **Estado compartido** (`gui/nucleo.jl`): `LOG_HIST`, `STATUS`, `OCUPADO` (una sola tarea a la vez), `PAGINA`, `RES`, `COLA` (canal de clausuras que deben ejecutarse en el hilo de la GUI), `DIFERIDAS` (clausuras que esperan ``N`` fotogramas).
- **Tareas**: `tarea(f, título; hilo=true, then)` lanza `f` en otro hilo, redirige su `stdout` y su *logger* (para que `@warn`/`@error` lleguen al registro de la GUI) y, si termina bien, encola `then(valor)` en `COLA`. Con `hilo=false` corre en el hilo de la GUI (necesario si toca ventanas) tras dejar pintar el estado. **Todo lo que toque ImGui debe pasar por `COLA` o `diferir!`.**
- **Texto seguro**: `Text`, `TextWrapped`, `TextDisabled`, `TextColored` y `SetTooltip` de CImGui interpretan la cadena como formato de `printf`: un `%` imprime basura o provoca un fallo nativo. Hay que usar `texto`, `texto_ajustado`, `texto_gris`, `texto_color` y `tooltip`.
- **Registro**: se autoguarda cada pocos segundos en `Logs/_autoguardado.txt` y se guarda al cerrar; si ese fichero sobrevive, la sesión anterior murió de golpe. El `stderr` de cada sesión va a `Logs/<fecha>_stderr.txt` (se borra si queda vacío al cerrar limpio): ahí acaba el mensaje de un fallo nativo.
- **Gráficos GLMakie** en un proceso Julia aparte (`grafico_externo`): los datos se serializan a un fichero temporal y un script temporal llama a `dibujar`.
- **Persistencia**: los cálculos guardados van a `Resultados/Calculos/` en JSON (`guardar_resultado!`, `cargar_resultado`).
- **Componentes comunes** (`gui/nucleo.jl`): `cabecera_pagina` (título y etiquetas LEE/ESCRIBE), `tarjeta`, `tabla`/`fila!`/`col!`, `tabla_param`, `rejilla_bandas!`, `btn_accion` (desactivado mientras corre una tarea), `insignia`, `avisar!`, `seccion`, `spec`/`linea!` (estilos de ImPlot) e iconos `ic(:icono)` (Segoe MDL2 fusionados en la fuente).
- **Modo demostración**: `GUI_DEMO="inicio,mat:2,mc:2,calc:avanzado,opt:Parámetros,fit+log"` recorre páginas cada 10 s (con `+run` ejecuta un paso, `img:N`, `fit:<plan>`, `+fin` baja al final de la página). Se usa para las capturas de la guía y para pruebas de extremo a extremo.

### 12.2.2 Páginas

Las páginas se registran en `PAGINAS` (`gui/nucleo.jl`) con su grupo en la barra lateral (1 Datos, 2 Modelo, 3 Ajuste, 4 Validación), su función de dibujo y su inicialización. La guía de uso las recorre con capturas.

| **Página** | **Fichero** | **Contenido** |
|:--- |:--- |:--- |
| Inicio | `gui/nucleo.jl` | Los cuatro pasos del trabajo con su carpeta de resultados, estado del entorno (versión de Julia, resultados guardados) y autoguardado del registro. |
| Materiales y fichas | `gui/materiales.jl` | Edita `Datos/materiales/`: materiales del aula (``\alpha`` por octava), aulas (volumen, condiciones, ``T_{30}`` por tercio, superficies) y fichas ISO 354 con su gráfica. |
| Datos y Monte Carlo | `gui/montecarlo.jl` | Flujo principal: 1) MC del residuo del techo, 2) MC del modelo acoplado, 3) residuo en dos aulas. Complementarios: Eyring frente a Sabine, absorción del aire, MC del aire. Cada ejecución escribe `<nombre>_params.json` en `Resultados/<Script>/<nombre>_<fecha>/` y lanza el script en un proceso aparte con ese JSON; las ejecuciones anteriores se pueden recargar. |
| Imagen de la placa | `gui/imagen.jl` | Ejecuta `Imagen.jl` en su entorno como proceso hijo, muestra cada paso del etiquetador como textura OpenGL, permite inspeccionar cada hueco y reclasificar en vivo con los mismos números que el script; compara las caras ficha y aula. |
| Modelo de absorción | `src/absorcion_imgui.jl` | Vista básica o avanzada sobre los grupos de campos `*_FIELDS` de `AbsorcionCore` (visibles según la incidencia, la reacción y la doble porosidad); `compute_alpha` en segundo plano con el aire ISO; ``\alpha(f)`` y tercios; tabla por bandas; guardar y cargar en `Resultados/Calculos/`. |
| Comparar resultados | `gui/calculo.jl` | Superpone cálculos de la sesión o guardados en disco. |
| Optimizador | `gui/ajuste_fem.jl` | “Ejecutar un plan”: plan predefinido o JSON y residuo de `MonteCarloTecho`, lanzado con `lanzar_plan.jl` en un proceso aparte. “Editor de planes”: casos con cada parámetro en modo defecto/libre/fijo y su rango, modelo (reacción, perfil, ``\rho``, película, cara, acoplado), ficha (objetivos, tolerancia, pesos), aula (residuo, pesos por tercio, pico, ``\theta_{\max}``) y barridos; comprobar, guardar, guardar y ejecutar. |
| Resultados del ajuste | `gui/ajuste_fem.jl` | Casos de una carpeta `fit_results_<plan>` ordenados por pérdida, con RMSE del aula y de la ficha, pico y compatibilidad del ``T_{30}``; curvas del aula y de la ficha, parámetros, apertura en GLMakie y en el explorador. |
| Validación FEM | `gui/ajuste_fem.jl` | Plan, número de casos (`--top`), criterio (`--rank`), bandas, preajustes (Floquet, rápido, celda completa, realista con animación), opciones detalladas por grupos y opciones extra libres. Ejecuta `lanzar_fem_dir`, el ciclo ajuste ``\rightarrow`` FEM ``\rightarrow`` corrección (`lanzar_ciclo`) y las gráficas por octavas. |

*Páginas de la GUI.*
