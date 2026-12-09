# [13. Uso práctico](@id cap-cap-uso)

Todas las órdenes se ejecutan desde `SimuladorAbsorcion/`. La primera vez hay que instanciar cada entorno (`julia +1.11 --project -e "using Pkg; Pkg.instantiate()"`, y lo mismo con `--project=src/modos` en Julia 1.10 y con `--project=src/scripts/Imagenes`), o usar el asistente `Iniciar simulador.bat`, que lo hace solo.

## 13.1 Aplicación

```bash
julia +1.11 -t auto,1 --gcthreads=1 --project main_gui.jl    # GUI (o lanzar_gui.bat)
julia +1.11 -t auto --project main.jl                        # menu de terminal
```

## 13.2 Datos y Monte Carlo

Los scripts de `src/scripts/` leen un JSON de parámetros. La GUI lo escribe en la carpeta de cada ejecución (`<nombre>_params.json`); para lanzarlos a mano basta con reutilizar uno de esos ficheros:

```bash
julia +1.11 -t auto --project src/scripts/mc_residuo_016.jl Resultados/MonteCarloTecho/<carpeta>/<nombre>_params.json
julia +1.11 -t auto --project src/scripts/mc_acoplado.jl <params.json>            # o MC_AJUSTE, MC_CASO, ...
cd src/scripts/Imagenes && julia +1.11 --project=. Imagen.jl foto=placa.jpg cara=ficha x_izq=61 x_der=1958
```

## 13.3 Optimizador

```bash
# supervisado (lo que usa la GUI): reanuda tras un fallo nativo
julia +1.11 --project src/lanzar_plan.jl conjunto 12
julia +1.11 --project src/lanzar_plan.jl geometria 12

# script directo (salida en ./fit_results_<plan>)
RUN=conjunto CJ_CARA=areas CJ_NS=12 julia +1.11 -t 12 --project src/fit_joint_v12.jl
RUN=geometria GE_DA=0.86,0.90 GE_FV=0.25,0.35 julia +1.11 -t 12 --project src/fit_joint_v12.jl
RUN=autotest julia +1.11 -t 8 --project src/fit_joint_v12.jl
```

## 13.4 FEM

```bash
julia +1.10 --project=src/modos -t 12 src/modos/fem.jl --selftest
julia +1.10 --project=src/modos -t 12 src/modos/fem.jl --fit geometria --top 3 \
      --Lp 0.4 --mirror --rad floquet --paris --bandas 125,250,500,1000
julia +1.10 --project=src/modos -t 12 src/modos/fem.jl --fit <dir> --caso "f2=0.3" --anim --meshpng
julia +1.10 --project=src/modos src/modos/fem_octavas.jl <dir>
```

## 13.5 Documentación

```bash
julia +1.11 --project=docs -e "using Pkg; Pkg.instantiate()"   # la primera vez
julia +1.11 --project=docs docs/make.jl                        # escribe docs/build/
```

`docs/build/index.html` se abre directamente en el navegador. En GitHub, el flujo `.github/workflows/docs.yml` construye y publica la web en GitHub Pages en cada cambio de `main`.

## 13.6 Flujo recomendado

![Figura](../assets/diagramas/flujo_uso.svg)

*Figura 13.1. Flujo recomendado, de la medida del aula a la comprobación en otra aula. Cada paso se detalla a continuación.*

1. **Residuo**: página “Datos y Monte Carlo” ``\rightarrow`` paso 1, MC del residuo (Fitzroy–Kuttruff, ``T_{30}`` por posición, ``N\approx10^4``). Los CSV quedan en `Resultados/MonteCarloTecho/<carpeta>/`.
2. **Ajuste**: plan `:conjunto` (cara por áreas, Paris). En el informe se revisan la ficha (6/6 bandas dentro), el residuo normalizado (``|r|\le1``), los parámetros pegados al límite y los arranques equivalentes.
3. **Geometría**: plan `:geometria`, que arranca del mejor `:conjunto`.
4. **FEM**: los 3 mejores casos con el preajuste “Celda completa” (`--mirror --rad floquet`), `--Lp 0.4 --paris` en “Opciones extra” y `--bandas 125,250,500,1000`. Si la tabla de validación da ``|\mathrm{dif}|>0{,}06``, se sube la resolución del modelo rápido (`CC_FAST_M/N`, `FIT_PNPAN`) o se usa el ciclo de corrección.
5. **Incertidumbre del modelo**: paso 2 de “Datos y Monte Carlo” (`mc_acoplado.jl`) sobre el caso elegido.
6. **Transferibilidad**: paso 3 (residuo en dos aulas) y `validacion013/validacion_013_techo.jl` y `comparar_residuos_013_016.jl` con `FIT_DIR`/`FIT_CASO` del caso elegido.

## 13.7 Ampliar el código

- **Nuevo parámetro del ajuste**: se añade al final de `PSPACE` (las constantes de índice dependen de la posición), se usa en `predict` y, si debe salir en los CSV, en `par` de `report`. Los planes JSON lo aceptan por su nombre automáticamente (`PNAME`).
- **Nuevo plan**: bloque `if run == :nombre` en `make_configs` con `mkcfg`/`acop_cfg`, y el símbolo en `Ajuste.PLANES` (y en `PLANES_FEM` si genera entrada del FEM).
- **Nuevo modelo de cara**: un tipo con método `film_impedance(Rf, ms, ω, film::Tipo)`; todo lo demás (columnas, capa exacta, `_layer.csv`, FEM) lo hereda.
- **Nueva opción del menú de terminal**: cargar con `cargar` y llamar con `llamar`/`Base.invokelatest`.
- **Nueva página de la GUI**: una entrada en `PAGINAS` y los componentes de `gui/nucleo.jl`; el trabajo largo con `tarea` y todo lo que toque ImGui a través de `COLA`/`diferir!`.
- `fit_joint_v12.jl` se carga en `Ajuste` como texto quitando con expresiones regulares sus líneas autónomas (`const MAIN_SCRIPT`, el `include`, `const S = ...`, `results = run_all(RUN)`, `const OUT_DIR`): hay que conservar su forma exacta.
- Identificadores, comentarios y textos de la interfaz en español, con caracteres de un teclado español (sin letras griegas en los identificadores).
