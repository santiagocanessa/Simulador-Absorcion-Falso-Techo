# [9. Optimizador conjunto (`fit_joint_v12.jl`)](@id cap-cap-fit)

## 9.1 Planteamiento

Se busca un único material poroso (y unas caras) que reproduzca a la vez:

1. **la ficha** del fabricante: ``\alpha`` por octavas (125–4000 Hz) del ensayo ISO 354 en cámara reverberante, con un plenum vacío de profundidad conocida (montaje E-xxx: 400 mm por defecto en `mkcfg`, 600 mm en los planes `:conjunto` y `:geometria`) y la cara de fábrica;
2. **el residuo del aula**: ``\alpha`` por tercios (100–5000 Hz) con su tolerancia, con el plenum real (cavidad acoplada) y la cara repintada.

| **Producto** | 125 | 250 | 500 | 1000 | 2000 | 4000 |
|:--- |:--- |:--- |:--- |:--- |:--- |:--- |
| Tatra | 0,40 | 0,35 | 0,50 | 0,70 | 0,70 | 0,75 |
| Thermatex | 0,45 | 0,40 | 0,50 | 0,70 | 0,80 | 0,75 |

*Curvas de ficha (`TARGETS`).*

## [9.2 Espacio de parámetros (`PSPACE`)](@id cap-sec-pspace)

Cada entrada es `(nombre, mín, máx, logarítmico, valor por defecto)`. Un parámetro puede estar *libre* (lo mueve el optimizador dentro de su rango), *fijo* (valor dado por el caso) o *por defecto* (columna 5).

| **#** | **Nombre** | **Rango** | **log** | **Def.** | **Significado** |
|:--- |:--- |:--- |:--- |:--- |:--- |
| 1 | `sigma` | ``5\cdot10^3``–``6\cdot10^4`` | sí | ``2\cdot10^4`` | resistividad [N s m``^{-4}``] |
| 2 | `phi` | 0,50–0,96 |  | 0,92 | porosidad |
| 3 | `alpha` | 1,0–1,6 |  | 1,2 | tortuosidad ``\alpha_\infty`` |
| 4 | `cL` | 0,6–2,0 | sí | 1,1 | ``\Lambda=c_L\sqrt{8\eta\alpha_\infty/(\sigma\phi)}`` |
| 5 | `rL` | 1,0–3,0 |  | 2,0 | ``\Lambda'/\Lambda`` |
| 6 | `rK` | 1,0–6,0 |  | 2,0 | ``k_0'\sigma/\eta`` |
| 7 | `Rf` | 0–800 |  | 0 | película del aula (o ``\Delta R_f``) [Rayl] |
| 8–10 | `th0`, `sth`, `thmin` | 35–60, 8–25, 10–35 |  | 45, 16, 30 | peso angular [``^\circ``] |
| 11 | `ms` | 0–0,30 |  | 0,09 | película del aula (o ``\Delta m_s``) [kg/m``^2``] |
| 12 | `dA` | 0,70–0,90 |  | 0,80 | profundidad máxima [m] |
| 13 | `f2` | 0–0,8 |  | 0 | fracción de transición |
| 14 | `d2` | 0,40–0,50 |  | 0,45 | profundidad común [m] |
| 15 | `E` | ``5\cdot10^6``–``5\cdot10^8`` | sí | ``2\cdot10^7`` | Young [Pa] |
| 16 | `fv` | 0–0,7 |  | 0 | fracción bajo nervio |
| 17 | `dloss` | 0–0,15 |  | 0 | pérdidas del plenum del aula |
| 18 | `Lp` | 0,30–0,60 |  | 0,40 | semiperiodo de celda [m] |
| 19–21 | `Rc`, `mc`, `wn` |  |  | 0 | nervio compartido |
| 22–24 | `PA`, `Re`, `me` |  |  | 0 | fugas de borde |
| 25–26 | `Rf_fab`, `ms_fab` | 0–5000, 0–0,40 |  | 0 | cara de fábrica (película) |
| 27 | `tau_f` | 0,02–0,60 |  | 0,20 | fracción abierta |
| 28 | `b_f` | ``5\,\mu``m–1 mm | sí | ``50\,\mu``m | anchura de rendija |
| 29 | `m_f` | 0,02–0,80 |  | 0,15 | masa de la piel [kg/m``^2``] |
| 30 | `t_f` | 0,5–5 mm |  | 2 mm | profundidad de rendija |
| 31 | `k_tau` | 0,02–1 |  | 1 | rendijas abiertas tras repintar |
| 32 | `k_b` | 0,2–1 |  | 1 | estrechamiento por la repintura |
| 33 | `dm` | 0–0,40 |  | 0 | masa añadida por la repintura [kg/m``^2``] |

*Parámetros del optimizador. Los rangos son los de `PSPACE`; cada caso los sustituye con sus `bounds`.*

### 9.2.1 Transformación a variables sin restricciones (`make_p`)

Nelder–Mead trabaja en ``\mathbf u\in\mathbb R^{n_f}`` sin límites. Cada parámetro libre ``i`` con rango ``[l_i,u_i]`` (el del caso, `rng(i)`) se obtiene con una logística:

```math
s=\frac1{1+e^{-\operatorname{clamp}(u,\,-12,\,12)}},\qquad
	p_i=\begin{cases}\exp\bigl(\ln l_i+s(\ln u_i-\ln l_i)\bigr) & \text{logarítmico},\\ l_i+s(u_i-l_i) & \text{lineal},\end{cases}
```

así que ``u=0`` es el centro del rango (geométrico si es logarítmico) y el parámetro nunca se sale de él. `u_de_valor` es la inversa (recortando ``s`` a ``[10^{-4},1-10^{-4}]``) y sirve para arrancar desde un punto dado. Los parámetros fijos y por defecto se rellenan antes; el vector completo es una `SVector{33}`.

## [9.3 Predicción (`predict`)](@id cap-sec-predict)

![Figura](../assets/diagramas/predict.svg)

*Flujo de `predict`. Solo se construye el `bulk` que se va a usar (`need_a`, `need_f`).*

- **Ficha**: ``\bar\alpha_{\mathrm P}`` de la losa de Biot (con ``E``) sobre plenum continuo de `opts.d_ficha`, reacción extendida, cara de fábrica (`pelicula_ficha`), aire ISO. El promedio de Paris de la ficha usa la regla del trapecio con paso de 2° hasta 78° (`alpha_diffuse(...; dtheta_deg = 2.0)`).
- **Aula acoplada**: la capa exacta (o la losa de Biot con `FRAME=biot`) sobre la caché de la cavidad del caso, que se construye una sola vez por caso en `setup_case` porque la geometría (`dA`, `d2`, `fv`, `f2`, `Lp`, ``\theta_{\min}``, ``\delta``, `Ext`) es fija. El objetivo es Paris (`obj=:paris`, `qparis`) o el ponderado por ángulos para cada aula de `ROOMS` (`qweighted`).
- **Aula en columnas**: mezcla (6.12) de `alpha_weighted` (o `alpha_diffuse` si el objetivo es Paris) con la reacción del caso.
- Con `extra=true` (informe) se añaden: el modelo ponderado aunque el objetivo sea Paris (columna “peq.”), Paris, incidencia normal, el modelo de columnas con los mismos parámetros (`:aula_local`, para ver cuánto aporta el acoplamiento) y la incidencia normal de Biot por octavas (`:normal_biot`).

## [9.4 Función de pérdida](@id cap-sec-loss)

### 9.4.1 Ficha

Con las curvas objetivo seleccionadas (`set_ficha!`: media, mínimo y máximo de los productos) y una tolerancia relativa ``t_F`` (`TOL_FICHA`):

```math
[\ell_b,u_b]=\begin{cases}[\min_b(1-t_F),\ \max_b(1+t_F)] & \text{envolvente (varios productos)},\\ [\bar T_b(1-t_F),\ \bar T_b(1+t_F)] & \text{un producto},\end{cases}
```

```math
\mathcal L_F=\frac{\sum_b w^F_b\Bigl(\dfrac{\alpha^F_b-c_b}{e_b}\Bigr)^2}{\sum_bw^F_b},
```

con ``c_b=(\ell_b+u_b)/2`` y ``e_b=\max\bigl((u_b-\ell_b)/2,\ 0{,}05\bigr)``. Los planes actuales usan un solo producto con ``t_F=0{,}07`` (las fichas se publican redondeadas a 0,05).

### 9.4.2 Aula

Con el residuo ``r_i``, su tolerancia ``\Delta_i`` y los controles del caso:

```math
\begin{align*}
\text{objetivo:}\quad& \hat r_i=r_i+s_{\mathrm{shift}}\Delta_i-\delta^{\mathrm{FEM}}_i,\qquad
	\text{tolerancia:}\quad \hat\Delta_i=\Delta_i\cdot t_{\mathrm{esc}}\cdot t_i,\\
	\mathcal L_A&=\frac{\sum_iw_i\,\bigl((\alpha_i-\hat r_i)/\hat\Delta_i\bigr)^2}{\sum_iw_i}
	+\lambda_{\mathrm{pk}}\Bigl(\frac{e_{\mathrm{pk}}}{0{,}05}\Bigr)^2
	+\lambda_{\mathrm{val}}\Bigl(\frac{e_{\mathrm{val}}}{0{,}05}\Bigr)^2
	+\lambda_{\mathrm{forma}}\,\mathcal L_{\mathrm{forma}},
\end{align*}
```

donde ``s_{\mathrm{shift}}`` (`RES_SHIFT`) desplaza el residuo hacia p05/p95, ``t_{\mathrm{esc}}`` (`TOL_SCALE`) y ``t_i`` (`TOL_VEC`) escalan la tolerancia, y ``\delta^{\mathrm{FEM}}`` es la corrección del ciclo ajuste–FEM (sección [9.10.4](@ref cap-sec-ciclo)). Las penalizaciones son:

- **Pico del ``T_{30}``** (`PK_REG`): el máximo del residuo medido está entre 500 y 630 Hz. Con ``\mathcal I_{\mathrm{in}}`` los tercios de la ventana y ``\mathcal I_{\mathrm{out}}`` los de 250–2000 Hz fuera de ella,
  ``e_{\mathrm{pk}}=\max\bigl(0,\ \max_{\mathcal I_{\mathrm{out}}}\alpha+0{,}03-\max_{\mathcal I_{\mathrm{in}}}\alpha\bigr)``.
- **Valle a 2 kHz** (`VAL_REG`): profundidad ``v=\min(\alpha_{1600},\alpha_{2500})-\alpha_{2000}``, ``e_{\mathrm{val}}=\max(0,\ 0{,}02-v)``. En los planes actuales vale 0 (el valle del residuo, ``\sim0{,}02``, es menor que su tolerancia).
- **Forma** (`SHAPE_REG`): compara las pendientes entre tercios consecutivos,
  ``\mathcal L_{\mathrm{forma}}=\frac{\sum_i\tilde w_i\bigl[((\alpha_i-\alpha_{i-1})-(\hat r_i-\hat r_{i-1}))/0{,}03\bigr]^2}{\sum_i\tilde w_i}``, ``\tilde w_i=\min(w_i,w_{i-1})``.

**Pesos por tercio**  (`W_AULA`, 100 … 5000 Hz): ``0`` en 100 Hz (bajo la frecuencia de Schroeder), ``1`` en 125–200, ``2`` en 250–500, ``1`` en 630–2000 y ``0{,}5`` en 2500–5000. La **banda crítica** (`banda_critica(430, 3000, 2, 0.5)`) multiplica el peso por 2 y la tolerancia por 0,5 en los tercios 500–2500 Hz, es decir, su contribución a la pérdida por ``\approx2/0{,}5^2=8``.

### 9.4.3 Pérdida total

```math
\boxed{\mathcal L=\frac{\sum_{s\in\text{sets}}W_s\mathcal L_s}{\sum_sW_s}+10^{-4}\,\overline{u_k^2}\Big|_{k\in\text{material}}+10^{-3}\Bigl(\frac{\max(0,\ \rho_1/(1-\phi)-2800)}{500}\Bigr)^2}
```

con ``W_{\mathrm{aula}}=1`` y ``W_{\mathrm{ficha}}`` por caso (`wset`). El segundo término es una regularización débil hacia el centro del rango de los 6 parámetros del material; el tercero penaliza densidades de fibra implícitas mayores que las de una lana mineral. Cualquier predicción no finita o excepción devuelve ``10^3`` (la primera excepción se registra una sola vez).

## 9.5 Algoritmo de ajuste (`fit`)

![Figura](../assets/diagramas/multiarranque.svg)

*Ajuste multiarranque.*

- Iteraciones: `ITERS`=1500 o ``250\,n_f`` si es mayor (en el cribado, `SCR_IT`). Límite de tiempo por optimización `TIME_LIMIT` (1800 s).
- Los puntos iniciales se generan en serie con un generador propio: el resultado es reproducible con cualquier número de hilos. Cada arranque corre en su hilo; BLAS se fija a 1 hilo.
- Un *callback* lleva las iteraciones y la mejor pérdida de cada arranque y escribe una línea de progreso cada `PROG_EVERY` segundos (con la RAM libre).
- Si no hay parámetros libres se evalúa el punto fijo.

### 9.5.1 Identificabilidad (`dispersion`)

Se consideran *equivalentes* los arranques con pérdida ``\le1{,}15\,\mathcal L^\star+10^{-4}``. Para cada parámetro libre se calcula su dispersión relativa entre ellos, ``(\max-\min)/(u_i-l_i)`` (en escala log si procede); más de 0,25 se marca “poco identificable”. El informe avisa además de los parámetros pegados al límite (``s>0{,}97`` o ``s<0{,}03``).

## 9.6 Ejecución de un plan (`run_all`)

![Figura](../assets/diagramas/plan.svg)

*Ejecución de un plan.*

- Los casos van **en serie** porque comparten estado global por caso (`setup_case` fija `PROFILE`, `FRAME_MODE`, `FILM_MODE`, residuo, tolerancias, pesos, ficha, ventana del pico, `ROOMS`, `OBJ`, `CURVE_P`, `BOUNDS`, `DELTA_FEM`, y construye `CCACHE`). El paralelismo está dentro de `fit`, en los arranques.
- Con cavidad acoplada, `dA`, `d2`, `f2`, `fv`, `thmin`, `Lp` y los parámetros de nervio y borde **deben ser fijos** (la caché depende de ellos) y el perfil debe ser `:curve`; si no, error.
- `CASO` (lista separada por `;`) restringe el plan a esos casos; `FEM_DELTA` carga una corrección del FEM.
- El cribado lo activa `SCR_IT` o, si no se da, el que propone el plan (`PLAN_CRIBADO`; `:geometria`: 120 iteraciones, pasan 4).

### 9.6.1 Reanudación tras una caída

Con `REANUDAR=1` (lo pone `lanzar_plan.jl` al relanzar) se leen `<OUT_DIR>/_reanudar/ cribado.csv` (una línea por caso cribado) y `caso_<slug>.jls` (nombre, resultado y tiempo serializados de cada caso completo), y no se repiten. Sin `REANUDAR` la carpeta se borra al empezar. `PRUEBA_CAIDA=k` simula un fallo nativo tras el caso ``k`` del cribado para probar el supervisor.

## 9.7 Informe de un caso (`report`)

1. Con cavidad acoplada, evalúa el modelo rápido (`CC_FAST`: ``M\le32``, ``N\le24``, ``n_c=24``; cuadratura `QUAD_FAST`: Paris 12 paneles, ponderada 8) y reconstruye la caché a **alta resolución** (`CC_FULL`: ``M\le52``, ``N\le36``, ``n_c=48``; `QUAD_FULL`: Paris 22 paneles). La diferencia máxima entre ambos es el error de truncación (aviso si ``>0{,}02``).
2. Desglosa la pérdida (datos, pico, valle, forma, ficha) e imprime los parámetros en unidades de la interfaz, la densidad implícita ``\rho_s=\rho_1/(1-\phi)``, las caras (con su equivalente ``R_f\,\|\,m_s``), ángulos, plenum, pérdidas, cuadratura, aires, pesos y correcciones.
3. Tablas FICHA (modelo, objetivo, rango admitido, dentro/fuera) y AULA (residuo, objetivo, peq., Paris, normal, residuo normalizado ``r=(\alpha-\hat r)/\hat\Delta``, OK por banda), RMSE, ``r_{\mathrm{RMS}}``, ``|r|_{\max}``, número de bandas con ``|r|>1``; con acoplada, el modelo de columnas con los mismos parámetros y la diferencia acoplado``-``columnas por octava.
4. Pico del modelo en 250–2000 Hz y profundidad del valle.
5. Escribe los ficheros del caso: `<slug>_tercios.csv`, `<slug>_ficha_octavas.csv`, `<slug>_layer.csv` (`export_layer`) y `<slug>_p.csv` (vector de parámetros completo, punto de partida de otros planes).

### 9.7.1 Exportación de la capa para el FEM (`export_layer`)

`<slug>_layer.csv` tiene una fila por frecuencia de 50 a 6000 Hz (paso 5 Hz):

```math
\texttt{f\_Hz, Re\_rho, Im\_rho, Re\_K, Im\_K, h\_m, Rf\_Rayl, ms\_kgm2, Re\_Zf, Im\_Zf}
```

con ``\rho=\rho_{\mathrm{eq}}``, ``K=K_e/\phi_b`` (convención de `Layer`), y ``Z_f`` *ya con su topología* (serie, paralelo o cara por áreas); ``R_f``, ``m_s`` son informativos (los equivalentes de baja frecuencia si la cara es por áreas). El FEM debe usar ``Z_f``, no reconstruirla. Como control, `layer_alpha_normal` calcula la incidencia normal de la capa exacta (ABCD (7.11) sobre ``Z_{\mathrm{cav}}=-\ii Z_0\cot(kd)``, mezclada con el perfil) y la compara con la de Biot: si difieren más de 0,05 en 250–4000 Hz, el marco elástico importa y la capa de marco rígido no es equivalente.

## 9.8 Ficheros de salida de un plan

En `OUT_DIR` = `Resultados/Optimizador/ajustes/fit_results_<plan>/` (vía `Ajuste`) o `fit_results_<plan><OUT_SUFFIX>/` (script directo):

| **Fichero** | **Contenido** |
|:--- |:--- |
| `resumen_ajustes.csv` | Una fila por caso: reacción, nº libres, RMSE ficha/aula, pérdida, ``m_s``, ``\phi``, geometría, ``\delta``, pico, T30 ok, arranques equivalentes, error por octava del aula y de la ficha. |
| `parametros_ajustes.csv` | Todos los parámetros y diagnósticos (`par`) de cada caso y su tiempo. |
| `bandas_detalle.csv` | Caso ``\times`` tercio: objetivo, tolerancia, pesos, aula (pond., peq., Paris, normal), error, ``r``, ok, ficha (modelo, objetivo, rango, dentro). |
| `dispersion_arranques.csv` | Caso ``\times`` parámetro libre: mín, máx, rango, dispersión, poco identificable. |
| `fem_entrada.csv` | Entrada de `fem.jl --fit`: geometría, perfil, ``m_s``, ``R_f``, ``\rho_0``, ``c_0``, ``h``, `zs_file` (= `<slug>_layer.csv`), ángulos, `dloss`, `modelo_losa`. |
| `<slug>_tercios.csv` | `fc_Hz, residuo_objetivo, residuo_modelo, aula_peq, aula_paris, aula_normal, peso_aula`. |
| `<slug>_ficha_octavas.csv` | `fc_Hz, ficha_modelo, ficha_objetivo`. |
| `<slug>_layer.csv, <slug>_p.csv` | Capa para el FEM; vector de parámetros. |
| `cribado.csv, _reanudar/` | Resultado del cribado; estado para reanudar. |
| `plan.json` | Copia del plan JSON usado (solo planes JSON). |
| `fit_carpetas.csv` | Índice `slug, carpeta, caso` de las copias en `Resultados/Fit`. |

*Salidas del optimizador.*

## [9.9 Planes predefinidos](@id cap-sec-planes)

| **Plan** | **Qué hace** |
|:--- |:--- |
| `:conjunto` | **Plan físico principal.** Una placa con dos estados de cara: ficha (E-600, Tatra, cara de fábrica) y aula acoplada (geometría ``(0{,}760;0{,}497;0{,}35;0{,}30)``, cara repintada), mismo material. Cara por áreas por defecto (`CJ_CARA`=`areas`: libres ``\tau,b,m,k_\tau,\Delta m``; ``t=2`` mm fijo o libre con `CJ_TF=libre`; ``k_b`` libre con `CJ_ESTRECHA=1`) o película (`pelicula`: ``R_{f,\mathrm{fab}},m_{s,\mathrm{fab}},\Delta R_f,\Delta m_s``). Material y ``E`` libres en caja amplia, objetivo Paris, peso de la ficha 1, tolerancia 7 %, ``\delta=0{,}005``. Variables `CJ_D`, `CJ_PROD`, `CJ_NS`, `CJ_WFICHA`, `CJ_TOL`, `CJ_OBJ`, `CJ_FRAME`. |
| `:geometria` | Barrido de la forma del plenum (``d_A``, ``d_2``, ``f_v``, ``f_2`` con ``f_v+f_2\le0{,}85``, ``L_p``, ``p``) con el modelo de `:conjunto` (cara por áreas, Paris). Cada geometría arranca **alrededor** del mejor `:conjunto` (`start`; `GE_DESDE` o el último `_p.csv` con “cara\_areas” de `fit_results_conjunto`, o valores del 20-11-2026 escritos en el código). Cribado propio (120 iteraciones, pasan 4). `GE_DA`, `GE_D2`, `GE_FV`, `GE_F2`, `GE_LP`, `GE_P`, `GE_FMAX`, `GE_NS`, `GE_SCR_IT`, `GE_MAX`. |
| `:ficha` | Solo la ficha: qué material y qué montaje E-xxx la reproducen. Un caso por producto, espesor y plenum (`FI_D` = 0,2…0,8 m, `FI_PROD`, `FI_H`, `FI_TOL`, `FI_NS`). |
| `:pelicula` | Película permeable (paralelo) frente a estanca (serie) con material en rango de lana mineral: “paralelo ficha+aula”, “paralelo solo aula”, “serie ficha+aula”. Objetivo Paris por defecto (`PL_OBJ`). `PL_NS`, `PL_WFICHA`, `PL_FRAME`, `PL_VAL`. |
| `:hipotesis` | Secuencia celda ``\rightarrow`` nervio ``\rightarrow`` borde con geometría y material acotado: H0, ``L_p`` (`HIP_LP`), nervio ``R_c,m_c,w_n``, borde ``P_A,R_e,m_e``. |
| `:acoplado` | Rejilla de geometría acoplada (``d_A,d_2,f_v,f_2,\delta,m_s`` con `AC_*`), barrido opcional de parámetros del material (`AC_SIGMA`, `AC_PHI`…), penalizaciones de pico/valle/forma. |
| `:ancho` | Opción 2 (ficha como regularizador con peso bajo, caja amplia) y opción 3 (solo aula, material físico, superficie libre) con marco rígido y de Biot (`MR_*`). |
| `:geofija, :acoplado500, :casobueno` | Geometría fija con banda crítica; plenum plano de 500 mm; caso único “GM” de material fijo. |
| `:f2grid, :f2free, :ident, :diag, :semillas, :pk, :sets, :plenumaula, :angulos, :relajado, :tol, :perfil, :soloaula` | Planes de estudio antiguos con modelo de columnas (rejillas de ``f_2,f_v``, identificabilidad, diagnósticos de residuo p05/p95, semillas, peso del pico, conjuntos, plenum de la ficha, ángulos libres, rangos relajados, tolerancia, forma del perfil, solo aula). |
| `:todo, :todo2` | `:ident`+`:diag`; todos los planes antiguos. |
| `:autotest` | Autotest del solver (sección [11.1](@ref cap-sec-autotest)). |

*Planes del optimizador (`make_configs`).*

`expandir` interpreta las listas de las variables de entorno: valores sueltos separados por comas, `a:b:paso`, `lin:a:b:n` y `log:a:b:n`.

## 9.10 Envoltorio `Ajuste` (`ajuste.jl`)

### 9.10.1 Carga del script como texto

`fit_joint_v12.jl` es un script autónomo; para usarlo desde la aplicación `_cargar_fit` lo lee como texto, **elimina con expresiones regulares** sus líneas autónomas y lo evalúa dentro del módulo `Ajuste` con `include_string`:

| **Línea del script** | **Tratamiento** |
|:--- |:--- |
| `const MAIN_SCRIPT = \dots` | se elimina |
| `include(joinpath(@__DIR__, MAIN_SCRIPT))` | se elimina (`AbsorcionCore` ya está cargado en `Main`) |
| `const S = AbsorcionCore` | se elimina (`Ajuste` define `S`) |
| `results = run_all(RUN)` | se elimina |
| `RUN == :autotest && include\dots` | se elimina (`Ajuste` incluye `autotest_fit.jl` aparte) |
| `const OUT_DIR = \dots` | se sustituye por una variable no constante |

*Líneas que `_cargar_fit` modifica.*

!!! warning "Al editar `fit_joint_v12.jl`"
    Conserva la forma exacta de esas líneas (al principio de línea, mismo texto) o el envoltorio dejará de funcionar.

### 9.10.2 Planes JSON

Un plan JSON en `Resultados/Optimizador/planes/<nombre>.json` tiene `casos` (y opcionalmente `global`). Cada caso se fusiona recursivamente sobre `CASO_DEF` (y `global`); `objetivos` y `barrido` se reemplazan enteros:

```bash
{ "nombre": "caso", "libres": ["sigma","phi"], "fijos": {"f2": 0.3},
  "rangos": {"sigma": [5e3, 6e4]}, "rangos_base": "phys",
  "conjuntos": ["ficha","aula"], "arranques": 12, "semilla": 1,
  "acoplado": false, "reaccion": "cavity_local", "perfil": "curve", "curva_p": 2,
  "rho_mode": "acoplada", "espesor_fibra_mm": 15,
  "pelicula": "serie", "aula_sobre_ficha": false, "cara": "pelicula",
  "ficha": { "plenum_mm": 400, "borde": 0, "tol": 0.2, "envolvente": true,
             "peso_conjunto": 0.25, "pesos_banda": [1,1,1,1,1,1],
             "objetivos": {"Tatra": [...], "Thermatex": [...]} },
  "aula":  { "residuo": {"carpeta": "", "modo_tol": "ic90", "columna": "eyring"},
             "desplazamiento": 0, "escala_tol": 1, "pesos_banda": [...],
             "pico_reg": 0.3, "pico_ventana_hz": [500, 630],
             "thmax": {"small": 53, "large": 68} },
  "barrido": { "fijos.f2": [0, 0.15, 0.3], "ficha.plenum_mm": [400, 600] } }
```

`rangos_base` elige el diccionario de rangos de partida (`phys`, `relax`, `libre`, `ancho`, `cajaA`–`cajaD`, `fv_libre`, `f2fv`, `perf`, `pspace`). El `barrido` es el producto cartesiano de listas sobre rutas con puntos (`"aula.pico_ventana_hz.1"` indexa listas); se descartan combinaciones con ``f_2+f_v>0{,}95`` o ``d_2>d_A`` y cada caso recibe un sufijo con los valores. `caso_a_cfg` valida (parámetros conocidos, rangos logarítmicos positivos, conjuntos, pesos, geometría fija si es acoplado) y construye la tupla de `mkcfg`.

### 9.10.3 Funciones públicas

| **Función** | **Qué hace** |
|:--- |:--- |
| `lanzar(plan; dir)` | Ejecuta un plan predefinido o JSON (lo valida antes de crear carpetas y copia `plan.json`); `:acoplado` sin `GEOM` usa `GEOMS_ACOPLADO`. Después `guardar_fit`. |
| `guardar_fit` | Copia cada caso a `Resultados/Fit/fit-<slug>-<fecha>/`: CSV del caso, `parametros.csv`, `bandas.csv`, `dispersion.csv`, `plan.json`; escribe `fit_carpetas.csv`. |
| `fem_listo(dir)` | ¿Hay `fem_entrada.csv` y algún `_layer.csv`? |
| `lanzar_fem_dir(dir; top, rank, bandas, todas, fmax, hilos, extra)` | Lanza `src/modos/fem.jl --fit` en Julia 1.10 (proceso aparte; bandas por defecto `250,500`). Añade `--mirror` y `--rad floquet` solo si `_plan_acoplado` lo detecta: un `plan.json` con algún caso acoplado o, sin él, un nombre de carpeta que contenga `acoplado`, `ancho` o `casobueno`. Para `conjunto` y `geometria` hay que pasarlos en `extra` (en la GUI, preajuste “Celda completa”), igual que `--Lp 0.4`. Al terminar copia los resultados FEM a la carpeta `Fit` de cada caso (`copiar_fem_a_fit`). |
| `lanzar_octavas(dir)` | Ejecuta `fem_octavas.jl` sobre la carpeta. |
| `lanzar_ciclo(plan; \dots)` | Ciclo ajuste ``\rightarrow`` FEM ``\rightarrow`` corrección ``\rightarrow`` reajuste (sección [9.10.4](@ref cap-sec-ciclo)). |
| `_fem_julia()` | Busca Julia 1.10: `FEM_JULIA_EXE`; juliaup (`~/.julia/ juliaup/ julia-1.10*`); `%LOCALAPPDATA%/ Programs/ Julia-1.10*`; `cmd /c julia +1.10`. Canal con `FEM_JULIA_CHANNEL`. |
| `residuos_disponibles, leer_residuo` | Carpetas de `MonteCarloTecho` con CSV de resumen y lectura de un residuo por octavas para los planes JSON. |

*API del módulo `Ajuste`.*

### [9.10.4 Ciclo ajuste–FEM (`lanzar_ciclo`)](@id cap-sec-ciclo)

![Figura](../assets/diagramas/ciclo_fem.svg)

*Ciclo de corrección con el FEM.*

`set_fem_delta!` lee la columna `delta_total` (o `delta_fem` en ficheros antiguos) de `fem/fem_delta.csv`, ignora las bandas parciales y la aplica multiplicada por `amort` a los 3 tercios de cada octava. Con cavidad acoplada, ``\delta_{\mathrm{total}}=\alpha_{\mathrm{FEM}}-\alpha_{\mathrm{ajuste}}`` es el error del modelo rápido frente al FEM; restarlo del objetivo hace que el modelo rápido apunte a lo que, según el FEM, reproduce el residuo.

## 9.11 Lanzador supervisado (`lanzar_plan.jl`)

![Figura](../assets/diagramas/supervisor.svg)

*Supervisor de planes. En Windows un fallo nativo también sale con código 1: se distingue por el texto de la salida.*

Es lo que usa la GUI al pulsar “Lanzar plan”: si el trabajador muere por el fallo del recolector de memoria, la GUI sigue viva y el plan continúa donde se quedó. Las variables de entorno del plan (`GE_*`, `CJ_*`, `SCR_*`…) se heredan.

## 9.12 Variables de entorno del optimizador

| **Variable** | **Defecto** | **Efecto** |
|:--- |:--- |:--- |
| `RUN` | f2grid | Plan a ejecutar (script directo). |
| `NSTARTS` | 12 | Arranques por defecto. |
| `TIME_LIMIT` | 1800 | Segundos por optimización de Nelder–Mead. |
| `PROG_EVERY` | 30 | Segundos entre líneas de progreso. |
| `OUT_SUFFIX` |  | Sufijo de la carpeta de salida. |
| `SCR_IT, SCR_NS, SCR_TOL, SCR_REF, SCR_MAX` | 0, hilos, 0,25, 0, 8 | Cribado: iteraciones, arranques, tolerancia relativa, referencia fija, tope de casos. |
| `START_SPREAD` | 0,6 | Dispersión de los arranques alrededor de `start`. |
| `FRAME` | rigido | Losa del aula acoplada: `rigido` (capa exacta) o `biot`. |
| `FILM` | serie | Topología por defecto de la película del aula. |
| `FIT_RULE` | gauss | Cuadratura del aula acoplada (`gauss`/`trapecio`). |
| `FIT_PNPAN, FIT_WNPAN, FULL_PNPAN` | 12, 8, 22 | Paneles de Gauss (Paris, ponderada; Paris del informe). |
| `CC_FAST_M/N, CC_FULL_M/N` | 32/24, 52/36 | Topes modales del ajuste y del informe. |
| `LP_CELDA` | 0,4 | Semiperiodo de celda por defecto [m]. |
| `POOL_MAX` | 2 | Tamaño del pool de cachés. |
| `MC_ROOT, MC_DIR` |  | Raíz y carpeta concreta del residuo. |
| `FEM_DELTA, CASO` |  | Corrección FEM a aplicar; casos a ejecutar (separados por `;`). |
| `REANUDAR, PRUEBA_CAIDA` | 0 | Reanudación; simulación de caída. |
| `GEOM` |  | Geometrías `dA,d2,fv,f2;\dots` de los planes que la usan. |
| `CJ_*, GE_*, FI_*, PL_*, AC_*, MR_*, HIP_*, PG_*, GF_*` |  | Parámetros de cada plan (sección [9.9](@ref cap-sec-planes)). |

*Variables de entorno de `fit_joint_v12.jl`.*
