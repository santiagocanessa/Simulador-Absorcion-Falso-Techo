# [10. Modelo de elementos finitos (`src/modos/`)](@id cap-cap-fem)

## 10.1 Papel del FEM

El FEM resuelve el plenum con la ecuación de Helmholtz completa en una malla 2D que sigue el perfil del fondo, sin las hipótesis de `CavAc` (rebanadas escalonadas, truncación modal). Con la misma entrada coincide con `CavAc` dentro de ``\pm0{,}005`` y es la **verificación independiente del optimizador**: se le pasa un caso ajustado (`--fit`) y se compara su ``\alpha`` con el del modelo rápido banda a banda. Corre en Julia 1.10 con Gridap y Gmsh, siempre en un proceso aparte.

![Figura](../assets/diagramas/fem_jl.svg)

*Flujo de `fem.jl`. Sin `--fit` se ejecuta un único `run_case` con los parámetros de la línea de órdenes; `--meshpng`/`--anim` solos generan solo gráficos.*

## 10.2 Dominio y malla

`bottom_profile` genera el fondo de la semicelda ``x\in[0,L_p]``: un tramo a ``d_2`` de longitud ``f_vL_p`` (bajo el nervio, en el borde de la celda), la transición ``d(s)`` de (6.8) con `n_curve` segmentos a lo largo de ``f_2L_p`` y el tramo a ``d_A`` hasta ``L_p``. Con `--mirror` se añade la imagen especular respecto a ``x=L_p``: celda completa ``2L_p`` con el nervio en los dos bordes y la clave en el centro, la misma geometría que `CavAc`. `build_mesh` escribe `plenum.geo` y lo malla con Gmsh (algoritmo 6, tamaño máximo ``h`` = `mesh_h`, mínimo ``h/4``). Grupos físicos:

| **Etiqueta** | **Tag** | **Contorno** |
|:--- |:--- |:--- |
| `panel` | 1 | techo cubierto por la losa (``x_0\le x\le x_0+\ell``) |
| `libre` | 5 | techo fuera del panel (rígido o capa local, `--outside`) |
| `rigido` | 2 | fondo y pared derecha |
| `simetria` | 3 | pared izquierda |
| `aire` | 4 | superficie del plenum |

Con `--mirror` las dos paredes laterales se mallan con el mismo número de divisiones (`Transfinite Curve`) para que sus nodos coincidan y se pueda imponer Bloch.

## 10.3 Formulación débil

En el plenum ``\Omega`` se resuelve ``\nabla^2p+k_c^2p=0`` con ``k_c=k(1-\ii\delta)``. Con elementos de Lagrange de orden `order` (2 por defecto):

```math
K_{ij}=\int_\Omega\nabla\varphi_i\cdot\nabla\varphi_j,\qquad M_{ij}=\int_\Omega\varphi_i\varphi_j,\qquad (B_p)_{ij}=\int_{\Gamma_p}\varphi_i\varphi_j,\qquad (B_f)_{ij}=\int_{\Gamma_f}\varphi_i\varphi_j .
```

Las paredes rígidas son condiciones naturales. En el techo, si ``\mathbf w`` es el vector de carga de la velocidad que entra en la cavidad (integrada contra las funciones de forma), Euler da

```math
\boxed{\bigl(K-k_c^2M\bigr)\mathbf p=\ii\omega\rho_0\,\mathbf w .}
```

Toda la física de la losa y del aula está en cómo se relaciona ``\mathbf w`` con la presión de la cavidad en el techo, ``\hat{\mathbf p}``.

### 10.3.1 Losa local: salto de impedancia

Con la losa como impedancia en serie ``Z_s=(P-p)/v`` (convención: ``P`` presión del lado del aula, ``v`` hacia la cavidad):

```math
\mathbf w=T\boldsymbol\Delta,\qquad \boldsymbol\Delta=\mathbf P-\hat{\mathbf p},\qquad
	T=\begin{cases}B_p/Z_s & \text{capa local},\\ \ii\omega\,C\Lambda^{-1}C^T & \text{placa (\opt{plate})},\end{cases}
```

más ``B_f/Z_s`` si `--outside local`. ``Z_s(f)`` es `Rf + i``\omega``·ms` o se interpola linealmente de una tabla (sin extrapolar fuera de ella).

### 10.3.2 Sin radiación (`--rad none`)

La presión del aula se impone, ``\mathbf P=\mathbf P_b=e^{-\ii k\sin\theta\,x}``, y el sistema es ``(K-k_c^2M+\ii\omega\rho_0T)\mathbf p=\ii\omega\rho_0T\mathbf P_b`` (una sola factorización LU para todos los ángulos). Con ``V_0`` el armónico 0 de la velocidad y ``Z_{\mathrm{in}}=1/V_0``, ``\zeta=Z_{\mathrm{in}}\cos\theta``,

```math
\alpha=\frac{4\RE(\zeta)Z_0}{|\zeta+Z_0|^2}.
```

No hay radiación al aula: los picos de cavidad quedan sin amortiguar. Sirve para las pruebas.

### 10.3.3 Radiación de Floquet (`--rad floquet`)

El aula es un semiespacio periódico. La presión del aula en el techo es la presión bloqueada (doble de la incidente) menos la radiada por la velocidad del techo:

```math
\mathbf P=\mathbf P_b-G_p\mathbf w,\qquad \mathbf P_b=2\,e^{-\ii k\sin\theta\,x},\qquad
	G_p=\mathcal D\,\frac{F_0\,\diag(Z_m)\,F_0^H}{L}\,\mathcal D^H,
```

con ``F_0=\bigl[e^{-\ii\frac{2\pi}{L}x_im}\bigr]``, ``\mathcal D=\diag(e^{-\ii k\sin\theta\,x_i})`` y ``Z_m=\omega\rho_0/k_{ym}`` (`radiation_op`; si ``k_{ym}^2`` es casi nulo se usa un suelo ``10^{-9}k^2``). Sustituyendo ``\boldsymbol\Delta=\mathbf P-\hat{\mathbf p}``:

```math
(I+G_pT)\boldsymbol\Delta=\mathbf P_b-\hat{\mathbf p}\ \Rightarrow\ \mathbf w=T_{\mathrm{ef}}(\mathbf P_b-\hat{\mathbf p}),\qquad T_{\mathrm{ef}}=T\,(I+G_pT)^{-1},
```

y el sistema es ``(K-k_c^2M+\ii\omega\rho_0T_{\mathrm{ef}})\mathbf p=\ii\omega\rho_0T_{\mathrm{ef}}\mathbf P_b``. La absorción se calcula de dos formas que deben coincidir (balance de energía, autotest [3]):

```math
\alpha=\frac{Z_0}{L\cos\theta}\RE\sum_i\hat P_i\overline{w_i},\qquad
	\alpha_R=1-\sum_{m\ \mathrm{prop.}}\frac{|R_m|^2\RE k_{ym}}{k\cos\theta},\quad R_m=P_m-\delta_{m0},\ P_m=2\delta_{m0}-Z_mV_m .
```

### 10.3.4 Celda completa y condición de Bloch (`--mirror`)

Las paredes laterales de la celda ``2L_p`` se ligan con ``p(2L_p,y)=e^{-\ii k\sin\theta\cdot2L_p}\,p(0,y)``. `bloch_T` construye ``T_b`` tal que ``\mathbf p=T_b\mathbf q`` (los grados de libertad de la derecha son esclavos de los de la izquierda con esa fase) y se resuelve ``T_b^HAT_b\,\mathbf q=T_b^H\mathbf b``. Requiere Floquet.

### [10.3.5 Capa exacta armónico a armónico (`solve_frequency_capa`)](@id cap-sec-fem-capa)

Con un `_layer.csv`, Floquet, sin placa y con la losa en toda la celda, el FEM usa **la misma capa exacta** que `CavAc.alpha_ft(::Layer)`. Para cada armónico, con la matriz (7.11) (``\mathsf A,\mathsf B,\mathsf C``), la cara ``Z_f`` y la impedancia de radiación ``Z_{rm}=\omega\rho_0/k_{ym}``:

```math
P_m=p_r+Z_fv_r=P_{\mathrm{amp}}\delta_{m0}-Z_{rm}v_r,\qquad p_r=\mathsf Ap_c+\mathsf Bv_c,\quad v_r=\mathsf Cp_c+\mathsf Av_c,
```

de donde la velocidad que entra en el plenum por armónico es

```math
\boxed{v_{c,m}=a_mP_{\mathrm{amp}}\delta_{m0}-b_m\,\hat p_{c,m},\qquad a_m=\frac1{\mathsf B+Z_t\mathsf A},\quad b_m=\frac{\mathsf A+Z_t\mathsf C}{\mathsf B+Z_t\mathsf A},\quad Z_t=Z_f+Z_{rm}}
```

con ``\hat p_{c,m}=\frac1L\int p\,e^{+\ii k_{xm}x}\dd x``, que se calcula con la matriz de masa de la frontera: ``\hat{\mathbf p}_c=(B_pG)^H\hat{\mathbf p}/L``, ``G=\mathcal DF_0``. El operador Dirichlet–Neumann resultante y el sistema son

```math
T_{\mathrm{DtN}}=\frac{(B_pG)\,\diag(b_m)\,(B_pG)^H}{L},\qquad
	\bigl(K-k_c^2M+\ii\omega\rho_0T_{\mathrm{DtN}}\bigr)\mathbf p=\ii\omega\rho_0\,a_0P_{\mathrm{amp}}\,(B_pG)_{:,0},
```

y ``\alpha=\alpha_R`` con ``P_m=-Z_{rm}v_{r,m}+P_{\mathrm{amp}}\delta_{m0}``. Si la capa exacta no es posible (o con `--salto_serie`), `load_zs_table` reduce el `_layer.csv` al salto en serie ``Z_s=2\ii Z_c\tan(k_ch/2)+Z_f``, que pierde la rama paralelo y con acoplamiento lateral **subestima ``\alpha`` en 0,1–0,2 a 250/500 Hz**.

!!! warning "Ejecuciones antiguas"
    Antes del 20-11-2026 `load_zs_table` leía las columnas 2–3 de un `_layer.csv` como si fueran ``Z_s`` (eran ``\rho``): esas ejecuciones del FEM son inválidas. Antes del 21-11-2026 los ajustes acoplados se verificaban con el salto en serie y sin pérdidas del plenum, y subestiman ``\alpha``.

### 10.3.6 Placa flexible (`--plate`)

La placa es una viga de Euler–Bernoulli en flexión cilíndrica con ``D=Eh_p^3/(12(1-\nu^2))``. `beam_modes` la discretiza con elementos de Hermite (al menos ``\max(240,8n_m)``), con apoyos `ss`, `clamped` o `free` en cada borde, y resuelve ``K\boldsymbol\phi=\lambda M\boldsymbol\phi`` por Cholesky de ``M`` (modos ``M``-ortonormales, ``D=\rho h=1``). La frecuencia del modo ``n`` es ``f_n=\frac1{2\pi}\sqrt{\lambda_nD/(\rho_ph_p)}``. Con ``C=B_p\Phi`` y

```math
\Lambda_n=D(1+\ii\eta)\lambda_n-\omega^2\rho_ph_p+\ii\omega Z_s,
```

el operador es ``T=\ii\omega C\Lambda^{-1}C^T``, las amplitudes modales ``\mathbf a=C^H\boldsymbol\Delta/\boldsymbol\Lambda`` y la velocidad nodal ``\mathbf v=\ii\omega\Phi\mathbf a``. Se avisa si el último modo retenido no supera ``3f_{\max}``.

## 10.4 Referencias analíticas (`fem_referencias.jl`)

Cada ejecución calcula, con la misma ``Z_s``, referencias de columnas sobre las regiones del perfil (`region_weights`: ``d_2`` con peso ``f_v``, ``d_A`` con ``1-f_v-f_2`` y `n_curve` subregiones de la transición, recortadas a la extensión del panel):

```math
\begin{align*}
\alpha_{\mathrm{local}}&=\sum_jw_j\,\bigl[1-|R(Z_s+Z_{\mathrm{cav}}(d_j))|^2\bigr], & Z_{\mathrm{cav}}&=-\ii Z_0\cot(kd),\\
	\alpha_{\mathrm{dif,TMM}}&=\frac{\sum_\theta\sin2\theta\sum_jw_j\alpha_j(\theta)}{\sum_\theta\sin2\theta}, & Z_{\mathrm{cav}}(\theta)&=-\ii Z_0\cot(kd\cos\theta),\ \theta=0..78^\circ\ \text{(paso }5^\circ),
\end{align*}
```

y ``\alpha_{\mathrm{local}}(\theta)`` (cavidad normal, ``R`` con ``\cos\theta``) para el promedio del aula. Con placa, la referencia usa ``Z_s+\ii\omega\rho_ph_p`` (masa pura) para aislar el efecto de la rigidez. `paris_diffuse` integra los ``\alpha(\theta_i)`` del FEM con peso ``\sin2\theta`` por celdas.

## 10.5 Promedio angular del aula en el FEM

`aula_thetas` fija la malla de ángulos (siempre incluye 0 como referencia):

- `--paris`: ``\max(n_{\mathrm{ang}},10)`` ángulos equiespaciados en ``(0,78^\circ]``; promedio `room_paris` (peso ``\sin2\theta``, trapecio). Es el objetivo de los planes finales y se compara con la columna `residuo_modelo` del ajuste.
- por defecto: ``n_{\mathrm{ang}}`` ángulos entre ``\theta_{\min}`` y ``\max(\theta_{\max,s},\theta_{\max,l})`` más esos dos extremos; promedio gaussiano `room_weighted` (trapecio, opcional ``\sin2\theta`` con `--sin2t`) para cada aula y media de las dos (`aula_alpha`). Se compara con `aula_peq`.

Con `simetrizar` (defecto; `--nosim` lo quita) se calculan ``+\theta`` y ``-\theta`` y se promedian antes de integrar, porque el fondo escalonado de la semicelda no es simétrico.

## 10.6 Modo ajuste (`--fit`)

### 10.6.1 Lectura de los casos

`resolver_fit_dir` acepta una ruta, `fit_results_<plan>` o solo `<plan>` y busca primero en `Resultados/Optimizador/ajustes/`. `load_fit_cases` lee `fem_entrada.csv`: geometría, perfil (`ramp```\rightarrow p=1``, forma `power`; `discrete```\rightarrow f_v\leftarrow f_2``, ``f_2=0``), ``m_s``, ``R_f``, ``\rho_0``, ``c_0``, ``h``, `zs_file`, ángulos (si `thmax_large` es NaN se usa el pequeño) y `dloss`. Activa `aula_on`, rejilla logarítmica y salida en `<fit>/fem/<slug>/`. Con `--top` ``N`` se quedan los ``N`` mejores según `resumen_ajustes.csv` (`--rank`: `suma`=RMSE aula + ficha, `aula`, `ficha`, `perdida`). `--caso` filtra por subcadena.

!!! warning "Misma celda que el ajuste"
    `fem_entrada.csv` no lleva ``L_p`` y el FEM usa por defecto ``L_p=1`` m (celda de 2 m), mientras que el ajuste usa `LP_CELDA`=0{,}4 m. Para validar un ajuste acoplado hay que pasar **`--Lp 0.4` `--mirror` `--rad floquet`**. `Ajuste.lanzar_fem_dir` no añade `--Lp`, y `--mirror` y `--rad floquet` solo los añade si detecta un plan acoplado por su `plan.json` o por el nombre de la carpeta (sección [9.10.3](@ref cap-cap-fit)). En la GUI se eligen con el preajuste “Celda completa” y `--Lp 0.4` se escribe en “Opciones extra”.

### 10.6.2 Rango de frecuencias

Por defecto solo se calculan las octavas pedidas en `--bandas` (250,500): de ``\min(\text{bandas})/\sqrt2\cdot0{,}995`` a ``\max(\text{bandas})\sqrt2\cdot1{,}005`` con al menos 48 puntos por octava. Con `--todas`, de ``\min(f_{\min},80)`` a `--fmax`. Fuera del modo ajuste, la rejilla lineal añade 250, 500 y 1000 Hz si faltan.

### 10.6.3 Comparación con el ajuste (`compare_with_fit`)

Las octavas del ajuste se reconstruyen como media de los 3 tercios de `<slug>_tercios.csv` (`octavas_del_ajuste`; acepta el antiguo `_octavas.csv`). Para cada octava, con medias aritméticas sobre los puntos del barrido:

```math
\begin{align*}
\delta&=\langle\alpha_{\mathrm{FEM}}\rangle-\langle\alpha_{\mathrm{local}}\rangle\ \ (\text{no localidad, misma }Z_s), &
	\delta_{\mathrm{total}}&=\langle\alpha_{\mathrm{FEM}}\rangle-\alpha_{\mathrm{ajuste}},\\
	\mathrm{err}_{\mathrm{fit}}&=\alpha_{\mathrm{ajuste}}-r, \quad \mathrm{err}_{\mathrm{FEM}}=\langle\alpha_{\mathrm{FEM}}\rangle-r, &
	\mathrm{err}_{\mathrm{corr}}&=\alpha_{\mathrm{ajuste}}+\delta-r,
\end{align*}
```

y una banda es *parcial* si el barrido no la cubre entera (margen 3 %).

Se imprimen tres tablas: el error relativo ``|\alpha_{\mathrm{FEM}}-r|/r``; la **“VALIDACIÓN DEL OPTIMIZADOR”** (``\alpha`` del ajuste ``\rightarrow`` ``\alpha`` del FEM y su diferencia; ``|\mathrm{dif}|<0{,}06`` valida el modelo rápido en esa banda), y el “DIAGNÓSTICO 250/500 Hz” con ``\delta``, que solo tiene sentido para ajustes de columnas locales.

| **Fichero** | **Columnas** |
|:--- |:--- |
| `fem/<slug>/fem_results.csv` | `f_Hz`, ``\alpha`` FEM a ``\theta=0``, referencia local, difusa TMM, ``Z_{\mathrm{in}}``, ``P_0``, ``V_0``, ``\alpha_{\mathrm{FEM}}(\theta)`` por ángulo, difusa FEM, aula FEM, aula local. |
| `fem/fem_resumen.csv` | `caso, fc_Hz, residuo, aula_fit, aula_fem, aula_local_fem, delta_fem, aula_corregida, err_fit, err_fem, err_corregido, banda_parcial`. |
| `fem/fem_delta.csv` | `caso, fc_Hz, delta_fem, err_fit, err_fem, err_corregido, parcial, delta_total` (lo lee `set_fem_delta!`). |
| `surface_f*.csv, modes_f*.csv` | Con `--dump`: ``p``, ``\Delta``, ``v`` y ``Z_s`` efectiva en el techo a 250/500/1000 Hz; amplitudes modales de la placa. |
| `fem/octavas/*` | Figuras y tabla LaTeX de `FemOctavas`. |

*Salidas del FEM en modo ajuste.*

## 10.7 Gráficos (`fem_octavas.jl`, `fem_visual.jl`)

`FemOctavas.graficar(fit_dir)` (Plots, sin ventana, paleta Okabe–Ito) genera por caso un diagrama de barras por octava (residuo con su tolerancia, modelo rápido, FEM, columnas), curvas finas con medias por tercio (250–2000 Hz, solo tercios cubiertos con ``\ge3`` puntos) y la ventana del ``T_{30}``, un resumen global y una tabla LaTeX. `FemVisual` (CairoMakie) dibuja la malla, el mapa de amplitud de ``p`` y ``|v|`` y una animación (mp4/gif) de la presión y la velocidad de partícula ``\mathbf v=-\nabla p/(\ii\omega\rho_0)``; el gradiente se obtiene por proyección ``L^2`` sobre el espacio P1 (`solve_fields`).

## 10.8 Opciones de línea de órdenes

| **Opción** | **Defecto** | **Significado** |
|:--- |:--- |:--- |
| `--Lp --dA --d2 --fv --f2` | 1, 0,8, 0,45, 0,35, 0,30 | Geometría [m] y fracciones. |
| `--curvep --curveform --n_curve` | 2, power, 16 | Exponente, forma (`power`/`fit`) y segmentos de la transición. |
| `--h_fibra --Rf --ms` | 0,015, 400, 0,09 | Losa local ``Z_s=R_f+\ii\omega m_s``. |
| `--zs` |  | Tabla `_zs.csv` (``f``, Re, Im) o `_layer.csv`. |
| `--salto_serie` |  | Reduce el `_layer.csv` al salto en serie (antiguo). |
| `--rho0 --c0 --dloss` | 1,2, 343, 0 | Aire y pérdidas del plenum. |
| `--order --mesh_h` | 2, 0,012 | Orden FE y tamaño de malla. |
| `--fmin --fmax --df --fgrid --n_oct` | 100, 1000, 2, lin, 24 | Barrido (lineal o logarítmico). |
| `--rad --n_harm` | none, 64 | Radiación (`none`/`floquet`/`auto`) y armónicos ``m=-n..n``. |
| `--mirror` |  | Celda completa ``2L_p`` con Bloch (requiere Floquet). |
| `--thetas` | 0 | Ángulos [``^\circ``]⁠ (el 0 siempre se añade). |
| `--aula --paris --sin2t --nosim` |  | Promedio del aula (gaussiano o Paris), peso ``\sin2\theta``, sin simetrizar. |
| `--th0 --sth --thmin --thmax_small --thmax_large` | 45, 16, 30, 53, 68 | Peso gaussiano. |
| `--plate --E --nu --eta --rho_plate --h_plate --n_modes --bc_left --bc_right` |  | Placa flexible. |
| `--panel_x0 --panel_len --outside` | 0, 0, rigid | Extensión del panel y tratamiento del resto. |
| `--fit --caso --top --rank --bandas --todas` |  | Modo ajuste. |
| `--sinoctavas` |  | No llamar a `fem_octavas.jl`. |
| `--selftest --convergence` |  | Autotest y estudio de convergencia. |
| `--dump --meshpng --anim --anim_f --anim_theta --anim_frames --anim_fmt` |  | Volcados y gráficos. |
| `--outdir` | fem\_results | Carpeta de salida (fuera del modo ajuste). |

*Opciones de `fem.jl` (`FemConfig`).*
