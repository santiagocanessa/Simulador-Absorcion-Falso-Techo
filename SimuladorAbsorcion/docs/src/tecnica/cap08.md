# [8. El dato: residuo del techo y Monte Carlo](@id cap-cap-residuo)

## 8.1 Idea

El aula se mide con fuente dodecaédrica y ruido rosa en 20 posiciones de receptor; se obtiene ``T_{30}`` por tercios (100–5000 Hz). Si se conocen el volumen ``V``, las superficies ``S_i`` y los coeficientes ``\alpha_i`` de todo lo que no es el techo, una fórmula de reverberación permite despejar el **único** coeficiente desconocido, el del techo. A ese valor se le llama *residuo*: absorbe todo lo que el inventario de materiales no explica (errores de los ``\alpha`` tabulados, difusión, efectos de borde…), y por eso necesita su incertidumbre.

## 8.2 Fórmulas de reverberación invertidas

Con ``A_{\mathrm{otros}}=\sum_{i\neq\mathrm{techo}}S_i\,\min(1,k_i\alpha_i)`` (los ``k_i`` son los factores de incertidumbre del Monte Carlo, 1 en el nominal), ``S=\sum_iS_i`` y ``A_{\mathrm{aire}}=4mV`` (sección [3.2](@ref cap-sec-iso9613)):

**Sabine.**  ``T=\dfrac{0{,}161V}{A+4mV}``, luego

```math
\alpha_{\mathrm{techo}}=\frac{0{,}161V/T_{30}-4mV-A_{\mathrm{otros}}}{S_{\mathrm{techo}}}.
```

**Eyring.**  ``T=\dfrac{0{,}161V}{-S\ln(1-\bar\alpha)+4mV}``, luego

```math
X=\frac{0{,}161V}{T_{30}}-4mV,\qquad \bar\alpha=1-e^{-X/S},\qquad
	\alpha_{\mathrm{techo}}=\frac{S\bar\alpha-A_{\mathrm{otros}}}{S_{\mathrm{techo}}}.
```

**Fitzroy–Kuttruff.**  Para absorción muy desigual (techo absorbente, paredes y suelo reflectantes) se usa la variante de Kuttruff de la fórmula de Fitzroy con dos grupos de superficies: ``w`` = paredes del eje X, paredes del eje Y, ventanas y puerta; ``c`` = techo, suelo, tarima, sillas, perfiles y luminarias. Con ``S_w=\sum_wS_i``, ``S_c=\sum_cS_i``, ``A_w``, ``A_c`` sus áreas de absorción y ``\rho=1-(A_w+A_c+4mV)/S``:

```math
\begin{align*}
\rho_w&=1-\frac{A_w}{S_w},\qquad \rho_c=1-\frac{A_c}{S_c},\qquad
	\Delta_g=\frac{\sum_{i\in g}(1-\alpha_i)\bigl[(1-\alpha_i)-\rho_g\bigr]S_i^2}{(\rho_gS_g)^2}\quad(g=w,c),\\
	L&=-\ln\rho,\qquad
	A_{wc}=\frac{S^2\,(L+\Delta_w)(L+\Delta_c)}{SL+S_w\Delta_c+S_c\Delta_w},\qquad
	\boxed{T_{\mathrm{FK}}=\frac{0{,}161V}{A_{wc}}}
\end{align*}
```

(con `FK_AIRE_DOBLE=true` se suma otra vez ``4mV`` a ``A_{wc}``, tal como aparece en la fuente de Arup; por defecto el aire se cuenta una sola vez, dentro de ``\rho``). Como ``T_{\mathrm{FK}}`` no se puede despejar, ``\alpha_{\mathrm{techo}}`` se obtiene por **bisección** (40 iteraciones) de ``T_{\mathrm{FK}}(\alpha_{\mathrm{techo}})-T_{30}=0`` en ``(-0{,}2;\ 0{,}95)``; si no hay cambio de signo, NaN. Las paredes se reparten entre los ejes con `S_paredes_X` (el resto es Y).

**Materiales por tercios.**  Los ``\alpha_i`` tabulados son por octava; se pasan a tercios por interpolación lineal en ``\log f`` (`loglin`, constante fuera de 125–4000 Hz) o tomando la octava más próxima (`escalon`).

## [8.3 Monte Carlo del residuo, aula 016 (`mc_residuo_016.jl`)](@id cap-sec-mc-residuo)

![Figura](../assets/diagramas/mc_residuo.svg)

*Flujo del Monte Carlo del residuo.*

### 8.3.1 Fuentes de incertidumbre

| **Variable** | **Distribución** | **Clave JSON** |
|:--- |:--- |:--- |
| Volumen ``V`` | Normal``(V_0,\ \sigma_{\mathrm{rel}}V_0)`` truncada a ``[0{,}9V_0,\ 1{,}1V_0]`` | `V`, `V_sigma_rel` |
| Factor ``k_i`` de cada superficie del aula salvo el techo (columna `k_<id>`; con el catálogo inicial son 8: suelo, paredes, ventanas, puerta, sillas, tarima, perfiles, luminaria) | LogNormal``(-\sigma_k^2/2,\ \sigma_k)``, de media 1; el ``\alpha`` resultante se recorta a 1 | `k_sigma` |
| ``T_{30}`` | remuestreo de las 20 posiciones: `media` = media de 20 posiciones sorteadas con reemplazo (incertidumbre de la media); `posicion` = una posición al azar (dispersión espacial) | `t30_modo` |

*Priors del MC del residuo.*

Los priors se muestrean con hipercubo latino (`QuasiMonteCarlo.LatinHypercubeSample`) en ``[0,1]^D`` y se transforman con la función cuantil. El remuestreo del ``T_{30}`` usa un generador propio por muestra (`MersenneTwister(seed·1000003+i)`), de modo que el resultado no depende del número de hilos. Si no existe el CSV de 20 posiciones ``\times`` 18 tercios, la dispersión se *emula*: se remuestrea la tabla antigua 20``\times``6 por octavas, se toma el cociente respecto a su media, se interpola a tercios y se multiplica por la media de 18 tercios (los intervalos son entonces aproximados).

### 8.3.2 Resultados

- Por banda: nominal (con los valores medios, sin MC), media, desviación, percentiles 5 y 95. El optimizador usa como **objetivo el nominal** y como **tolerancia el semiancho del intervalo 5–95 %**, ``(p_{95}-p_{05})/2`` (`TOL_MODE=:ic90`; con `:sigma`, la desviación).
- Correlación de Spearman de cada entrada (``V``, ``k_i``, ``T_{30}`` de cada octava) con el residuo por octava, y el parámetro dominante por octava.
- Frecuencia de Schroeder ``f_S\approx2000\sqrt{T/V}``: los tercios 100–160 Hz están en el límite y son poco fiables (peso 0 en 100 Hz en el ajuste).

| **Fichero** (prefijo `<nombre>_`) | **Contenido** |
|:--- |:--- |
| `residuo_techo_tercios.csv` | 18 tercios: `fc_Hz,nominal,media,desv,p05,p95,formula` (fórmula elegida). **Lo lee el optimizador.** |
| `residuo_techo_resumen.csv` | Igual por octavas (6 filas). |
| `residuo_techo_*_todas.csv` | Los tres nominales (Eyring, Sabine, FK) + estadísticos del MC elegido. |
| `muestras_alpha_techo_oct/tercios.csv` | Muestras (sin cabecera), una fila por muestra. |
| `muestras_parametros.csv` | ``V``, ``k_i``, ``T_{30}`` por octava de cada muestra (mismas filas que las anteriores). |
| `spearman.csv, t30_usado_tercios.csv, formula_usada.txt` | Sensibilidades, ``T_{30}`` nominal y configuración. |
| `*.png` | Residuo con banda 5–95 %, ``T_{30}`` por posición, mapa de Spearman, convergencia a 500 Hz, histograma a 125 Hz con los dos modos de ``T_{30}``. |

*Salidas de `mc_residuo_016.jl` (en `Resultados/MonteCarloTecho/<carpeta>/`).*

### 8.3.3 Cómo lo encuentra el optimizador

`load_residuo` (en `fit_joint_v12.jl`) busca CSV cuyo nombre contenga “residuo” (y no termine en `_todas.csv`) en este orden de carpetas: `MC_DIR`; las subcarpetas de `MC_ROOT` (por defecto `Resultados/MonteCarloTecho`) de la más reciente a la más antigua; la propia raíz; rutas antiguas. Dentro de cada carpeta da prioridad a `\dots residuo_techo_tercios.csv`, luego `\dots residuo_techo_resumen.csv`, luego cualquiera con “tercio”. `leer_residuo_csv` lee **por nombre de columna** (`nominal` o `nominal_eyring`, `desv`, `p05`, `p95`) y acepta 18 filas (tercios) o 6 (octavas, que se replican a sus 3 tercios). Si no encuentra ninguno válido deja un residuo NaN y solo fallan los casos que lo necesiten (con un diagnóstico de los ficheros probados).

## 8.4 Otros scripts del residuo

### 8.4.1 `techo_eyring_sabine.jl`

Versión determinista por octavas: imprime y guarda (`_resultados.csv`, `_absorcion_por_material.csv`, `_resumen.txt`, figuras Plots) el residuo con Eyring y con Sabine, la absorción de cada material y el término del aire.

### 8.4.2 `mc_residuo_dos_aulas.jl`

Monte Carlo conjunto de las dos aulas elegidas en la GUI (por defecto 016 y 013) con Sabine (``A_{\mathrm{tot}}=k_{\mathrm{Sab}}V/T_{30}``). En cada muestra el factor de cada material y banda, ``k_\alpha\sim\mathcal U(1-a,1+a)``, es **compartido** entre las dos aulas (error sistemático de los ``\alpha`` tabulados), mientras que ``V``, las superficies, ``T``, ``P``, ``h_r`` y el ``T_{30}`` se sortean por aula. Da el residuo de cada aula y el *combinado*

```math
\alpha_{\mathrm{comb}}=\frac{N_{016}+N_{013}}{S_{\mathrm{techo},016}+S_{\mathrm{techo},013}},\qquad N=A_{\mathrm{tot}}-4mV-A_{\mathrm{mat}},
```

y, si existen las muestras del modelo, su compatibilidad: % de muestras del residuo dentro del p05–p95 del modelo y solapamiento de histogramas ``\sum_b\min(h_b^{\mathrm{res}},h_b^{\mathrm{mod}})``.

### 8.4.3 Validación en el aula 013 (`src/scripts/validacion013/`)

- `validacion_013_techo.jl` (*T``_{30}`` predicho*): toma el ``\alpha`` del techo obtenido en la 016 —el residuo empírico o el ``\alpha`` del *modelo ajustado* (`FIT_DIR`, `FIT_CASO`)— y los materiales, superficies, volumen (``724{,}5`` m``^3``) y ambiente de la 013 (20,5 ``^\circ``C, 40 %), y predice su ``T_{30}`` con Fitzroy–Kuttruff (o Eyring/Sabine, `MODELO`). Compara con el medido: error relativo ``\varepsilon=(T_{\mathrm{pred}}-T_{\mathrm{med}})/T_{\mathrm{med}}``, banda MC y ``z=(T_{\mathrm{med}}-\bar T_{\mathrm{MC}})/\sigma_{\mathrm{MC}}``. Tres modos de muestreo (`MODO_TECHO`): `pareado` (cada muestra del techo con sus propios ``k_i`` y ``V``, conserva la correlación: es lo correcto), `muestras` y `resumen` (sobreestiman la dispersión).
- `comparar_residuos_013_016.jl` (*residuo de la 013*): hace la misma inversión en la 013 con sus ``T_{30}`` por posición (remuestreados) y los *mismos* ``k_i`` y ``V`` relativo de cada muestra de la 016, de modo que la incertidumbre común de los materiales se cancela en parte en ``\Delta\alpha=\alpha_{013}-\alpha_{016}``. Superpone el ``\alpha`` del modelo ajustado: si cae dentro de los residuos de ambas aulas, el modelo es transferible.

## 8.5 Absorción del aire (`aire_espectro.jl`, `aire_montecarlo.jl`)

`aire_espectro.jl` dibuja ``\alpha_{\mathrm{aire}}(f)`` [dB/m] y compara ``A_{\mathrm{total}}=0{,}161V/T_{30}`` con ``4mV`` por octava. `aire_montecarlo.jl` propaga la incertidumbre de ``T\sim\mathcal U(T_{\min},T_{\max})``, ``P\sim\mathrm{LogNormal}(\ln P_{\mathrm{med}},\sigma_P)`` y ``h_r\sim\mathcal U`` a la absorción por tercios (LHS), calcula Spearman e índices de Sobol con el esquema de Saltelli: con dos matrices de muestras ``A``, ``B`` y ``C_j`` = ``A`` con la columna ``j`` tomada de ``B``,

```math
S_{1,j}=\frac{\overline{y_B\,(y_{C_j}-y_A)}}{\operatorname{Var}(y)},\qquad
	S_{T,j}=\frac{\tfrac12\overline{(y_A-y_{C_j})^2}}{\operatorname{Var}(y)}\quad(\text{Jansen}),
```

con intervalos de confianza del 95 % por remuestreo (`nboot`).

## [8.6 Distribución angular en el techo](@id cap-sec-rayos)

Para decidir qué promedio angular representa al aula se hizo un estudio con un trazador de rayos estocástico del aula 016 (caja de ``10{,}5\times7{,}5\times4{,}5`` m con los ``\alpha`` del MC del residuo). El script ya no forma parte de la aplicación. El método era:

1. Cada rayo sale de la fuente en dirección uniforme en la esfera con energía 1 y viaja en línea recta; su energía decae con el aire (``e^{-mL}``) y se acumula en una curva de energía del aula (paso 5 ms, 3 s).
2. En cada pared se multiplica por ``1-\alpha`` y se refleja especularmente o, con probabilidad ``s``, de forma lambertiana (``s_{\mathrm{suelo}}`` barrido 0,2–0,8 por las mesas; ``s=0{,}10`` en paredes y techo).
3. En el techo, con probabilidad ``S_{\mathrm{placas}}/S_{\mathrm{techo}}`` el impacto es en una placa: se guarda ``(t,\theta,E)`` y ``E\leftarrow E(1-\alpha_{\mathrm{placas}})``; si no, en perfil o luminaria.
4. La integral inversa de Schroeder de la curva da ``t_{-5}`` y ``t_{-35}``; ``T_{30}=2(t_{-35}-t_{-5})``. Los impactos en la ventana ``[t_{-5},t_{-35}]`` dan la distribución angular ponderada por energía que “ve” el residuo.

Resultado: en la ventana del ``T_{30}`` la distribución en el techo es casi difusa (``\bar\theta\approx48``–``55^\circ``, ``p_5\approx15^\circ``, ``p_{95}\approx82^\circ``). El promedio ponderado antiguo (``\theta_0=45^\circ``, ``\sigma_\theta=16^\circ``, ``30``–``53^\circ``) dejaba fuera ``\sim``65 % de esa energía, por lo que los planes actuales usan **Paris (0–78``^\circ``) como objetivo del aula**.

## [8.7 Monte Carlo del modelo acoplado (`mc_acoplado.jl`)](@id cap-sec-mc-modelo)

El MC del residuo da la incertidumbre del *dato*; `mc_acoplado.jl` da la del *modelo*: propaga la incertidumbre de los parámetros del material y de la cara a través del mismo modelo que usa el optimizador (capa exacta, cara por áreas, cavidad acoplada con pérdidas, promedio de Paris), centrado en un caso ya ajustado.

**Caso de partida.** Se lee de `parametros_ajustes.csv` y `resumen_ajustes.csv` de una carpeta `fit_results_<plan>`: geometría del plenum, ``h``, ``\sigma``, ``\phi``, ``\alpha_\infty``, ``\Lambda``, ``r_\Lambda``, ``r_K``, la cara (``\tau``, ``b``, ``m``, ``t``) y su repintura (``k_\tau``, ``k_b``, ``\Delta m``). La cara del aula es la del optimizador: ``\tau k_\tau``, ``b\,k_b``, ``t+\Delta m/\rho_{\mathrm{pintura}}``, ``m+\Delta m``. Si no se indica caso se toma **la primera fila de `resumen_ajustes.csv` (la de menor pérdida)**, que no tiene por qué ser el caso elegido como final. Aire del aula 21,5 °C y 93 700 Pa; celda ``L_p=0{,}4`` m; densidad del esqueleto ``\rho_1=(1-\phi)\rho_s`` con ``\rho_s=2500`` kg/m``^3``.

**Priors.** Cada parámetro ``c`` del caso se sortea uniforme en ``[c(1-u),\,c(1+u)]`` con hipercubo latino:

| **Parámetro** | ``u`` por defecto |
|:--- |:--- |
| ``h`` | 0,10 |
| ``\sigma`` | 0,60 |
| ``\phi`` | 0,032 |
| ``\alpha_\infty`` | 0,125 |
| ``\Lambda`` | 0,30 |
| ``r_\Lambda``, ``r_K`` | 0,50 |
| ``m_s`` | 0,38 |
| ``\tau``, ``b``, ``m`` | 0,08 |
| Ángulos del aula | 0 (0,20 con `vary_angles`) |

*Incertidumbres relativas del MC del modelo (se pueden cambiar desde la GUI).*

**Modos** (`modo` en el JSON de la GUI):

- `mc`: ``N`` muestras; estadísticos por tercio (125–4000 Hz) y octava, Spearman de cada parámetro con ``\alpha`` por banda y con la frecuencia del máximo (buscado en 250–2000 Hz y comparado con la ventana 500–630 Hz del residuo).
- `check`: evalúa solo el caso central; debe coincidir exactamente con las columnas `ea_*` que escribió el optimizador. Sirve para comprobar que el MC usa el mismo modelo.
- `barrido`: recorre ``d_A`` (0,85–0,92 m) con el resto fijo.
- `ajustes`: lista las carpetas de ajuste y sus casos.

Variables de entorno equivalentes para usarlo sin la GUI: `MC_AJUSTE` (carpeta de ajuste), `MC_CASO`, `MC_RESIDUO_DIR`, `MC_CONV` (`ajuste` = la misma resolución modal que el optimizador; `fino` = más modos), `MC_RES` (`full`/`fast`), `MC_FORMULA` y `FIT_RULE`.

| **Fichero** | **Contenido** |
|:--- |:--- |
| `bandas_tercios_resumen.csv, bandas_octavas_resumen.csv` | Central, media, desviación, p05 y p95 por banda (p05–p95 es un intervalo del 90 %). |
| `spearman_tercios.csv, spearman_octavas.csv, spearman_pico.csv` | Sensibilidades. |
| `muestras_*.csv` | Parámetros y ``\alpha`` de cada muestra. |
| `incertidumbres_usadas.csv, residuo_usado.csv` | Configuración de la ejecución. |
| `*.png` | ``\alpha`` por banda con su incertidumbre frente al residuo, mapa de Spearman, convergencia a 500 Hz. |

*Salidas de `mc_acoplado.jl` (en `Resultados/MonteCarloAcoplado/<carpeta>/`).*

`figuras_mc_acoplado.jl` dibuja con CairoMakie las figuras de la memoria a partir de una carpeta del MC del modelo, otra del residuo y los tercios del ajuste (en ellas el intervalo es del 95 %, calculado sobre las muestras).

## [8.8 Fracción abierta de la cara a partir de una foto (`Imagen.jl`)](@id cap-sec-imagen)

El modelo de cara por áreas (sección [5.2](@ref cap-sec-cara-areas)) tiene una fracción abierta ``\tau``. `src/scripts/Imagenes/Imagen.jl` (entorno propio, con Images.jl) da una cota inferior medible a partir de una foto de la placa:

1. **Umbral adaptativo** (`AdaptiveThreshold`, porcentaje `umbral`, 15 % por defecto): cada píxel se compara con la media de su entorno, de modo que la iluminación no uniforme no afecta. Un umbral global (Otsu) no sirve porque el histograma no es bimodal.
2. **Recorte** entre los bordes de la placa `x_izq`, `x_der` (menos un `margen`); la escala es ``(600-24)\,\text{mm}/(x_{\mathrm{der}}-x_{\mathrm{izq}})`` (módulo menos el perfil).
3. **Limpieza**: se quitan las manchas de menos de `min_area` píxeles.
4. **Etiquetado** de componentes conexas: área, caja, centroide y diámetro equivalente.
5. **Clasificación**: un hueco es *perforación* si su área es ``\le`` `area_max_mm2` (6 mm``^2``), ocupa al menos `llenado_min` (0,6) de su caja y la proporción de la caja es ``\le`` `elong_max` (1,6); el resto son *fisuras*.

Da la fracción de perforaciones (cota inferior de ``\tau``) y la de todos los huecos, su variación entre bloques (`bloques_f`×`bloques_c`) y la sensibilidad al umbral y al tamaño de la limpieza. Escribe en `Resultados/Imagenes/` `<cara>.csv`, `<cara>_resumen.csv`, `_poros.csv`, `_bloques.csv`, `_sensibilidad.csv`, `_mascara.png`, `_detalle.png` y las matrices de cada paso que dibuja la GUI. Se puede ejecutar a mano desde `src/scripts/Imagenes/` con `julia +1.11 --project=. Imagen.jl foto=... cara=ficha x_izq=61 x_der=1958`.

## 8.9 Catálogo de materiales y aulas

Los datos de entrada de los scripts del residuo están en `Datos/materiales/`:

- `materiales.json`: ``\alpha`` por octava (125–4000 Hz) de cada material, con coeficiente de dispersión (scattering), fuente y notas.
- `aulas.json`: volumen, condiciones de la medida (temperatura, humedad, presión), ``T_{30}`` por tercio y lista de superficies (nombre, material, área, grupo de Fitzroy–Kuttruff y, si hace falta, su proyección `S_x`). La superficie marcada como techo (material “techo (incógnita)”) es la que se despeja.
- `fichas.json`: curvas ISO 354 de las placas (Tatra, feinFresko).

`src/catalogo_materiales.jl` los lee, valida y escribe (la GUI los edita en “Materiales y fichas”); `aula_para_script` convierte un aula al formato `"aula"` que leen `mc_residuo_016.jl`, `techo_eyring_sabine.jl` y `mc_residuo_dos_aulas.jl` a través de `materiales_comun.jl`. **El orden de las superficies importa**: es el orden de las sumas, de los factores ``k_{\langle id\rangle}`` del MC y de las columnas de salida. Los scripts siguen aceptando las claves fijas antiguas (`S_suelo`, `alpha_ladrillo`, …).

El residuo, el ajuste y la validación en la 013 se calcularon con unos ``\alpha`` de suelo, puerta (1 kHz) y ventanas distintos de los de la tabla de coeficientes de la memoria. Esos valores están en el catálogo como materiales “… (cálculo del residuo)” y son los que usan las aulas, de modo que el catálogo inicial reproduce exactamente los resultados.
