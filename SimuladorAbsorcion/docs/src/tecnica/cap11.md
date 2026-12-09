# [11. Verificación y validación](@id cap-cap-validacion)

No hay una batería de tests formal ni linter. La verificación tiene tres piezas: el autotest del solver y del ajuste, el autotest del FEM y la comparación ajuste–FEM; la validación física es la predicción del aula 013.

![Figura](../assets/diagramas/validacion.svg)

*Figura 11.1. Las cuatro comprobaciones del proyecto, de la más interna a la más independiente. Las tres primeras verifican que el código resuelve bien sus ecuaciones; la cuarta valida el modelo frente a una medida que no se usó en el ajuste.*

## [11.1 Autotest del solver (`RUN=autotest`)](@id cap-sec-autotest)

`autotest_fit.jl` se evalúa dentro del mismo módulo que el optimizador y usa sus símbolos. Cada comprobación se registra con un valor, una tolerancia y un nivel: **duro** (FALLO si se supera), **blando** (AVISO) o **informativo**. Un grupo que lanza una excepción se registra y no detiene el resto. Al final imprime un resumen por grupo, la lista de fallos y avisos, los valores informativos y escribe `autotest.csv` (`grupo, caso, valor, tol, estado`).

| **Grupo** | **Qué comprueba** |
|:--- |:--- |
| `A` | `CavAc` con plenum plano frente a la solución analítica (``<10^{-7}``). |
| `B` | Límites geométricos: ``d_A=d_2``, ``f_v=1`` y ``f_v=f_2=0`` a ``\theta=0`` reproducen el plenum plano (``<10^{-6}``). |
| `C, Cf` | Continuidad cuando ``d_A-d_2\to0``; un escalón de 1 mm equivale al plano. |
| `C2` | Matrices de acoplo: identidad con anchos iguales, desigualdad de Bessel ``\sum_mC_{mn}^2\le1``, ``\sum h_k=d_A-d_2``, anchos positivos y decrecientes. |
| `E, DL` | Pasividad ``0\le\alpha\le1``, ``\alpha=0`` sin pérdidas, losa rígida ``\Rightarrow\alpha\to0``, con y sin ``\delta``; ``\delta=0`` explícito ``=`` sin ``\delta``; continuidad ``\delta\to0``; ``\alpha(200)`` no baja con ``\delta``. |
| `H` | Simetría ``\alpha(\theta)=\alpha(-\theta)``. |
| `M` | Profundidad media del perfil del ajuste ``=`` la del solver. |
| `D` | Convergencia modal: `CC_FAST` frente a ``(52,36,48)`` por debajo de 0,02 (también con ``\delta>0``). |
| `F, F2--F6` | Cuadraturas: Paris y ponderada frente a trapecio analítico; sensibilidad al paso angular y a ``\theta_{\max}``; Gauss frente a trapecio fino; convergencia en número de paneles. |
| `G, G2--G5` | Modelos de losa: réplica del salto en serie, capa exacta ``=`` ABCD exacto (``10^{-6}``), capa exacta frente a Biot de marco rígido (``<0{,}02`` por tercio), incidencia oblicua, límite de marco inmóvil, ``\delta_1^2\to k_c^2`` y ``(Z_{1f}/\phi)^2\to Z_c^2``. |
| `P, P2` | Rejilla `F_GRID` frente a rejilla fina (media por tercio); puntos por tercio. |
| `K` | ``Z_s`` de la losa: ``\RE Z_s\to\sigma h`` a 20 Hz, signos de masa, escala con el espesor, ``m_s`` y ``R_f`` se suman. |
| `PL` | Películas: serie ``=R_f+\ii\omega m_s``; paralelo sin película si ``R_f`` o ``m_s`` son 0, límites de graves y agudos, pasividad, conserva agudos frente a serie. |
| `CJ` | Caras de `:conjunto`: sin cara la ficha es la antigua; la cara de fábrica cambia la ficha; sin `sobre_ficha` el aula la ignora; aula ``=`` fábrica ``+`` repintura. |
| `CA` | Cara por áreas: límite viscoso de la rendija, continuidad de la serie de Stinson, equivalencia ``(R+\ii\omega m_o)\,\vert \,\ii\omega m/(1-\tau)``, ``m=0\Rightarrow Z_f=0``, ``\tau=0\Rightarrow\ii\omega m``, pasividad, repintar sube ``\vert Z_f\vert ``, `predict` ignora ``R_f``/``m_s``. |
| `Z` | 200 materiales aleatorios: ``\RE Z_s\ge0``; Biot con ``0\le\alpha\le1``, finito y sin excepciones. |
| `V, I, Q` | Funciones del ajuste: pico y valle, medias por banda, estructura de `F_GRID` (3 nodos por tercio, 9 por octava, sin solapes), `make_p` dentro del rango, centrada y monótona. |
| `T` | Repetibilidad: dos cachés iguales con cualquier número de hilos. |
| `S` | Cordura del aire (``c_0``, ``\rho_0``, ``\eta``, ``\gamma``, Pr) y del residuo cargado (finito, en ``[0,1]``, tolerancia ``>0``). |
| `W` | `predict` ``=`` solver directo; ``\delta`` del caso llega a la caché. |
| `R, L` | Mínimo de ``\alpha`` en 125–400 Hz (informativo); capa de aire ``=`` plano ``d+h``; coste de la capa exacta; pasividad con capa. |

*Grupos del autotest.*

## 11.2 Autotest del FEM (`--selftest`)

1. Cavidad uniforme, incidencia normal: ``Z_{\mathrm{in}}^{\mathrm{FEM}}`` frente a ``Z_s+Z_{\mathrm{cav}}`` (error relativo ``<10^{-3}``).
2. Incidencia oblicua sin radiación frente a la serie modal analítica en cosenos (`alpha_modal_oblique`, 800 modos; ``|\Delta\alpha|<3\cdot10^{-3}``).
3. Floquet: balance de energía ``\alpha`` (potencia) ``=\alpha_R`` (reflexión) (``<5\cdot10^{-3}``) y ``0\le\alpha\le1``.
4. Modos de viga: autovalores analíticos apoyada–apoyada ``(m\pi/a)^4``, empotrada (``4{,}7300407/a``)``^4``, libre–libre (dos modos rígidos), ortonormalidad ``\Phi^TB_p\Phi=I``.
5. Límites de la placa: ``E\to\infty\Rightarrow\alpha\to0``; ``E\to0\Rightarrow`` ley de masa ``Z_s+\ii\omega\rho h+Z_{\mathrm{cav}}``; a incidencia normal los modos pares no se excitan; ``\alpha(+\theta)=\alpha(-\theta)``.
6. Resonancia de la placa en vacío en ``f_1=\frac{1}{2\pi}(\pi/a)^2\sqrt{D/(\rho h)}``.

`--convergence` repite 250/500/1000 Hz con la malla ``2h``, ``h``, ``h/2``; órdenes 1, 2, 3; modos de placa ``n/2``, ``n``, ``2n``; y armónicos ``n/2``, ``n``, ``2n``, e imprime la diferencia frente al más fino (a 1 kHz el error de malla es ``\approx0{,}01``).

## [11.3 Validación del optimizador con el FEM](@id cap-sec-validacion-fem)

El procedimiento recomendado es: ajustar con un plan acoplado; ejecutar el FEM sobre los mejores casos con la misma celda (`--Lp 0.4` `--mirror` `--rad floquet`, `--bandas 125,250,500,1000`, ``\approx2{,}5`` min por caso), con `--paris` si el objetivo del ajuste es Paris; y leer la tabla “VALIDACIÓN DEL OPTIMIZADOR”. Con la capa exacta y las pérdidas del plenum, FEM y `CavAc` coinciden en ``\pm0{,}005``.

`src/validar_vs_fem.jl` es una herramienta anterior a la capa exacta: reconstruye un caso de `fem_entrada.csv` en `CavAc` con ``L_p=1`` m (la celda por defecto del FEM) y el promedio ponderado de las dos aulas, y toma ``Z_s`` de las columnas 2–3 de `zs_file`. Solo tiene sentido con los ficheros `_zs.csv` de los ajustes de columnas; con un `_layer.csv` esas columnas son ``\rho`` y no una impedancia.
