# [6. Losa porosa sobre el plenum: modelo de columnas](@id cap-cap-columnas)

Este capítulo describe el modelo “rápido” de `AbsorcionCore`: la losa de Biot sobre una cavidad de profundidad ``d`` que se trata analíticamente, y la mezcla de varias profundidades por áreas (columnas independientes). Es el modelo de la ficha y el modelo del aula cuando la cavidad acoplada está desactivada.

## [6.1 Absorción a un ángulo (`alpha_at_angle`)](@id cap-sec-alpha-at-angle)

### 6.1.1 Tipos de reacción

El argumento `react` decide qué parte del sistema “ve” la componente tangencial ``k_x=k\sin\theta``:

| `react` | **Losa porosa** | **Cavidad** |
|:--- |:--- |:--- |
| `:local` | ``k_x=0`` (reacción local) | normal: ``Z_{\mathrm{cav}}=-\ii Z_{0c}\cot(k_cd)`` |
| `:cavity_local` (defecto) | extendida: ``k_{zj}=\sqrt{\delta_j^2-k_x^2}`` | normal (plenum tabicado): ``Z_{\mathrm{cav}}=-\ii Z_{0c}\cot(k_cd)`` |
| `:extended` | extendida | extendida: ``Z_{\mathrm{cav}}=-\ii\dfrac{k_cZ_{0c}}{k_{zc}}\cot(k_{zc}d)``, ``k_{zc}=\sqrt{k_c^2-k_x^2}`` |

*Tipos de reacción. ``k_c`` y ``Z_{0c}`` incluyen las pérdidas (3.11).*

La ficha ISO 354 se calcula siempre con `:extended` (plenum continuo y vacío del montaje E-xxx); el aula en modelo de columnas, con `:cavity_local` (el plenum real está compartimentado por los nervios del forjado y por tabiques).

La figura 6.1 dibuja qué significa cada opción. “Reacción local” quiere decir que cada punto de la superficie responde solo a la presión en ese punto: la onda dentro del medio va en vertical sea cual sea el ángulo de incidencia, como si el medio estuviera dividido en tubos estrechos. “Reacción extendida” quiere decir que la onda se refracta y viaja en oblicuo, con la misma ``k_x`` que la incidente.

![Figura](../assets/diagramas/reaccion.svg)

*Figura 6.1. Tipos de reacción de `alpha_at_angle`. Las flechas indican la dirección de propagación dentro de la losa y del plenum. Con cavidad local cada compartimento solo admite ondas verticales, ``Z_{\mathrm{cav}}=-\ii Z_{0c}\cot(k_cd)`` para cualquier ``\theta``; con cavidad extendida la onda oblicua tiene un recorrido vertical más largo y la resonancia ``\lambda/4`` del plenum se desplaza hacia arriba a medida que crece ``\theta`` (``k_{zc}<k_c``). En el modelo de cavidad acoplada (capítulo [7](@ref cap-cap-cavac)) esta elección no existe: la cavidad se resuelve en 2D con su geometría real.*

### 6.1.2 Losa de Biot sobre la cavidad: sistema ``4\times4``

En la losa (espesor ``h``, ``z=0`` en la cara de la cavidad, ``z=h`` en la cara del aula) el campo es la suma de las dos ondas de compresión en ambos sentidos, con números de onda verticales ``k_{zj}=\sqrt{\delta_j^2-k_x^2}`` y amplitudes ``(A_j,B_j)`` de la velocidad del esqueleto. Con

```math
c_j=\phi\mu_j+1-\phi,\qquad
g_j=Z_{js}-(1-\phi)Z_{jf}\mu_j,\qquad E_j=e^{\ii k_{zj}h}
```

(``c_j`` es la velocidad total por unidad de velocidad del sólido),
las cuatro condiciones de contorno, normalizadas a velocidad total unidad en la cara de la cavidad, son:

```math
\underbrace{\begin{pmatrix}
			Z_{1s} & -Z_{1s} & Z_{2s} & -Z_{2s}\\
			Z_{1f}\mu_1 & -Z_{1f}\mu_1 & Z_{2f}\mu_2 & -Z_{2f}\mu_2\\
			c_1 & c_1 & c_2 & c_2\\
			g_1E_1 & -g_1/E_1 & g_2E_2 & -g_2/E_2
	\end{pmatrix}}_{\text{\texttt{SMatrix} 4$\times$4, sin alocaciones}}
	\begin{pmatrix}A_1\\B_1\\A_2\\B_2\end{pmatrix}
	=
	\begin{pmatrix}(1-\phi)Z_{\mathrm{cav}}\\ Z_{\mathrm{cav}}\\ 1\\ 0\end{pmatrix}
	\tag{6.1}
```

1. cara de la cavidad: la tensión normal del esqueleto equilibra la fracción ``(1-\phi)`` de la presión de la cavidad;
2. cara de la cavidad: la presión del fluido de los poros es la de la cavidad, ``p=Z_{\mathrm{cav}}v_t``;
3. cara de la cavidad: velocidad total ``v_t=\phi v_f+(1-\phi)v_s=1`` (normalización);
4. cara del aula: esqueleto libre, ``\sigma^s-(1-\phi)p=0``.

Resuelto el sistema, en la cara del aula (``a_j=A_jE_j``, ``b_j=B_j/E_j``):

```math
p_0=\sum_j Z_{jf}\mu_j(a_j-b_j),\qquad v_0=\sum_j c_j(a_j+b_j),\qquad
	\boxed{Z_s=\frac{p_0}{v_0}+Z_f(\omega)}
```

donde ``Z_f`` es la cara del capítulo [5](@ref cap-cap-cara). Si `Zc_over` no es `nothing`, sustituye a ``Z_{\mathrm{cav}}`` (útil para pruebas).

!!! note "Aproximación oblicua"
    En incidencia oblicua el ángulo entra solo en los ``k_{zj}``; las impedancias de onda ``Z_{js}``, ``Z_{jf}`` se mantienen las de incidencia normal y no se modela la onda de cortante. Es exacto para la parte fluida y una aproximación para la tensión del esqueleto.

### 6.1.3 Sin plenum

Si ``d\le0`` la losa descansa sobre un fondo rígido y la impedancia tiene forma cerrada:

```math
Z_s=-\ii\,\frac{Z_{1s}Z_{2f}\mu_2-Z_{2s}Z_{1f}\mu_1}{\mathcal D},\qquad t_j=\tan(k_{zj}h),
```

```math
\mathcal D=(1-\phi+\phi\mu_2)\,\bigl(Z_{1s}-(1-\phi)Z_{1f}\mu_1\bigr)\,t_2+(1-\phi+\phi\mu_1)\,\bigl(Z_{2f}\mu_2(1-\phi)-Z_{2s}\bigr)\,t_1,
```

con una tangente estable para argumentos complejos de parte imaginaria grande: con ``E=e^{2\ii sz}``, ``s=\operatorname{sign}\IM z`` (``|E|\le1``), ``\tan z=-\ii s\,(E-1)/(E+1)`` (`tan_stable`).

### 6.1.4 Coeficiente de absorción

```math
R(\theta)=\frac{Z_s\cos\theta-Z_0}{Z_s\cos\theta+Z_0},\qquad \boxed{\alpha(\theta)=1-|R(\theta)|^2}
	\tag{6.4}
```

## [6.2 Perfil del plenum y mezcla de columnas](@id cap-sec-perfil)

### 6.2.1 Geometría

El forjado es *reticular*: casetones troncopiramidales en las dos direcciones. En planta, el módulo de lado ``M`` tiene nervios (fondo a nivel ``d_2``), paredes inclinadas del casetón (transición de ``d_2`` a ``d_A``) y el fondo del casetón (a ``d_A``). Las fracciones de **área en planta** son

```math
\begin{align*}
f_v&=1-\Bigl(\frac{a_b}{M}\Bigr)^2 && \text{(bajo nervios)},\\
	f_2&=\frac{a_b^2-a_t^2}{M^2} && \text{(paredes inclinadas)},\\
	1-f_v-f_2&=\Bigl(\frac{a_t}{M}\Bigr)^2 && \text{(fondo del casetón, a } d_A),
\end{align*}
```

con ``a_b`` y ``a_t`` los lados de la boca y del fondo del casetón. Sin medidas directas se barren valores típicos (plan `:geometria`).

La profundidad en la transición, con ``s\in[0,1]`` la coordenada a lo largo de ella, es

```math
d(s)=d_2+(d_A-d_2)\,g(s),\qquad
	g(s)=\begin{cases}1-(1-s)^p & \text{forma \texttt{:fit} (defecto: cóncava, sube rápido)},\\ s^p & \text{forma \texttt{:power}},\end{cases}
	\tag{6.8}
```

``p=1`` es una pared recta inclinada y ``p=2`` una curva parabólica.

### [6.2.2 Del forjado real al modelo: dibujos](@id cap-sec-dibujos-geometria)

La figura 6.2 muestra el techo real: un forjado reticular de casetones troncopiramidales y, colgado de los nervios, el falso techo de placas de ``600\times600`` mm sobre perfilería vista. Entre ambos queda el plenum, cuya profundidad varía en las dos direcciones del plano.

![Figura](../assets/diagramas/forjado.svg)

*Figura 6.2. Techo real del aula (esquema; proporciones exageradas para que se vean los nervios). (a) Forjado reticular visto desde abajo: retícula de nervios y casetones troncopiramidales de boca ``a_b`` y fondo ``a_t``, con periodo ``M`` en las dos direcciones. (b) Conjunto cortado por el plano A–A: forjado, plenum, cuelgues y falso techo de placas porosas. Las profundidades se miden desde las placas: ``d_2`` hasta la cara inferior de los nervios y ``d_A`` hasta el fondo de los casetones.*

**Distribución de profundidades por área.**  Lo que ve la onda que entra por las placas no es la forma exacta del casetón sino, en primera aproximación, *qué fracción del techo tiene encima cada profundidad de aire*. Se define la curva hipsométrica del plenum

```math
A(d)=\frac{\text{área en planta con profundidad}\le d}{M^2},\qquad 0\le A\le 1 .
```

En un casetón troncopiramidal de paredes rectas, la sección horizontal a una profundidad ``d\in[d_2,d_A]`` es un cuadrado de lado

```math
a(d)=a_b-(a_b-a_t)\,\frac{d-d_2}{d_A-d_2},\qquad\text{así que}\qquad A(d)=1-\frac{a(d)^2}{M^2}.
```

En ``d=d_2`` salta de 0 a ``f_v=1-(a_b/M)^2`` (toda la superficie bajo los nervios) y en ``d=d_A`` llega a ``f_v+f_2=1-(a_t/M)^2``; el resto, ``1-f_v-f_2``, está exactamente a ``d_A``. Invirtiendo con la coordenada normalizada de la transición ``s=(A-f_v)/f_2\in[0,1]``:

```math
\boxed{g_{\mathrm{casetón}}(s)=\frac{d-d_2}{d_A-d_2}=\frac{a_b-\sqrt{a_b^2-(a_b^2-a_t^2)\,s}}{a_b-a_t}}
	\tag{6.11}
```

Es la función ``g(s)`` de (6.8) que corresponde a un casetón real. Sus pendientes en los extremos son ``g'(0)=\frac{a_b+a_t}{2a_b}<1`` y ``g'(1)=\frac{a_b+a_t}{2a_t}>1``: ligeramente convexa. Con la geometría de referencia (``f_v=0{,}15``, ``f_2=0{,}50``, es decir ``a_b/M=0{,}922`` y ``a_t/M=0{,}592``) las pendientes son 0,82 y 1,28; la rampa ``p=1`` se separa de (6.11) como mucho ``0{,}055`` (en profundidad normalizada) y la forma `:power` con ``p\approx1{,}15`` como mucho ``0{,}014``. La forma `:fit` con ``p=2`` es cóncava y se separa en sentido contrario. La figura 6.3 lo muestra.

![Figura](../assets/graficas/hipsometrica.png)

*Figura 6.3. (a) Fracciones de área de un módulo del forjado: nervios (``f_v``), paredes inclinadas (``f_2``) y fondo del casetón. (b) Profundidad del plenum frente a la fracción de área acumulada para la geometría de referencia (``d_2=0{,}50`` m, ``d_A=0{,}86`` m, ``f_v=0{,}15``, ``f_2=0{,}50``): casetón real, rampa del modelo (``p=1``) y curva parabólica (``p=2``).*

**Del corte geométrico al corte del modelo.**  La figura 6.4 compara tres secciones con la misma anchura de celda. El corte geométrico A–A (a) no sirve directamente: por el centro del casetón el nervio ocupa solo ``1-a_b/M\approx{}``8 % de la anchura y el fondo ``a_t/M\approx{}``59 %, mientras que en área son el 15 % y el 35 %. Los modelos 2D usan un **corte equivalente** (b) que reproduce la curva hipsométrica: la anchura de cada tramo es proporcional a su fracción de *área*, los nervios se reparten en los dos bordes de la celda (como en `CavAc` y en el FEM con `--mirror`) y la clave queda en el centro. El modelo de columnas (c) usa la misma distribución de profundidades pero separa el plenum en columnas estancas, sin comunicación lateral.

![Figura](../assets/diagramas/cortes.svg)

*Figura 6.4. Tres secciones de la misma celda con la orientación real (forjado arriba, placas abajo; `CavAc` y el FEM la dibujan invertida, con ``y`` hacia el fondo). (a) Sección geométrica. (b) Sección equivalente por áreas de los modelos 2D, para ``f_v=0{,}15``, ``f_2=0{,}50`` y ``p=1``. (c) Columnas independientes: la misma distribución de profundidades, separadas por paredes rígidas ficticias, sin acoplamiento lateral.*

!!! warning "Limitación del paso 3D ``\rightarrow`` 2D"
    El corte equivalente conserva la distribución de profundidades por área, pero no la conectividad: en el forjado real cada casetón está cerrado por nervios en sus cuatro lados, mientras que en la celda 2D los nervios son franjas infinitas en la dirección perpendicular al dibujo. El acoplamiento lateral que calcula `CavAc` es el de una sola dirección. Las hipótesis de nervio compartido y de borde (`Ext`) y la elección de ``L_p`` son las palancas disponibles para compensarlo.

### 6.2.3 Columnas independientes (`depth_profile`)

En el modelo de columnas cada fracción del techo ve un plenum uniforme de su profundidad y las absorciones se suman por áreas:

```math
\boxed{\alpha=\sum_j w_j\,\alpha\bigl(d_j\bigr)}
	\tag{6.12}
```

`depth_profile(dA, f2, d2, fv; p)` devuelve los pares ``(d_j,w_j)``:

- ``(d_A,\ 1-f_v-f_2)`` bajo la clave; ``(d_2,\ f_v)`` bajo el nervio (``d_2\leftarrow\min(d_2,d_A)``);
- la transición se integra con Gauss–Legendre de 4 puntos en ``t\in[0,1]``: ``d=d_2+(d_A-d_2)\bigl(1-(1-t_k)^p\bigr)``, peso ``f_2w_k``, con ``t_k=\tfrac12\mp\tfrac12\{0{,}8611363116;\ 0{,}3399810436\}`` y ``w_k=\tfrac12\{0{,}3478548451;\ 0{,}6521451549\}``;
- los pesos se normalizan a suma 1; si ``f_2\le10^{-4}`` y ``f_v\le10^{-4}`` se devuelve solo ``(d_A,1)``.

El optimizador tiene su propia copia con tres formas (`PROFILE`): `:curve` (la anterior), `:ramp` (Simpson de 3 puntos en una rampa lineal, pesos ``1/6,4/6,1/6``) y `:discrete` (dos escalones ``(d_A,1-f_2)``, ``(d_2,f_2)``).

## [6.3 Cuadraturas angulares](@id cap-sec-cuadraturas)

### 6.3.1 Gauss–Legendre compuesto

`CavAc.gauss_legendre01(n)` obtiene los nodos y pesos de Gauss–Legendre en ``[0,1]`` por el método de Golub–Welsch: autovalores de la matriz de Jacobi simétrica tridiagonal con diagonal nula y subdiagonal ``\beta_k=k/\sqrt{4k^2-1}``; los nodos son ``(\lambda_i+1)/2`` y los pesos el cuadrado de la primera componente de cada autovector. Se guardan en una caché protegida por un cerrojo. `composite_gl(a, b; npan, order)` reparte ``[a,b]`` en `npan` paneles de `order` nodos (los pesos suman ``b-a``).

### 6.3.2 Paris como media uniforme en ``u=\sin^2\theta``

Como ``\sin\theta\cos\theta\,\dd\theta=\tfrac12\dd(\sin^2\theta)``, el promedio de Paris (2.2) es una **media uniforme** en ``u=\sin^2\theta\in[0,\sin^2\theta_{\max}]``:

```math
\bar\alpha_{\mathrm P}=\frac{1}{u_{\max}}\int_0^{u_{\max}}\alpha\bigl(\arcsin\sqrt u\bigr)\dd u\approx\sum_i \frac{w_i}{u_{\max}}\,\alpha(\theta_i),\qquad \theta_i=\arcsin\sqrt{u_i}.
```

`paris_rule(thmax; npan, order)` aplica Gauss–Legendre compuesto en ``u`` y devuelve los ``\theta_i`` en grados y pesos que suman 1. Esto evita el peso ``\sin2\theta``, que se anula en los extremos y desperdicia nodos con la regla del trapecio.

### 6.3.3 Promedio ponderado

`weighted_rule` aplica Gauss–Legendre compuesto en ``\theta\in[\theta_{\min},\theta_{\max}]``; los pesos se multiplican por ``w(\theta)`` de (2.3) y se normaliza por su suma.

### 6.3.4 Número de paneles automático (`auto_panels`)

Con reacción extendida ``\alpha(\theta)`` oscila con la fase ``k d\cos\theta`` del plenum. La variación de fase entre los extremos del intervalo a la frecuencia máxima es ``\Delta\varphi=2\pi f_{\max}d\,|\cos\theta_{lo}-\cos\theta_{hi}|/c_0``, y se exige como mucho ``\pi`` radianes por panel (unos 8 nodos por oscilación):

```math
n_{\mathrm{pan}}=\max\Bigl(n_{\min},\ \Bigl\lceil\frac{\Delta\varphi}{\pi}\Bigr\rceil\Bigr).
```

Con reacción local o sin plenum basta ``n_{\min}`` (`alpha_weighted`: ``\lceil(\theta_{\max}-\theta_{\min})/20^\circ\rceil``; `alpha_diffuse`: 3). Con 4 nodos por panel, la reacción local necesita 8–16 ángulos frente a unos 300 de la regla del trapecio antigua.

### 6.3.5 Regla del trapecio (compatibilidad)

Si se pasa `dtheta_deg` (o `rule = :trapecio` en `CavAc`) se usa la regla del trapecio con paso fijo sobre ``w(\theta)`` (o ``\sin\theta\cos\theta`` para Paris), descartando nodos de peso ``<10^{-4}w_{\max}``. El optimizador la usa en el modelo de columnas y en la ficha (paso ``2^\circ``); en la cavidad acoplada usa Gauss (`FIT_RULE=gauss`).

## 6.4 Cálculo completo desde la interfaz (`compute_alpha`)

![Figura](../assets/diagramas/compute_alpha.svg)

*Flujo de `compute_alpha`. La incidencia (`:normal`, `:oblicua`, `:ponderada`, `:difusa`) decide qué promedio se aplica en cada rama.*

Los campos de la interfaz se agrupan en `MATERIAL_FIELDS`, `SKELETON_FIELDS`, `ANGLE_FIELDS`, `MIX_FIELDS`, `COUPLED_FIELDS`, `SIMULATION_FIELDS` y `DP_FIELDS`; cada entrada es (clave, etiqueta, valor por defecto) y `default_params()` construye la `NamedTuple` inicial, que luego se modifica con `merge`. `film_de_params(p)` traduce `film_par` (1/0) a `:paralelo`/`:serie`; los JSON antiguos sin esa clave quedan en serie. `titulo(p, dp)` genera el texto descriptivo del cálculo.
