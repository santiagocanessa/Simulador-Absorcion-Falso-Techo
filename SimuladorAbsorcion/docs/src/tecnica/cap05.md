# [5. La cara de la placa: película y cara por áreas](@id cap-cap-cara)

La placa no se ve igual desde la cámara reverberante del fabricante que desde el aula: en el ensayo ISO 354 la cara expuesta es la *de fábrica* (velo/pintura de serie) y en el aula las placas están *repintadas*. La cara se modela como una impedancia ``Z_f`` en serie en la superficie del aula de la losa. Toda llamada pasa por `film_impedance(Rf, ms, ``\omega``; film)`, donde `film` es un `Symbol` (`:serie` o `:paralelo`) o un objeto `CaraAreas`.

## 5.1 Película en serie y en paralelo

```math
\begin{align*}
\text{\texttt{:serie}}\quad &Z_f=R_f+\ii\omega m_s,
	\tag{5.1}\\
	\text{\texttt{:paralelo}}\quad &Z_f=\frac{R_f\cdot\ii\omega m_s}{R_f+\ii\omega m_s}\quad(\text{y } Z_f=0 \text{ si } R_f=0 \text{ o } m_s=0).
	\tag{5.2}
\end{align*}
```

- La película **en serie** es una lámina estanca y continua: a alta frecuencia domina ``\ii\omega m_s`` y la absorción cae como ``1/f^2`` (ley de masa).
- La película **en paralelo** es permeable (poros y fisuras abiertos, cantos sin pintar): el aire pasa por la resistencia ``R_f`` mientras la película se mueve como una masa ``m_s``. En graves es transparente (``Z_f\to\ii\omega m_s\to0``) y en agudos tiende a ``R_f``, lo que da una **meseta** de ``\alpha`` en 1{,}6–4 kHz como la del residuo medido.

## [5.2 Cara por áreas (`CaraAreas`)](@id cap-sec-cara-areas)

Es la alternativa física a la película en paralelo, con parámetros medibles (una foto de la cara da ``\tau`` y ``b``; pesar la placa, ``m``). Una fracción ``\tau`` de la cara son rendijas (fisuras o poros de la piel) de anchura ``b`` y profundidad ``t`` que comunican el aire del aula con el núcleo poroso; el resto, ``1-\tau``, es piel densa pintada, estanca, que se mueve como una masa. Esta sección deduce el modelo entero: el flujo dentro de una rendija (solución de Stinson), el paso de una rendija a la cara completa, sus regímenes y límites, su equivalencia con la película en paralelo y cómo se integra en cada modelo de absorción.

![Figura](../assets/diagramas/cara_areas.svg)

*Figura 5.1. Cara por áreas (sección transversal, no a escala). Rendijas de anchura ``b`` (en azul, con el perfil de velocidad de Poiseuille–Stinson) separadas por tramos de piel pintada; el periodo es ``a=b/\tau``. Las rendijas conducen el aire del aula al núcleo; la piel se mueve como un bloque.*

### 5.2.1 Hipótesis

1. **Homogeneización**: el periodo ``a=b/\tau`` (decenas de ``\mu``m) es mucho menor que la longitud de onda en el aire y que el espesor ``h`` de la losa. La cara se describe entonces por una sola impedancia *local* ``Z_f=\Delta p/\bar v``, igual para todos los armónicos de Floquet y todos los ángulos.
2. **Rendija corta**: ``kt\ll1`` (``t\approx2`` mm, ``kt\approx0{,}15`` a 4 kHz), así que el aire de la rendija es incompresible: el caudal que entra por arriba sale por abajo y la rendija es un elemento de masa y resistencia, sin rigidez. Por la misma razón los efectos térmicos (que solo intervienen en la compresibilidad) se desprecian.
3. **Rendija plano-paralela**: la longitud de la fisura en la tercera dirección es mucho mayor que ``b`` (flujo 2D entre dos planos), con paredes rígidas y condición de no deslizamiento.
4. **Piel como masa libre**: sin rigidez a flexión ni unión elástica con el núcleo; solo la mueve la diferencia de presión entre sus dos caras.
5. **Ramas en paralelo**: rendijas y piel ven la misma diferencia de presión ``\Delta p=p_{\mathrm{aula}}-p_r`` y no interactúan entre sí más que por ella.

### 5.2.2 Flujo en una rendija: solución de Stinson

Sea ``\xi\in[-b/2,\,b/2]`` la coordenada transversal y ``z`` la de la profundidad. El flujo oscilante es paralelo, ``\mathbf u=u(\xi)\,\mathbf e_z``, y la ecuación de Navier–Stokes linealizada con ``e^{+\ii\omega t}`` queda

```math
\ii\omega\rho_0\,u=-\frac{\partial p}{\partial z}+\eta\,\frac{\dd^2u}{\dd\xi^2},\qquad u(\pm b/2)=0,
	\tag{5.3}
```

con ``\partial p/\partial z`` uniforme en la sección (por H2 y H3). Escribiendo ``G=-\partial p/\partial z`` y ``\kappa^2=\ii\omega\rho_0/\eta``, es una ecuación lineal de segundo orden, ``u''-\kappa^2u=-G/\eta``, cuya solución par que se anula en las paredes es

```math
\boxed{u(\xi)=\frac{G}{\ii\omega\rho_0}\left[1-\frac{\cosh(\kappa\xi)}{\cosh(\kappa b/2)}\right]}
	\tag{5.4}
```

El primer término es el flujo inercial “de pistón” y el segundo la capa límite viscosa que lo frena junto a las paredes. Promediando en la sección, ``\frac1b\int_{-b/2}^{b/2}\cosh(\kappa\xi)\dd\xi=\frac{\sinh(\kappa b/2)}{\kappa b/2}``, y con ``s=\kappa b/2``:

```math
\langle u\rangle=\frac{G}{\ii\omega\rho_0}\left[1-\frac{\tanh s}{s}\right],\qquad s=\frac b2\sqrt{\frac{\ii\omega\rho_0}{\eta}}.
```

Se define la **densidad efectiva** de la rendija como la que hace que el aire se comporte como un fluido sin viscosidad, ``\ii\omega\rho_r\langle u\rangle=-\partial p/\partial z``:

```math
\boxed{\rho_r(\omega)=\frac{\rho_0}{1-\tanh(s)/s}}
	\tag{5.6}
```

Es exacta dentro de H2–H3: no hay ningún parámetro ajustado, a diferencia del modelo JCAL del núcleo.

### 5.2.3 Impedancia de una rendija

Integrando a lo largo de la profundidad ``t`` (por H2, ``\langle u\rangle`` no depende de ``z``) y añadiendo la masa de aire que arrastran los extremos:

```math
\boxed{Z_r=\frac{\Delta p}{\langle u\rangle}=\ii\omega\rho_r(\omega)\,t+\ii\omega\rho_0\,\delta_e},\qquad
	\delta_e=\frac{2b}{\pi}\ln\frac{1}{\sin(\pi\tau/2)} .
	\tag{5.7}
```

``Z_r`` es una impedancia *por unidad de área abierta* (relaciona ``\Delta p`` con la velocidad media dentro de la rendija). ``\delta_e`` es la corrección de extremos de una red periódica de rendijas, la suma de las dos bocas (``\tfrac b\pi\ln\frac1{\sin(\pi\tau/2)}`` en cada una): representa la distorsión del flujo al contraerse desde toda la cara hacia la rendija y al expandirse otra vez. Tiende a 0 cuando ``\tau\to1`` (no hay contracción) y crece logarítmicamente cuando ``\tau\to0``.

### 5.2.4 Regímenes de la rendija

El parámetro ``|s|=\frac b2\sqrt{\omega\rho_0/\eta}=b/(\sqrt2\,\delta_v)`` compara la anchura con el espesor de la capa límite viscosa ``\delta_v=\sqrt{2\eta/(\omega\rho_0)}``.

**Régimen viscoso (``|s|\ll1``, capa límite más ancha que la rendija).**  Con ``\tanh s=s-\frac{s^3}{3}+\frac{2s^5}{15}-\frac{17s^7}{315}+\dots``,

```math
1-\frac{\tanh s}{s}=\frac{s^2}{3}-\frac{2s^4}{15}+\frac{17s^6}{315}-\dots
	=\frac{s^2}{3}\Bigl(1-\frac25s^2+\frac{17}{105}s^4-\dots\Bigr),
	\tag{5.8}
```

```math
\rho_r=\frac{3\rho_0}{s^2}\Bigl(1+\frac25s^2+\mathcal O(s^4)\Bigr)=\frac{12\eta}{\ii\omega b^2}+\frac65\rho_0+\mathcal O(s^2),
```

```math
\boxed{Z_r\simeq\underbrace{\frac{12\eta t}{b^2}}_{\text{Poiseuille}}+\ii\omega\underbrace{\Bigl(\frac65\rho_0t+\rho_0\delta_e\Bigr)}_{\text{masa}}}
```

El término real es la resistencia de Poiseuille de una rendija plana (perfil parabólico) y el factor ``6/5`` es la corrección de la energía cinética del perfil parabólico frente a uno uniforme.

**Régimen inercial (``|s|\gg1``, capa límite delgada).**  ``\tanh s\to1`` y ``\rho_r\simeq\rho_0(1+1/s)``, de donde

```math
Z_r\simeq\ii\omega\rho_0(t+\delta_e)+\frac{2t}{b}\sqrt{\ii\omega\rho_0\eta}
	=\ii\omega\rho_0(t+\delta_e)+\frac tb\sqrt{2\omega\rho_0\eta}\,(1+\ii):
```

masa del aire más una resistencia que crece como ``\sqrt\omega`` (pérdidas en la capa límite).

**Frecuencia de transición.**  ``|s|=1`` ocurre en

```math
f_v=\frac{2\eta}{\pi\rho_0b^2},
```

que para ``b=22~\mu``m es ``\approx21{,}6`` kHz y para ``b=50~\mu``m ``\approx4{,}2`` kHz. Con las anchuras que salen del ajuste, **en todo el rango de interés (100–5000 Hz) las rendijas están en régimen viscoso** y la expresión de Poiseuille es casi exacta; la solución completa de Stinson solo importa para rendijas anchas.

**Evaluación numérica.**  Para ``|s|`` pequeño la resta ``1-\tanh(s)/s`` cancela cifras (el error relativo es del orden de ``\varepsilon_{\mathrm{máq}}/|s|^2``). `_uno_menos_tanh` usa la serie (5.8) hasta ``s^6`` si ``|s|<0{,}1`` (error de truncación ``\sim|s|^8``, muy por debajo de ``10^{-8}``) y la expresión directa en otro caso; el autotest (grupo CA) comprueba la continuidad en ``|s|=0{,}1`` (``<10^{-5}``) y el límite viscoso.

### 5.2.5 De una rendija a la cara completa

Con la misma ``\Delta p`` en las dos ramas (H5), la velocidad media de la cara es la media por áreas de la del aire en las rendijas y la de la piel:

```math
\bar v=\tau\,\langle u\rangle+(1-\tau)\,v_{\mathrm{piel}}
	=\tau\frac{\Delta p}{Z_r}+(1-\tau)\frac{\Delta p}{\ii\omega m}
	\quad\Longrightarrow\quad
	\boxed{\frac1{Z_f}=\frac{\tau}{Z_r}+\frac{1-\tau}{\ii\omega m}}
	\tag{5.13}
```

donde ``m`` es la masa de la piel *por unidad de área de piel* y ``\bar v`` es también la velocidad con la que el aire entra en el núcleo (por conservación del caudal y H1, el reparto bajo la cara se uniformiza en una distancia del orden de ``a\ll h``). Es una suma de admitancias: la cara es la conexión en paralelo de la rama “rendijas” (admitancia ``\tau/Z_r``) y la rama “piel” (admitancia ``(1-\tau)/(\ii\omega m)``).

- **Masa aparente de la piel.** La rama de la piel es ``1/(\ii\omega\,m_s)`` con ``m_s=m/(1-\tau)``: como la piel solo ocupa una fracción ``1-\tau`` de la cara pero la velocidad se promedia sobre toda ella, *parece* más pesada de lo que es.
- **Pasividad.** ``\RE\bigl(1/Z_r\bigr)\ge0`` porque ``\RE Z_r\ge0`` (la viscosidad solo disipa: en (5.4) la potencia ``\RE(\Delta p\,\overline{\langle u\rangle})`` es ``\eta\int|u'|^2\ge0``) y la rama de la piel es puramente imaginaria; la suma de admitancias de parte real no negativa da ``\RE Z_f\ge0`` (autotest CA).
- **Casos límite.** ``m=0``: la piel no ofrece resistencia, la cara es transparente, ``Z_f=0``. ``\tau=0``: membrana estanca, ``Z_f=\ii\omega m``. ``\tau\to1``: solo rendijas, ``Z_f=Z_r``.

### 5.2.6 Equivalencia con la película en paralelo

En régimen viscoso, sustituyendo ``Z_r\simeq R_r+\ii\omega M_r`` en (5.13):

```math
\frac1{Z_f}=\frac{1}{(R_r+\ii\omega M_r)/\tau}+\frac{1}{\ii\omega\,m/(1-\tau)}
	\quad\Longrightarrow\quad
	Z_f\simeq\bigl(R_f+\ii\omega m_o\bigr)\,\big\|\,\ii\omega m_s,
```

```math
\boxed{R_f=\frac{12\eta t}{b^2\tau},\qquad m_s=\frac{m}{1-\tau},\qquad m_o=\frac{\tfrac65\rho_0t+\rho_0\delta_e}{\tau}}
```

Es la película en paralelo (5.2) más una pequeña masa ``m_o`` en serie con la resistencia (unos pocos g/m``^2`` frente a ``m_s\sim10^2`` g/m``^2``). `cara_equivalente` devuelve ``R_f`` y ``m_s`` para los informes y para las columnas `Rf_Rayl`/`ms_kgm2` de `_layer.csv` (la impedancia que usan los modelos es siempre la exacta, columnas `Re_Zf`/`Im_Zf`).

**Comportamiento en frecuencia.**  Despreciando ``m_o``, ``Z_f=\dfrac{R_f\,\ii\omega m_s}{R_f+\ii\omega m_s}`` es un filtro de primer orden con frecuencia de corte

```math
f_c=\frac{R_f}{2\pi m_s}=\frac{12\eta t\,(1-\tau)}{2\pi b^2\tau\,m}.
```

Por debajo de ``f_c``, ``Z_f\simeq\ii\omega m_s`` es pequeña y la cara es casi transparente: el aire entra en el núcleo arrastrando la piel. Por encima, la piel se queda quieta por su inercia, todo el caudal pasa por las rendijas y ``Z_f\to R_f``: es la **meseta** de agudos. Como ``R_f`` se suma en serie a una impedancia del orden de ``Z_0``, la absorción en agudos queda limitada aproximadamente por ``4\,\RE(Z)Z_0/|Z+Z_0|^2`` con ``\RE Z\gtrsim R_f``: el cociente ``R_f/Z_0`` fija la altura de la meseta. No hay resonancia: las dos ramas son una masa y una resistencia(+masa).

### 5.2.7 Ejemplo numérico

Con los valores del mejor `:conjunto` del 20-11-2026 (los que `:geometria` usa como punto de partida): ``\tau=0{,}60``, ``b=22~\mu``m, ``t=2`` mm, ``m=64`` g/m``^2``, y el aire del aula (``\rho_0=1{,}109`` kg/m``^3``, ``\eta=1{,}82\cdot10^{-5}`` Pa s, ``Z_0\approx382`` Rayl):

```math
\begin{gather*}
R_f\approx1504~\mathrm{Rayl}\approx3{,}9\,Z_0,\qquad m_s=160~\mathrm{g/m^2},\qquad m_o\approx4{,}4~\mathrm{g/m^2},\\
\delta_e\approx3~\mu\mathrm m,\qquad f_c\approx1{,}5~\mathrm{kHz},\qquad f_v\approx21{,}6~\mathrm{kHz}.
\end{gather*}
```

| ``f`` [Hz] | ``\vert s\vert `` | ``Z_f/Z_0`` exacta (Stinson) | ``Z_f/Z_0`` equivalente ``R_f\,\vert \,\ii\omega m_s`` |
|:--- |:--- |:--- |:--- |
| 125 | 0,076 | ``0{,}027+0{,}327\,\ii`` | ``0{,}027+0{,}327\,\ii`` |
| 250 | 0,108 | ``0{,}107+0{,}640\,\ii`` | ``0{,}107+0{,}640\,\ii`` |
| 500 | 0,152 | ``0{,}393+1{,}181\,\ii`` | ``0{,}396+1{,}184\,\ii`` |
| 1000 | 0,215 | ``1{,}195+1{,}811\,\ii`` | ``1{,}216+1{,}819\,\ii`` |
| 2000 | 0,304 | ``2{,}437+1{,}916\,\ii`` | ``2{,}525+1{,}889\,\ii`` |
| 4000 | 0,430 | ``3{,}292+1{,}483\,\ii`` | ``3{,}455+1{,}292\,\ii`` |

*Impedancia de la cara de fábrica del ejemplo. La equivalente difiere menos de un 5 % hasta 4 kHz; la diferencia viene de ``m_o`` y de los términos ``\mathcal O(s^2)``.*

La figura 5.2 muestra la misma impedancia en todo el espectro. Se ven las dos frecuencias características: ``f_c``, donde la piel deja de moverse y la parte real sube hasta la meseta ``R_f/Z_0``, y ``f_v``, donde la capa límite viscosa se hace más estrecha que la rendija y el modelo equivalente (Poiseuille) deja de valer. Entre medias la exacta y la equivalente casi coinciden; la diferencia que se abre en la parte imaginaria por encima de unos 3 kHz es la masa ``m_o`` y la inercia del aire de la rendija, que la película en paralelo no tiene.

![Figura](../assets/graficas/cara_zf.png)

*Figura 5.2. Impedancia de la cara de fábrica del ejemplo (``\tau=0{,}60``, ``b=22~\mu``m, ``t=2`` mm, ``m=64`` g/m``^2``, aire del aula a 21,5 °C y 93,7 kPa) frente a la frecuencia, normalizada por ``Z_0``. Las curvas se calculan con `cara_impedance` y `film_impedance` al generar la web. Por debajo de ``f_c`` manda la rama de la piel; por encima, la de las rendijas. ``f_v`` queda muy por encima del rango de interés: en él las rendijas están siempre en régimen viscoso.*

### 5.2.8 Cómo se integra en los modelos

La cara es un elemento en serie en la superficie del aula de la losa: ``p_{\mathrm{aula}}=p_r+Z_f\,v_r``, ``v_{\mathrm{aula}}=v_r``. En forma de matriz de transferencia, la cadena completa cara + capa es

```math
\begin{pmatrix}p_{\mathrm{aula}}\\ v\end{pmatrix}=
	\underbrace{\begin{pmatrix}1 & Z_f\\ 0 & 1\end{pmatrix}}_{\text{cara}}
	\underbrace{\begin{pmatrix}\mathsf A & \mathsf B\\ \mathsf C & \mathsf A\end{pmatrix}}_{\text{núcleo, ec.~\eqref{eq:abcd}}}
	\begin{pmatrix}p_c\\ v_c\end{pmatrix}
	=\begin{pmatrix}\mathsf A+Z_f\mathsf C & \mathsf B+Z_f\mathsf A\\ \mathsf C & \mathsf A\end{pmatrix}\begin{pmatrix}p_c\\ v_c\end{pmatrix}.
```

Por H1, ``Z_f`` es la misma para todos los armónicos, de modo que en cada modelo aparece exactamente en el mismo sitio:

![Figura](../assets/diagramas/cara_codigo.svg)

*Recorrido de la cara por áreas por el código. Un solo punto de entrada (`film_impedance`) garantiza que la GUI, el optimizador y el FEM usan la misma ``Z_f``.*

- **Modelo de columnas y ficha**: se suma a la impedancia de superficie de la losa de Biot (6.1), ``Z_s=p_0/v_0+Z_f``, y entra en ``R(\theta)`` (6.4).
- **Cavidad acoplada**: en la capa exacta, ``D_d=\mathsf A+\mathsf BY+Z_fN_m`` (sección [7.6.2](@ref cap-sec-capa-exacta)): es la fila superior de la matriz anterior aplicada a ``v_c=Yp_c``.
- **FEM**: en `solve_frequency_capa` se suma a la impedancia de radiación de cada armónico, ``Z_t=Z_f+Z_{rm}`` (sección [10.3.5](@ref cap-sec-fem-capa)).

### 5.2.9 Repintura e identificabilidad

Con el mapa del aula ``(\tau k_\tau,\ bk_b,\ t+\Delta m/\rho_p,\ m+\Delta m)``, los parámetros equivalentes cambian así:

```math
\frac{R_f^{\mathrm{aula}}}{R_f^{\mathrm{fab}}}=\frac{1+\Delta m/(\rho_pt)}{k_\tau\,k_b^2},\qquad
	m_s^{\mathrm{aula}}=\frac{m+\Delta m}{1-\tau k_\tau}.
```

Cerrar rendijas (``k_\tau<1``) sube ``R_f`` como ``1/k_\tau``; estrecharlas (``k_b<1``) como ``1/k_b^2``, el efecto más fuerte; el engrosamiento de la piel (``\Delta m/\rho_p``, unas decenas de ``\mu``m por mano) es secundario. A la vez la piel pesa más y ocupa más área, con lo que ``m_s`` sube y ``f_c`` baja.

En régimen viscoso la cara depende de sus cuatro parámetros casi solo a través de dos combinaciones, ``R_f\propto t/(b^2\tau)`` y ``m_s=m/(1-\tau)``; ``\tau`` y ``b`` por separado solo se notan en ``m_o``, en ``\delta_e`` y en los términos ``\mathcal O(s^2)``, que son pequeños (tabla anterior). Por eso **no se pueden identificar a la vez** ``\tau``, ``b`` y ``t`` a partir de ``\alpha``: los planes fijan ``t=2`` mm (`CJ_TF`) y el informe de dispersión suele marcar ``\tau`` y ``b`` como “poco identificables” aunque ``R_f`` y ``m_s`` estén bien determinados. Para separarlos hace falta una medida directa de la cara (foto para ``\tau`` y ``b``, pesada para ``m``).

## [5.3 Las dos caras en el optimizador](@id cap-sec-caras-fit)

| **Modelo** | **Ficha (cara de fábrica)** | **Aula (cara repintada)** |
|:--- |:--- |:--- |
| película (`cara = :pelicula`) | ``R_{f,\mathrm{fab}}\,\vert \,\ii\omega m_{s,\mathrm{fab}}`` (siempre en paralelo; PSPACE 25–26; 0 = sin cara) | con `aula_sobre_ficha`: ``R_f^{\mathrm{aula}}=R_{f,\mathrm{fab}}+\Delta R_f``, ``m_s^{\mathrm{aula}}=m_{s,\mathrm{fab}}+\Delta m_s`` (``\Delta\ge0``), topología `FILM`; si no, ``R_f``, ``m_s`` solos |
| por áreas (`cara = :areas`) | `CaraAreas```(\tau,\ b,\ t,\ m)`` (PSPACE 27–30) | `CaraAreas```(\tau k_\tau,\ b\,k_b,\ t+\Delta m/\rho_p,\ m+\Delta m)``, ``\rho_p=1400`` kg/m``^3`` (PSPACE 31–33) |

*Caras de la ficha y del aula según el modelo (`pelicula_ficha`, `pelicula_aula`, `film_aula`, `cara_ficha`, `cara_aula`).*

En el modelo por áreas la repintura deja abiertas solo una fracción ``k_\tau\le1`` de las rendijas, puede estrecharlas (``k_b\le1``, `CJ_ESTRECHA=1`) y añade masa ``\Delta m\ge0``, que además engrosa la piel (``\Delta m/\rho_p``). Por construcción la cara del aula **nunca es más abierta ni más ligera** que la de fábrica. El informe traduce ``\Delta m`` a “manos de pintura” de ``\sim65`` g/m``^2``.
