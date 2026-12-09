# [7. Cavidad acoplada 2D (`CavAc`)](@id cap-cap-cavac)

El modelo de columnas supone que cada punto del techo ve un plenum uniforme bajo él. En un forjado reticular eso no es cierto: el aire de la clave, el de las paredes inclinadas y el que queda bajo los nervios están conectados lateralmente, y la losa porosa es continua. `cavidad_acoplada.jl` (módulo `CavAc`) resuelve el plenum como una **cavidad bidimensional periódica** acoplada a la losa y radiando al aula mediante armónicos de Floquet. Es el modelo del aula en todos los planes actuales del optimizador.

## [7.1 Geometría de la celda](@id cap-sec-cavac-geom)

![Figura](../assets/diagramas/celda_cavac.svg)

*Figura 7.1. Celda periódica de `CavAc`. La capa superior ocupa toda la celda; el bolsillo (la zona bajo la clave y las paredes inclinadas) se discretiza en rebanadas horizontales cada vez más estrechas hacia el fondo. Las paredes de las rebanadas y el fondo son rígidos. ``y`` apunta hacia el fondo del plenum.*

`Geom(Lp, dA, d2, fv, f2, curvep, form)` es inmutable (se puede usar como clave de caché). `build_slices` construye las rebanadas:

```math
s_k^{\pm}=\tfrac{k-1}{n_c},\tfrac{k}{n_c},\quad s_k^m=\tfrac{s_k^-+s_k^+}2,\qquad
	w_k=2L_p\,(1-f_v-f_2\,s_k^m),\qquad h_k=(d_A-d_2)\bigl[g(s_k^+)-g(s_k^-)\bigr],
```

con ``g`` de (6.8). Casos especiales: si ``d_A-d_2\le10^{-6}`` o ``f_v\ge1`` no hay bolsillo (cavidad plana); si ``f_2<10^{-4}`` hay una única rebanada de anchura ``2L_p(1-f_v)`` y altura ``d_A-d_2``. Por construcción ``\sum_kh_k=d_A-d_2`` y las anchuras son positivas y decrecientes (autotest C2).

## 7.2 Bases modales

- **Rebanada** de anchura ``w`` (coordenada local ``\xi\in[0,w]``): modos de pared rígida

  ```math
  \varphi_n(\xi)=a_n\cos\frac{n\pi\xi}{w},\quad a_0=\frac1{\sqrt w},\ a_{n>0}=\sqrt{\frac2w},\qquad
  	\kappa_n=\sqrt{k_c^2-(n\pi/w)^2},
  ```

  con la rama ``\IM\kappa_n\le0`` (`ky`); en un corte exacto (``k^2=k_x^2``) se usa un suelo ``10^{-12}k^2`` para evitar una admitancia singular.
- **Capa superior y aula**: armónicos de Floquet de periodo ``L``,

  ```math
  \psi_m(x)=\frac{e^{-\ii k_{xm}x}}{\sqrt L},\qquad k_{xm}=k\sin\theta+\frac{2\pi m}{L},\quad m=-M_f,\dots,M_f,\qquad k_{ym}=\sqrt{k^2-k_{xm}^2}.
  ```

En cada base la admitancia modal ``Y`` relaciona los vectores de coeficientes de presión y velocidad (hacia ``+y``, hacia el fondo): ``\mathbf v=Y\mathbf p``. La admitancia característica de una base es diagonal, ``Y_c=\diag(\kappa_n/(\omega\rho_0))``.

## 7.3 Propagación estable de la admitancia (`propagate_Y`)

En un tramo uniforme de altura ``h``, cada modo es ``p=A\,e^{-\ii\kappa y}+B\,e^{\ii\kappa y}`` y, por Euler, ``v=Y_c(A\,e^{-\ii\kappa y}-B\,e^{\ii\kappa y})``. Si en la base del tramo ``\mathbf v=Y_b\mathbf p``, la onda reflejada es ``\mathbf B'=R_b\mathbf A'`` con

```math
R_b=(Y_c+Y_b)^{-1}(Y_c-Y_b).
```

Trasladando las amplitudes a la cara superior del tramo (``E=\diag e^{-\ii\kappa h}``):

```math
\boxed{R_t=E\,R_b\,E,\qquad Y_t=Y_c\,(I-R_t)(I+R_t)^{-1}}
	\tag{7.3}
```

Como ``\IM\kappa\le0``, ``|E|\le1``: solo aparecen exponenciales decrecientes y la recursión es estable aunque haya muchos modos evanescentes (la forma ingenua con ``\cot(\kappa h)`` desborda). Un fondo rígido es ``Y_b=0`` (``R_b=I``).

## 7.4 Pila de rebanadas (`slice_stack`)

Se recorre el bolsillo del fondo hacia arriba. En cada rebanada ``j`` se propaga ``Y`` con (7.3); en el escalón entre la rebanada ``j`` (estrecha) y la ``j-1`` (ancha), la presión es continua sobre la abertura estrecha y la velocidad es nula sobre el resto (pared rígida del escalón). Con la matriz de acoplo

```math
C_{mn}=\int\varphi_m^{\text{(estrecha)}}\,\varphi_n^{\text{(ancha)}}\dd x
	=a_ma_n\,\tfrac12\bigl[I(\alpha_m-\beta_n,-\psi)+I(\alpha_m+\beta_n,\psi)\bigr],
```

(``\alpha_m=m\pi/w_{\mathrm{e}}``, ``\beta_n=n\pi/w_{\mathrm a}``, ``\psi=\beta_n(w_{\mathrm a}-w_{\mathrm e})/2``, ``I(\gamma,\chi)=\int_0^{w_{\mathrm e}}\cos(\gamma\xi+\chi)\dd\xi`` con su límite para ``\gamma\to0``), las relaciones ``\mathbf p_{\mathrm e}=C\mathbf p_{\mathrm a}`` y ``\mathbf v_{\mathrm a}=C^T\mathbf v_{\mathrm e}`` dan

```math
\boxed{Y_{\mathrm a}=C^T\,Y_{\mathrm e}\,C}
```

Truncar ``C`` a ``N_f\times N_f`` equivale a usar menos modos. La matriz resultante, ``Y_{\mathrm{stack}}(f)``, es la admitancia del bolsillo entero en la base de la primera rebanada y **no depende del ángulo**: se calcula una sola vez por frecuencia (en paralelo sobre frecuencias) y se reutiliza para todos los ``\theta``.

## 7.5 Admitancia de la cavidad en el plano de la losa (`cavity_Y`)

1. **Proyección del bolsillo a Floquet.** La primera rebanada, centrada en ``L/2``, empieza en ``x_1=L/2-w_1/2``:

   ```math
   \begin{split}
   		D_{nm}&=\int_{x_1}^{x_1+w_1}\varphi_n^{(1)}(x-x_1)\,\psi_m(x)\dd x
   		=a_n\frac{e^{-\ii k_{xm}x_1}}{\sqrt L}\,\tfrac12\bigl[F(k_{xm}-\alpha_n)+F(k_{xm}+\alpha_n)\bigr],\\
   		F(\gamma)&=\int_0^{w_1}e^{-\ii\gamma\xi}\dd\xi .
   		\end{split}
   ```

   Con ``\mathbf p_{\mathrm{bolsillo}}=D\mathbf P`` y ``\mathbf V=D^H\mathbf v_{\mathrm{bolsillo}}``, la admitancia en la base de la capa superior es ``Y_b=D^HY_{\mathrm{stack}}D`` (el resto de la base de la capa superior, sobre los nervios, es rígido).
2. **Hipótesis de borde** (`Ext`: `PA`, `Re`, `me`): una admitancia uniforme equivalente por fugas a través del perímetro, ``Y_e=\dfrac{P_e/A_c}{R_e+\ii\omega m_e}``, que se suma a la diagonal de ``Y_b``.
3. **Nervio compartido** (`Rc`, `mc`, `wn`): el nervio que separa dos celdas vecinas transmite flujo a través de una impedancia ``Z_n=R_c+\ii\omega m_c``. La diferencia de presión entre una celda y su vecina (desfase de Bloch ``e^{-\ii k_{x0}L}``) produce una admitancia efectiva

   ```math
   Y_{\mathrm{nervio}}=\frac{1}{Z_n}\,\bigl|1-e^{-\ii k_{x0}L}\bigr|^2=\frac{2-2\cos(k_{x0}L)}{R_c+\ii\omega m_c},
   ```

   localizada en una franja de semianchura ``b=w_n/2`` (o ``(L-w_1)/2`` si ``w_n=0``) centrada en ``x=0\equiv L``. En la base de Floquet esa franja es la matriz de Toeplitz ``T_{mn}=\frac{2}{L}\frac{\sin(\Delta b)}{\Delta}``, ``\Delta=2\pi(m-n)/L`` (``T_{mm}=2b/L``), y se añade ``Y_b\mathrel{+}=Y_{\mathrm{nervio}}T``.
4. **Capa superior**: se propaga ``Y_b`` con (7.3) en la base de Floquet a lo largo de ``d_{\mathrm{top}}``, con ``k_{ym}`` con pérdidas. El resultado ``Y(\theta,f)`` es la admitancia de la cavidad vista desde la cara inferior de la losa.

Con todo a cero (`Ext()`) se recupera el modelo sin hipótesis extra.

## 7.6 Acoplamiento con la losa y el aula

En el aula (aire sin pérdidas) el campo incidente es el armónico ``m=0`` con amplitud unidad; los reflejados tienen amplitudes ``R_m``. Con ``Y_{c}^{\mathrm{aula}}=\diag(k_{ym}/(\omega\rho_0))``, la continuidad en la cara del aula de la losa da

```math
(Y_c^{\mathrm{aula}}+Y_{\mathrm{aire}})\,\mathbf R=(Y_c^{\mathrm{aula}}-Y_{\mathrm{aire}})\,\mathbf e_0,
```

donde ``Y_{\mathrm{aire}}`` es la admitancia vista desde el aula a través de la losa. La absorción es el flujo de energía que no vuelve en los órdenes propagantes:

```math
\boxed{\alpha(\theta,f)=1-\sum_{m:\ k_{ym}\in\mathbb R}\frac{\RE(k_{ym})}{\RE(k_{y0})}\,|R_m|^2}
	\tag{7.9}
```

**Qué son los órdenes ``m``.**  Un techo periódico de periodo ``L`` no refleja solo en la dirección especular: cada periodo rehace el campo con un desfase, y la onda reflejada es la suma de los armónicos de Floquet ``e^{-\ii k_{xm}x}`` con ``k_{xm}=k\sin\theta+2\pi m/L`` (como una red de difracción). Cada armónico tiene que cumplir la ecuación de Helmholtz en el aula, ``k_{xm}^2+k_{ym}^2=k^2``. Si ``|k_{xm}|<k``, ``k_{ym}`` es real y el orden *propaga*: sale del techo con un ángulo ``\sin\theta_m=k_{xm}/k`` y se lleva energía. Si ``|k_{xm}|>k``, ``k_{ym}`` es imaginaria y el orden es *evanescente*: decae como ``e^{-|k_{ym}|y}`` al alejarse del techo y no transporta energía al aula, aunque sí participa en el acoplamiento de la losa con la cavidad. Por eso la suma de (7.9) solo recorre los órdenes propagantes. La figura 7.2 lo dibuja para un caso típico; la construcción del círculo de radio ``k`` es la forma rápida de ver qué órdenes propagan.

![Figura](../assets/diagramas/floquet.svg)

*Figura 7.2. Armónicos de Floquet para ``L=0{,}8`` m (``L_p=0{,}4``), ``f=500`` Hz y ``\theta=45^\circ``: ``k=9{,}16`` rad/m, ``k\sin\theta=6{,}48`` rad/m y ``2\pi/L=7{,}85`` rad/m. Los ``k_{xm}`` forman un peine de paso ``2\pi/L`` que pasa por ``k\sin\theta``; propagan los que caen dentro del círculo de radio ``k`` (puntos llenos, ``m=0`` y ``m=-1``), y la altura del círculo sobre cada uno es su ``k_{ym}``. El orden ``m=-2`` (``k_{x,-2}=-9{,}23``) queda fuera por muy poco. Al bajar la frecuencia el círculo encoge y por debajo de ``f=c/(L(1+\sin\theta))\approx250`` Hz solo propaga el especular; al subirla entran más órdenes, y `modal_sizes` aumenta ``M_f`` para seguir incluyendo todos los propagantes y unos cuantos evanescentes.*

Hay tres modelos de losa (`alpha_ft`, despacho múltiple por el tipo):

### 7.6.1 Impedancia en serie (`ComplexF64`, `alpha_Y`)

La losa es un salto local ``p_{\mathrm{aula}}=p_c+Z_s v``. Con ``A=(I+Z_sY)Y_c^{\mathrm{aula}}``:

```math
(A+Y)\,\mathbf R=(A-Y)\,\mathbf e_0 .
```

Es el modelo antiguo (red en T sin rama paralelo, ``Z_s=2\ii Z_c\tan(k_ch/2)+Z_f``); hoy solo lo usan las pruebas y las referencias.

### [7.6.2 Capa exacta de fluido equivalente (`Layer`)](@id cap-sec-capa-exacta)

La losa es una capa homogénea de fluido equivalente, continua en toda la celda, tratada **de forma exacta armónico a armónico** (propagación oblicua ``k_z`` y rama paralelo incluidas). Para cada armónico, con ``k_{zm}=\sqrt{k_c^2-k_{xm}^2}``, ``Z_{zm}=\omega\rho/k_{zm}``, la matriz de transferencia de la capa (diagonal en Floquet porque la capa es lateralmente homogénea) es

```math
\begin{pmatrix}p_r\\ v_r\end{pmatrix}=
	\begin{pmatrix}\mathsf A & \mathsf B\\ \mathsf C & \mathsf A\end{pmatrix}
	\begin{pmatrix}p_c\\ v_c\end{pmatrix},\qquad
	\mathsf A=\cos(k_zh),\quad \mathsf B=\ii\omega\rho\,\frac{\sin(k_zh)}{k_z},\quad \mathsf C=\ii\,\frac{k_z^2}{\omega\rho}\,\frac{\sin(k_zh)}{k_z},
	\tag{7.11}
```

(con ``\sin(k_zh)/k_z\to h`` si ``|k_z|<10^{-12}``). Con ``\mathbf v_c=Y\mathbf p_c`` y la cara ``Z_f`` en la superficie del aula:

```math
N_m=\mathsf C+\mathsf AY,\qquad D_d=\mathsf A+\mathsf BY+Z_fN_m,\qquad Y_{\mathrm{aire}}=N_mD_d^{-1}.
```

En vez de invertir ``D_d`` se escribe ``\mathbf R=D_d\mathbf s`` y se resuelven dos sistemas con vector:

```math
\mathbf w=D_d^{-1}\mathbf e_0,\qquad (Y_c^{\mathrm{aula}}D_d+N_m)\,\mathbf s=Y_c^{\mathrm{aula}}\mathbf e_0-N_m\mathbf w,\qquad \mathbf R=D_d\mathbf s .
```

### 7.6.3 Losa de Biot con marco libre (`FrameLayer`, `biot_twoport`)

Para que el módulo de Young actúe en el aula acoplada (`FRAME=biot`), la losa se representa como un cuadripolo ``(p,v_t)`` de Biot con el esqueleto libre en ambas caras. En la cara posterior, con ``S_j=A_j+B_j`` y ``D_j=A_j-B_j``, se imponen el marco libre y ``(p_b,v_b)`` dados; en la delantera ``s_j=S_j\cos k_jh+\ii D_j\sin k_jh``, ``d_j=D_j\cos k_jh+\ii S_j\sin k_jh``:

```math
\sum_j g_jD_j=0,\ \ \sum_j g_jd_j=0,\ \ p_b=\sum_j z_{fj}D_j,\ \ v_b=\sum_jc_jS_j
\quad\Rightarrow\quad
p_f=\sum_jz_{fj}d_j,\ \ v_f=\sum_jc_js_j,
```

de donde salen ``T_{pp},T_{pv},T_{vp},T_{vv}`` resolviendo para ``(p_b,v_b)=(1,0)`` y ``(0,1)``. Para cada armónico ``k_j=\sqrt{\delta_j^2-k_{xm}^2}`` y las impedancias se escalan por ``\delta_j/k_j`` (exacto en la parte fluida, aproximado para la tensión del marco). Después se procede como con la capa: ``N_m=T_{vp}+T_{vv}Y``, ``D_d=T_{pp}+T_{pv}Y+Z_fN_m``. A ``k_x=0`` coincide con el sistema (6.1).

### [7.6.4 Construcción de la losa desde el núcleo (`slab_layers`)](@id cap-sec-capa-exacta-core)

`AbsorcionCore.slab_layers(bulk, h, Rf, ms; frame, film)` devuelve un vector de capas, una por frecuencia:

```math
\text{\texttt{:rigido}}:\quad \texttt{Layer}\bigl(\rho=\rho_{\mathrm{eq}},\ K=K_e/\phi_b,\ h,\ Z_f\bigr),\qquad
	\text{\texttt{:biot}}:\quad \texttt{FrameLayer}(\delta_j, Z_{jf}\mu_j, c_j, g_j, h, Z_f).
```

Con esta convención ``k_c^2=\omega^2\rho_{\mathrm{eq}}\phi_b/K_e`` y ``Z_c^2=\rho_{\mathrm{eq}}K_e/\phi_b``, que es exactamente la onda de fluido de Biot con marco rígido. La capa no depende de ``\theta``: se construye una vez. Es la misma función para la GUI, el optimizador y `_layer.csv` (entrada del FEM).

## 7.7 Tamaños modales adaptativos (`modal_sizes`)

`M` y `N` son **topes**; a baja frecuencia se usan menos modos. Con ``w_{\max}`` la rebanada más ancha y ``|\theta|_{\max}`` el mayor ángulo de la caché:

```math
\begin{align*}
N_f&=\operatorname{clamp}\Bigl(\Bigl\lceil\frac{2w_{\max}f}{c_0}\Bigr\rceil+n_{\mathrm{extra}},\ 2,\ N\Bigr),\\
	M_f&=\operatorname{clamp}\Bigl(\max\Bigl(\Bigl\lceil\frac{kL(1+\sin|\theta|_{\max})}{2\pi}\Bigr\rceil,\ \Bigl\lceil\frac{N_fL}{2w_1}\Bigr\rceil\Bigr)+m_{\mathrm{extra}},\ 1,\ M\Bigr).
\end{align*}
```

es decir: los modos propagantes de la rebanada más ancha más ``n_{\mathrm{extra}}=6`` evanescentes, y los armónicos propagantes y los que excita la primera rebanada más ``m_{\mathrm{extra}}=3``.
Sin bolsillo (``w`` vacío) los armónicos están desacoplados y basta ``M_f=0``. Con `adaptive=false` se usan ``N`` y ``M`` fijos.

## 7.8 Caché y pool (`CCache`, `build_cache`, `get_cache`)

![Figura](../assets/diagramas/cache_cavac.svg)

*Construcción y uso de la caché de la cavidad.*

- `CCache` guarda la geometría discretizada, ``N_f``, ``M_f``, las frecuencias, los nodos ``\theta`` (ordenados), ``Y_{\mathrm{stack}}(f)``, opcionalmente ``Y(\theta,f)``, ``\rho_0``, ``c_0``, ``\delta`` y `Ext`.
- Con `store_Y=true` se guarda todo ``Y(\theta,f)`` (memoria ``\propto n_\theta n_f(2M_f+1)^2``, decenas de MB) para evaluarlo muchas veces (no se usa en el ajuste actual: `build_ccache` usa `store_Y=false`). Con `false` se calcula bajo demanda en paralelo sobre frecuencias: poca memoria y una sola evaluación (GUI, ajuste).
- `get_cache` mantiene un **pool LRU**: la clave es `(Geom, nº de f, hash(f), nº de ``\theta``, hash(``\theta``), opciones ordenadas)`; si existe se reutiliza y si no se construye *fuera* del cerrojo (es lo caro) y se expulsa la más antigua por encima de `POOL_MAX` (4; el ajuste lo baja a 2, variable `POOL_MAX`).
- Los nodos ``\theta`` que pide una cuadratura deben estar en la caché: `find_theta` los busca por búsqueda binaria con tolerancia ``10^{-9}`` y da un error explícito si faltan. Por eso el ajuste genera los nodos de la caché con *la misma tupla de cuadratura* que usa al evaluar (`weighted_nodes`, `paris_nodes_for`).

## 7.9 Promedios angulares sobre la caché

`alpha_theta(cc, ``\theta``, zs)` evalúa un ángulo para todas las frecuencias (`zs` es un vector de `Layer`/`FrameLayer`/`ComplexF64` por frecuencia, o una función de ``\theta``). `alpha_paris_f` y `alpha_weighted_f` aplican la regla elegida (`:gauss`: sección [6.3](@ref cap-sec-cuadraturas); `:trapecio`: paso `dth`) evaluando cada nodo una sola vez (`_quad`, `_trapecio`). `alpha_normal_f` es ``\theta=0``.

## 7.10 Comprobaciones del modelo

El autotest (sección [11.1](@ref cap-sec-autotest)) verifica, entre otras cosas, que: con plenum plano (``d_A=d_2``, o ``f_v=1``) `CavAc` coincide con la solución analítica ``Z=Z_s-\ii\frac{Z_0}{\cos\theta}\cot(kd\cos\theta)`` con error ``<10^{-6}``; una capa de aire como losa equivale a un plenum de ``d+h``; ``0\le\alpha\le1`` con y sin pérdidas; una losa rígida da ``\alpha\to0``; ``\alpha(\theta)=\alpha(-\theta)``; la capa exacta coincide con el ABCD exacto y, a nivel de tercio, con Biot de marco rígido (``<0{,}02``); y la resolución rápida del ajuste (`CC_FAST`) difiere de la de referencia menos de ``0{,}02``.
