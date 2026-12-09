# [2. Convenciones y notación](@id cap-cap-notacion)

## 2.1 Convención armónica y signos

Todo el código usa la dependencia temporal ``e^{+\ii\omega t}``, con ``\omega=2\pi f``. En consecuencia:

- Una onda que se propaga hacia ``+y`` es ``e^{-\ii k_y y}``, y la rama físicamente admisible de ``k_y=\sqrt{k^2-k_x^2}`` cumple ``\IM k_y\le 0`` (decae hacia ``+y`` cuando es evanescente). En `CavAc` el eje ``y`` apunta hacia abajo, hacia el fondo del plenum.
- Una masa tiene impedancia ``+\ii\omega m`` y una resistencia ``R>0``; una impedancia pasiva cumple ``\RE Z\ge 0``.
- Las pérdidas del aire del plenum se introducen como ``k\to k(1-\ii\delta)`` y ``Z_0\to Z_0(1-\ii\delta)``, con ``\delta\ge 0`` (parámetro `dloss`).
- La ecuación de Euler en esta convención es ``\ii\omega\rho\,\mathbf{v}=-\nabla p``.

## 2.2 Símbolos principales

| **Símbolo** | **Significado** | **Código** |
|:--- |:--- |:--- |
| ``f,\ \omega,\ k`` | Frecuencia, pulsación, número de onda en el aire ``k=\omega/c_0`` | `f`, `omega`, `k` |
| ``\rho_0,\ c_0,\ Z_0`` | Densidad, velocidad del sonido e impedancia característica del aire | `rho0`, `c0` |
| ``\eta,\ \gamma,\ P_0,\ \kappa,\ C_p,\ \mathrm{Pr}`` | Viscosidad dinámica, razón de calores, presión, conductividad térmica, calor específico, número de Prandtl | `air.*` |
| ``\sigma,\ \phi,\ \alpha_\infty`` | Resistividad al flujo, porosidad, tortuosidad | `sigma`, `phi`, `alpha` |
| ``\Lambda,\ \Lambda',\ k_0'`` | Longitudes características viscosa y térmica, permeabilidad térmica estática | `lambda`, `lamp`, `k0p` |
| ``c_L,\ r_L,\ r_K`` | Parametrización adimensional del ajuste: ``\Lambda=c_L\sqrt{8\eta\alpha_\infty/(\sigma\phi)}``, ``\Lambda'=r_L\Lambda``, ``k_0'=r_K\eta/\sigma`` | `cL`, `rL`, `rK` |
| ``E,\ \nu,\ \eta_s,\ \rho_1`` | Módulo de Young, Poisson, pérdidas y densidad aparente del esqueleto | `young`, `poisson`, `eta_s`, `rho1` |
| ``h`` | Espesor de la placa porosa (15 mm) | `h`, `H_SAMPLE` |
| ``\rho_{\mathrm{eq}},\ K_{\mathrm{eq}}`` | Densidad y módulo del fluido equivalente JCAL (incluyen ``1/\phi``) | `rho_eq`, `K_e/phi` |
| ``k_c,\ Z_c`` | Número de onda e impedancia característica de la capa: ``k_c=\omega\sqrt{\rho_{\mathrm{eq}}/K_{\mathrm{eq}}}``, ``Z_c=\sqrt{\rho_{\mathrm{eq}}K_{\mathrm{eq}}}`` | `kc`, `Zc` |
| ``R_f,\ m_s`` | Resistencia y masa superficial de la película de pintura | `Rf`, `ms` |
| ``Z_f`` | Impedancia de la cara (película o cara por áreas) | `Zf` |
| ``\tau,\ b,\ t,\ m`` | Cara por áreas: fracción abierta, anchura y profundidad de rendija, masa de la piel | `tau`, `b`, `t`, `m` |
| ``d_A,\ d_2`` | Profundidad máxima del plenum (bajo la clave) y profundidad común (nivel del nervio) | `dA`, `d2` |
| ``f_v,\ f_2,\ p`` | Fracción bajo el nervio, fracción de transición y exponente de la curva | `fv`, `f2`, `curvep` |
| ``L_p,\ L`` | Semiperiodo de la celda y periodo ``L=2L_p`` | `Lp`, `L` |
| ``\delta`` | Pérdidas del aire del plenum | `dloss` |
| ``\theta`` | Ángulo de incidencia respecto a la normal del techo | `theta` |
| ``\theta_0,\ \sigma_\theta`` | Centro y anchura del peso gaussiano del aula | `th0`, `sth` |
| ``M,\ N,\ n_c`` | Topes de armónicos de Floquet (``m=-M..M``), de modos por rebanada y número de rebanadas | `M`, `N`, `nc` |
| ``Y`` | Matriz de admitancia modal (``\mathbf{v}=Y\mathbf{p}``) | `Y` |

*Notación.*

## [2.3 Bandas de frecuencia](@id cap-sec-bandas)

Se trabaja con **18 tercios de octava** de 100 a 5000 Hz y **6 octavas** de 125 a 4000 Hz:

```math
\text{tercios}=\{100,125,160,\dots,4000,5000\},\qquad \text{octavas}=\{125,250,500,1000,2000,4000\}.
```

En el optimizador y en el Monte Carlo del residuo la octava es siempre **la media aritmética de sus tres tercios** (p. ej. ``125\leftarrow\{100,125,160\}``, ``4000\leftarrow\{3150,4000,5000\}``). El tercio de centro ``f_c`` ocupa ``[f_c2^{-1/6},\,f_c2^{1/6})``.

`compute_alpha` de `AbsorcionCore` usa una lista más amplia, `FC_THIRD` (25–4000 Hz): sus bandas `fb`, `ab` son las medias de la curva calculada en cada tercio que cubre la rejilla de frecuencias.

- **Rejilla del ajuste** (`F_GRID`): tres nodos por tercio, ``f_c\cdot 2^{s}`` con ``s\in\{-1/9,0,+1/9\}`` (54 frecuencias). La regla del punto medio con estos tres nodos cubre todo el tercio (anchura total ``\pm1/6`` de octava); la versión antigua con ``\pm1/12`` solo cubría su mitad central. El tercio es la media de sus 3 nodos (`third_means`) y la octava la de sus 9 (`octave_means`).
- **Rejilla de `AbsorcionCore`** (`make_freq`): lineal (paso `pasoFrecuencia`), logarítmica (`nPun` puntos por tercio) o la unión de ambas. Las medias por tercio (`third_octave`) ponderan cada punto con la anchura de su celda en ``\log f``:

  ```math
  \bar\alpha_{\text{banda}}=\frac{\sum_{i\in\text{banda}} w_i\alpha_i}{\sum_{i\in\text{banda}} w_i},\qquad
  		w_i=\tfrac12\left(\ln f_{i+1}-\ln f_{i-1}\right)\ \text{(celda centrada en $\ln f_i$)},
  ```

  y se evalúan con sumas acumuladas y búsqueda binaria (``O(\log n)`` por banda, `band_means`).

## [2.4 Promedios angulares](@id cap-sec-promedios-def)

Con ``\alpha(\theta)`` la absorción a incidencia oblicua, el código usa dos promedios:

```math
\begin{align*}
\text{Paris (campo difuso):}\quad
	&\bar\alpha_{\mathrm{P}}=\frac{\int_0^{\theta_{\max}}\alpha(\theta)\sin\theta\cos\theta\,\dd\theta}{\int_0^{\theta_{\max}}\sin\theta\cos\theta\,\dd\theta},\qquad \theta_{\max}=78^\circ,
	\tag{2.2}\\
	\text{Ponderado (aula):}\quad
	&\bar\alpha_{\mathrm{w}}=\frac{\int_{\theta_{\min}}^{\theta_{\max}}\alpha(\theta)\,w(\theta)\,\dd\theta}{\int_{\theta_{\min}}^{\theta_{\max}}w(\theta)\,\dd\theta},\qquad
	w(\theta)=e^{-(\theta-\theta_0)^2/(2\sigma_\theta^2)}\,[\sin2\theta]^{\,s},
	\tag{2.3}
\end{align*}
```

con ``s\in\{0,1\}`` (multiplicar o no por ``\sin2\theta``). La cuadratura numérica se describe en la sección [6.3](@ref cap-sec-cuadraturas).

La figura 2.1 compara los dos pesos, normalizados como densidades de probabilidad en ``\theta``, con la distribución angular de la energía que llega a las placas durante la ventana del ``T_{30}``, obtenida con el trazado de rayos del aula 016 (sección [8.6](@ref cap-sec-rayos)). La distribución real se parece mucho más a Paris que al peso gaussiano antiguo: por eso los planes actuales usan Paris como objetivo del aula.

![Figura](../assets/graficas/pesos_angulares.png)

*Figura 2.1. Pesos angulares del promedio del aula frente a la distribución de energía en el techo del trazado de rayos (aula 016, difusión del suelo ``s=0{,}5``). Todas las curvas tienen área unidad.*
