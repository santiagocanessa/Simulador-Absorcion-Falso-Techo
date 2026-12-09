# [4. Material poroso: JCAL, Biot y doble porosidad](@id cap-cap-material)

## 4.1 Fluido equivalente JCAL

El aire dentro de los poros se describe con el modelo de Johnson–Champoux–Allard–Lafarge. En `double_porosity.jl`, para la convención ``e^{+\ii\omega t}``:

```math
\begin{align*}
\rho_{\mathrm{eq}}(\omega) &= \frac{\alpha_\infty\rho_0}{\phi}\left[1+\frac{\sigma\phi}{\ii\omega\rho_0\alpha_\infty}\,G_J(\omega)\right],&
	G_J &= \sqrt{1+\frac{4\ii\,\alpha_\infty^2\eta\rho_0\,\omega}{\sigma^2\Lambda^2\phi^2}},
	\tag{4.1}\\
	K_{\mathrm{eq}}(\omega) &= \frac{\gamma P_0/\phi}{\gamma-(\gamma-1)\big/\alpha'(\omega)},&
	\alpha' &= 1+\frac{\nu'\phi}{\ii\omega k_0'}\sqrt{1+\frac{4\ii\omega k_0'^2}{\nu'\Lambda'^2\phi^2}},\quad \nu'=\frac{\kappa}{\rho_0C_p}.
	\tag{4.2}
\end{align*}
```

Así implementadas (`jcal_rho`, `jcal_K`), ``\rho_{\mathrm{eq}}`` y ``K_{\mathrm{eq}}`` son *efectivas*: incluyen el factor ``1/\phi``, de modo que la onda en la capa homogeneizada tiene

```math
\boxed{k_c=\omega\sqrt{\rho_{\mathrm{eq}}/K_{\mathrm{eq}}},\qquad Z_c=\sqrt{\rho_{\mathrm{eq}}K_{\mathrm{eq}}}.}
	\tag{4.3}
```

La función `jcal_equivalent_fluid_dp` devuelve la tripleta ``(\rho_{\mathrm{eq}},\ K_e,\ \phi_b)`` con ``K_e=\phi K_{\mathrm{eq}}`` (módulo del aire en el poro, sin ``1/\phi``) y ``\phi_b`` la porosidad que verá Biot. Esta distinción importa: la capa exacta de `CavAc` se construye con ``\rho=\rho_{\mathrm{eq}}`` y ``K=K_e/\phi_b`` (sección [7.6.4](@ref cap-sec-capa-exacta-core)).

![Figura](../assets/graficas/jcal.png)

*Figura 4.1. Densidad efectiva y módulo de compresibilidad JCAL del núcleo con los parámetros por defecto de la interfaz y el aire del aula, normalizados. A baja frecuencia domina la parte viscosa de ``\rho_{\mathrm{eq}}`` (``-\IM\rho_{\mathrm{eq}}\propto\sigma/\omega``) y ``K_{\mathrm{eq}}`` es isotermo; a alta frecuencia ``\phi\rho_{\mathrm{eq}}/\rho_0`` tiende a ``\alpha_\infty`` y ``\phi K_{\mathrm{eq}}`` a ``\gamma P_0`` (adiabático).*

### Parametrización usada por el optimizador

Para que el ajuste trabaje con magnitudes adimensionales de orden uno, ``\Lambda``, ``\Lambda'`` y ``k_0'`` no se ajustan directamente sino a través de ``c_L``, ``r_L`` y ``r_K`` (`material_bulk`):

```math
\Lambda=c_L\sqrt{\frac{8\eta\alpha_\infty}{\sigma\phi}},\qquad \Lambda'=r_L\Lambda,\qquad k_0'=r_K\frac{\eta}{\sigma}.
	\tag{4.4}
```

``c_L=1`` es el valor de poros cilíndricos rectos (``\Lambda=\sqrt{8\eta\alpha_\infty/(\sigma\phi)}``), ``r_L\ge1`` porque ``\Lambda'\ge\Lambda``, y ``r_K=1`` equivale a ``k_0'=k_0=\eta/\sigma``. El espesor, la densidad del sólido y las constantes elásticas no ajustadas son fijos: ``h=15`` mm, ``\rho_s=2500`` kg/m``^3``, ``\nu=0{,}15``, ``\eta_s=0{,}05``. La densidad aparente del esqueleto es

```math
\rho_1=\begin{cases}(1-\phi)\rho_s & \text{\texttt{rho\_mode = :acoplada}}\ (\text{por defecto}),\\ 250~\mathrm{kg/m^3} & \text{\texttt{rho\_mode = :fija}}.\end{cases}
```

``\Lambda`` y ``k_0'`` se calculan con el aire del aula y se reutilizan en la ficha (el material es el mismo).

## 4.2 Doble porosidad (Olny–Boutin)

Opcionalmente (`dp_mode`, solo desde la interfaz), el material tiene una red de mesoporos (parámetros JCAL anteriores, índice ``p``) y una de microporos (índice ``m``: ``\phi_m,\sigma_m,\alpha_{\infty m},\Lambda_m,\Lambda'_m,k'_{0m}``). Con ``\rho_p,K_p,\rho_m,K_m`` dados por (4.1)–(4.2) para cada red y ``\phi_{db}=\phi+(1-\phi)\phi_m``:

- **Contraste bajo** (acoplo total, `:low`): ``\displaystyle K_{db}=\Bigl(\frac1{K_p}+\frac{1-\phi}{K_m}\Bigr)^{-1}``, ``\displaystyle\rho_{db}=\Bigl(\frac{1-\phi}{\rho_m}+\frac1{\rho_p}\Bigr)^{-1}``, y Biot usa ``\phi_{db}``.
- **Contraste alto** (difusión de presión, `:high`): el flujo lo gobiernan los mesoporos (``\rho=\rho_p``, Biot con ``\phi``) y los microporos actúan como sumidero de presión,

  ```math
  K_{db}=\Bigl(\frac1{K_p}+\frac{(1-\phi)F(\omega)}{K_m}\Bigr)^{-1},\qquad \omega_e=\frac{\omega P_0}{\phi_mK_m},
  ```

  con la función de difusión ``F`` de una esfera de radio ``r``, ``F(x)=3(x\coth x-1)/x^2``, ``x=r\sqrt{\ii\omega_e/D}``, ``D=P_0k_m/(\eta\phi_m)``, ``k_m=\eta/\sigma_m``; o la forma semifenomenológica ``F=1-s/\bigl(s+\sqrt{1+\tfrac{M_d}{2}s}\bigr)``, ``s=\ii\omega_e/\omega_d``, ``\omega_d=(1-\phi)P_0k_m/(\phi_m\eta D_0)``.

`dp_report` imprime ``f_d`` y ``f_{\nu m}=\sigma_m\phi_m/(2\pi\rho_0\alpha_{\infty m})`` y avisa si ``f_d`` no es mucho menor que ``f_{\nu m}`` (el modelo de contraste alto pierde validez).

## 4.3 Ondas de compresión de Biot (`biot_bulk_waves`)

Con el esqueleto elástico, el material soporta dos ondas de compresión. A partir de ``\rho_{\mathrm{eq}}``, ``K_e`` y ``\phi`` (o ``\phi_{db}``):

```math
\begin{align*}
\tilde\rho_{22}&=\phi^2\rho_{\mathrm{eq}}, &
	\tilde\rho_{11}&=\phi^2\rho_{\mathrm{eq}}-\phi\rho_0+\rho_1, &
	\tilde\rho_{12}&=\phi\rho_0-\phi^2\rho_{\mathrm{eq}},\\
	N&=\frac{E(1+\ii\eta_s)}{2(1+\nu)}, &
	K_B&=\frac23\,\frac{N(1+\nu)}{1-2\nu}, \\
	\tilde P&=\frac{(1-\phi)^2}{\phi}K_e+K_B+\tfrac43N, &
	\tilde Q&=(1-\phi)K_e, &
	\tilde R&=\phi K_e.
\end{align*}
```

Los números de onda ``\delta_{1,2}`` son las raíces de la ecuación de dispersión:

```math
\begin{align*}
\Delta&=\bigl(\tilde P\tilde\rho_{22}+\tilde R\tilde\rho_{11}-2\tilde Q\tilde\rho_{12}\bigr)^2-4\bigl(\tilde P\tilde R-\tilde Q^2\bigr)\bigl(\tilde\rho_{11}\tilde\rho_{22}-\tilde\rho_{12}^2\bigr),\\
	\delta_{1,2}^2&=\frac{\omega^2}{2(\tilde P\tilde R-\tilde Q^2)}\Bigl[\tilde P\tilde\rho_{22}+\tilde R\tilde\rho_{11}-2\tilde Q\tilde\rho_{12}\pm\sqrt\Delta\Bigr],
\end{align*}
```

eligiendo ``\RE\sqrt\Delta\ge0``. Para cada onda ``j`` se calculan la razón de velocidades fluido/sólido y las impedancias de onda del fluido y del sólido:

```math
\mu_j=\frac{\tilde P\delta_j^2-\tilde\rho_{11}\omega^2}{\tilde\rho_{12}\omega^2-\tilde Q\delta_j^2},\qquad
	Z_{jf}=\frac{(\tilde R+\tilde Q/\mu_j)\,\delta_j}{\phi\,\omega},\qquad
	Z_{js}=\frac{(\tilde P+\tilde Q\mu_j)\,\delta_j}{\omega}.
```

Nada de esto depende del ángulo; se calcula una vez por material y frecuencia y se reutiliza (`bulk`).

!!! note "Límite de marco rígido"
    Si ``E\to\infty`` (o ``\rho_1\to\infty``), la onda lenta de Biot coincide con la del fluido equivalente: ``\delta_1^2\to k_c^2=\omega^2\rho_{\mathrm{eq}}\phi/K_e`` y ``(Z_{1f}/\phi)^2\to Z_c^2``. El autotest lo comprueba (grupo G4). Por eso la losa de la cavidad acoplada (capa exacta de marco rígido) no depende de ``E``: con cavidad acoplada **el módulo de Young solo actúa en la ficha** (y en el modelo de columnas), salvo que se use la losa de Biot con marco libre (`FRAME=biot`).
