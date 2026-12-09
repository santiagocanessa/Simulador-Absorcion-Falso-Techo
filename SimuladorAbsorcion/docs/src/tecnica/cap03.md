# [3. El aire](@id cap-cap-aire)

## 3.1 Propiedades termodinámicas (`air_properties`)

`AbsorcionCore.air_properties(T0, P0)` devuelve una tupla con nombre con todas las magnitudes del aire a la temperatura ``T_0`` [``^\circ``C] y presión ``P_0`` [Pa]. Con ``T=273{,}16+T_0`` [K] y ``R=287{,}031`` J kg``^{-1}``K``^{-1}``:

```math
\begin{align*}
C_p &= 4168{,}8\,\bigl(0{,}249679-7{,}55179\cdot10^{-5}T+1{,}69194\cdot10^{-7}T^2-6{,}46128\cdot10^{-11}T^3\bigr), & C_v&=C_p-R,\\
	\eta &= 7{,}72488\cdot10^{-8}T-5{,}95238\cdot10^{-11}T^2+2{,}71368\cdot10^{-14}T^3, & \gamma&=C_p/C_v,\\
	\rho_0 &= \frac{P_0}{RT}, & c_0&=\sqrt{\gamma RT},\\
	\kappa &= 2{,}624\cdot10^{-2}\,\frac{(T/300)^{3/2}\,\bigl(300+245{,}4\,e^{-27{,}6/300}\bigr)}{T+245{,}4\,e^{-27{,}6/T}}, & \mathrm{Pr}&=\frac{\eta C_p}{\kappa}\approx0{,}71.
\end{align*}
```

El número de Prandtl es el real (``\eta C_p/\kappa``), no la constante 0{,}71.

Se usan dos aires distintos: el del **aula 016** (``21{,}5~^\circ``C, ``93\,700`` Pa, Valladolid) y el del **ensayo ISO 354** de la ficha (``20~^\circ``C, ``101\,325`` Pa). En el optimizador son las constantes `AIR_AULA_T/P` y `AIR_FICHA_T/P`; `compute_alpha` usa por defecto el aire del ensayo (20 °C, 101 325 Pa) salvo que se le pase otro con `air`. Cada ajuste guarda el aire con el que se calculó en las columnas `aire_aula_T/P` y `aire_ficha_T/P` de `parametros_ajustes.csv`: los ajustes del TFG se hicieron con 21,35 °C, el valor anterior de `AIR_AULA_T`.

## [3.2 Absorción atmosférica (ISO 9613-1)](@id cap-sec-iso9613)

Los scripts del residuo y del aire calculan la atenuación del aire con la norma ISO 9613-1. Con ``T`` [K], ``P`` [Pa], humedad relativa ``h_r`` [%], ``T_0=293{,}15`` K, ``p_0=101\,325`` Pa y ``T_{01}=273{,}16`` K:

```math
\begin{align*}
p_{\mathrm{sat}} &= p_0\cdot 10^{\,-6{,}8346\,(T_{01}/T)^{1{,}261}+4{,}6151},\\
	h &= h_r\,\frac{p_{\mathrm{sat}}/p_0}{P/p_0}\qquad\text{(concentración molar de vapor, \%)},\\
	f_{rO} &= \frac{P}{p_0}\left(24+4{,}04\cdot10^4\,h\,\frac{0{,}02+h}{0{,}391+h}\right),\\
	f_{rN} &= \frac{P}{p_0}\left(\frac{T}{T_0}\right)^{-1/2}\left(9+280\,h\,e^{-4{,}17\left[(T/T_0)^{-1/3}-1\right]}\right),\\
	\alpha_{\mathrm{aire}}\,[\mathrm{dB/m}] &= 8{,}686\,f^2\Biggl[1{,}84\cdot10^{-11}\Bigl(\frac{P}{p_0}\Bigr)^{-1}\Bigl(\frac{T}{T_0}\Bigr)^{1/2}\nonumber\\
	&\qquad\qquad+\Bigl(\frac{T}{T_0}\Bigr)^{-5/2}\Bigl(\frac{0{,}01275\,e^{-2239{,}1/T}}{f_{rO}+f^2/f_{rO}}+\frac{0{,}1068\,e^{-3352/T}}{f_{rN}+f^2/f_{rN}}\Bigr)\Biggr].
\end{align*}
```

El coeficiente de atenuación de energía es ``m=\alpha_{\mathrm{aire}}/4{,}343`` [m``^{-1}``]⁠ (``4{,}343=10\log_{10}e``) y su contribución al área de absorción equivalente de una sala de volumen ``V`` es

```math
\boxed{A_{\mathrm{aire}}=4mV}\qquad[\mathrm{m}^2].
```

![Figura](../assets/graficas/aire.png)

*Figura 3.1. Área de absorción del aire ``A_{\mathrm{aire}}=4mV`` por tercio de octava en las dos aulas del catálogo (`Datos/materiales/aulas.json`), con su volumen, temperatura y humedad. Crece aproximadamente con ``f^2``; a 5 kHz la del aula 013 es más del doble que la de la 016 porque tiene el doble de volumen y menos humedad.*

## 3.3 Pérdidas del aire del plenum

Para representar de forma global las pérdidas viscotérmicas en las paredes del plenum, las fugas y la absorción de los elementos que hay dentro (tabiques, instalaciones), la cavidad se trata como un fluido ligeramente disipativo:

```math
k_c=k\,(1-\ii\delta),\qquad Z_{0c}=\rho_0c_0\,(1-\ii\delta),
	\tag{3.11}
```

con ``\delta\approx0{,}005`` en los planes actuales (`IDL` en el optimizador, `dloss` en la interfaz y en el FEM). La ficha se calcula siempre con ``\delta=0``.
