# [8. Validación FEM](@id guia-cap-fem)

La página **“Validación FEM”** comprueba los mejores casos de un ajuste con un modelo independiente de elementos finitos 2D del plenum. Se ejecuta en un proceso aparte con Julia 1.10 y cada caso tarda unos minutos. Solo está disponible si en la instalación se marcó **“Incluir la validación FEM”**; si es así, arriba aparece la etiqueta **“fem.jl encontrado”**.

![Figura](../assets/guia/fig21.png)

*Figura 8.1. Página de validación FEM.*

1. **“Plan ajustado”**: el plan cuyos casos se validan, y **“Número de casos”**: cuántos de los mejores.
2. **“Bandas”**: bandas de octava que se calculan, separadas por comas.
3. **“Preajuste”**: configuraciones típicas del cálculo. Debajo se muestran las opciones que se pasarán al programa FEM.
4. **“Opciones extra a mano”**: opciones adicionales escritas como texto.
5. **“Validar los mejores casos”**: lanza el cálculo.

Para validar el TFG se usa esta configuración:

- **“Plan ajustado”**: `geometria`.
- **“Bandas”**: `125,250,500,1000`.
- **“Preajuste”**: **“Celda completa”**.
- **“Opciones extra a mano”**: `--Lp 0.4 --paris`.

Con ella cada caso tarda unos 2,5 minutos. Los resultados se guardan en la carpeta `fem/` dentro de la carpeta del plan, y el registro muestra al final la tabla **“VALIDACIÓN DEL OPTIMIZADOR”**, que compara por octavas el ``\alpha`` del ajuste con el del FEM.

Las **“Opciones detalladas”** permiten cambiar cada opción del FEM por separado, pero normalmente no hace falta tocarlas.

Al final de la página (Figura 8.2) se pueden dibujar las gráficas por octavas de un FEM ya calculado: se elige la carpeta del plan y se pulsa **“Dibujar octavas”**.

![Figura](../assets/guia/fig22.png)

*Figura 8.2. Gráficas por octavas de un FEM ya calculado.*
