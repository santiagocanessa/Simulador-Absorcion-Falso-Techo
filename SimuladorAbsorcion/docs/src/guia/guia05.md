# [5. Modelo de absorción](@id guia-cap-modelo)

## 5.1 Calcular la absorción

La página **“Modelo de absorción”** calcula al instante el ``\alpha`` del techo para los parámetros que se escriban. Es útil para entender cómo influye cada parámetro (Figura 5.1).

![Figura](../assets/guia/fig14.png)

*Figura 5.1. Página del modelo de absorción.*

1. **“Básico”** muestra solo los parámetros principales; **“Avanzado”** da acceso a todos (cavidad acoplada 2D, perfil del plenum, ponderación angular, doble porosidad, rejilla de frecuencias). Con **“Recalcular al editar”** marcado, el cálculo se repite solo al cambiar cualquier valor.
2. Parámetros de la placa porosa, del plenum y de la película de la cara vista. Al pasar el ratón por el nombre se ve qué es cada uno.
3. **“Calcular”** lanza el cálculo a mano; **“Restablecer”** vuelve a los valores por defecto.
4. Resumen del resultado: ``\alpha`` medio entre 250 y 2000 Hz (aproximadamente el NRC), máximo de ``\alpha`` y tiempo de cálculo.
5. **“Gráficos”** muestra ``\alpha`` frente a la frecuencia y por tercios de octava; **“Tabla por bandas”** da los valores numéricos (Figura 5.2).

![Figura](../assets/guia/fig15.png)

*Figura 5.2. Resultado en forma de tabla por bandas.*

Bajando el panel de la izquierda está la sección **“Guardar y cargar”**: se escribe un nombre y se pulsa **“Guardar”** para guardar el cálculo en `Resultados/Calculos/`. Con **“Cargar”** se recupera un cálculo guardado con todos sus parámetros.

## 5.2 Comparar resultados

La página **“Comparar resultados”** superpone varios cálculos guardados para ver cómo cambia ``\alpha`` al variar un parámetro (Figura 5.3).

![Figura](../assets/guia/fig16.png)

*Figura 5.3. Página para comparar cálculos.*

1. Se elige un cálculo guardado en la lista.
2. **“Añadir”** lo pasa a la sesión; **“Añadir todos”** pasa todos a la vez.
3. En **“Cálculos en la sesión”** se marcan los que se quieren ver. A la derecha aparecen sus curvas superpuestas.

Los cálculos guardados en **“Modelo de absorción”** durante la sesión aparecen aquí automáticamente.
