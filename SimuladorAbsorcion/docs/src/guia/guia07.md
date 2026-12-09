# [7. Resultados del ajuste](@id guia-cap-resultados)

La página **“Resultados del ajuste”** muestra los casos que ha ajustado un plan, ordenados de mejor a peor (Figura 7.1).

![Figura](../assets/guia/fig20.png)

*Figura 7.1. Resultados del plan `geometria`.*

1. **“Resultados de”**: el plan cuyos resultados se ven. Para el TFG se elige **“Plan geometria”**.
2. Tabla de casos con su pérdida (cuanto menor, mejor ajuste), el error cuadrático medio frente al aula y frente a la ficha, la frecuencia del pico y si el T30 que predice es compatible con el medido (marca verde). Se hace clic en una fila para ver ese caso.
3. Curvas del caso elegido. A la izquierda, el aula: residuo medido (negro) frente al modelo. A la derecha, la ficha ISO 354 (negro) frente al modelo.
4. Parámetros ajustados del caso.
5. **“Abrir en GLMakie”**: abre las mismas gráficas en una ventana aparte, con zoom y opción de guardarlas como imagen.

El caso final del TFG es `GE dA=0.86 d2=0.5 fv=0.15 f2=0.5 p=1.0`, el tercero de la lista. Con **“Abrir carpeta”** se abre en el explorador la carpeta con todos los archivos del plan.
