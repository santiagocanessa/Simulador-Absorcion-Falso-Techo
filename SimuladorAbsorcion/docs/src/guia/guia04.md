# [4. Datos de partida](@id guia-cap-datos)

## 4.1 Materiales y fichas

La página **“Materiales y fichas”** es el catálogo de datos del que parten todos los cálculos. Tiene tres pestañas:

- **“Materiales del aula”**: absorción por octavas de cada material de las aulas (paredes, suelo, ventanas, sillas, etc.).
- **“Aulas”**: volumen de cada aula, sus superficies y el material de cada una, condiciones de la medida y T30 medido.
- **“Fichas de fabricante”**: curvas de absorción por octavas del ensayo ISO 354 de cada placa.

Ya contiene los datos del TFG, así que para reproducir los resultados no hay que cambiar nada. Solo hace falta usarla para estudiar otro aula u otro material.

En la pestaña **“Materiales del aula”** (Figura 4.1) cada fila es un material. Los valores se cambian escribiendo directamente en las casillas; una banda sin dato se deja vacía. La columna **“Usos”** indica en cuántas aulas se usa cada material.

![Figura](../assets/guia/fig05.png)

*Figura 4.1. Catálogo de materiales del aula.*

1. **“Guardar cambios”**: guarda el catálogo en `Datos/materiales/`. Solo se activa cuando hay algún cambio; la etiqueta de al lado pasa de **“GUARDADO”** a **“CAMBIOS SIN GUARDAR”**.
2. **“Descartar”**: deshace los cambios que no se han guardado.
3. **“Añadir material”**: añade una fila nueva al final.
4. Botones de cada fila para duplicar o borrar un material.

En la pestaña **“Aulas”** (Figura 4.2) se elige un aula de la lista de la izquierda y a la derecha se editan sus datos: nombre, volumen, condiciones de la medida, T30 por tercios de octava y, más abajo, la lista de superficies con su área y su material. Con los botones **“Nueva”**, **“Duplicar”** y **“Eliminar”** se gestionan las aulas.

![Figura](../assets/guia/fig06.png)

*Figura 4.2. Pestaña de aulas: lista (1), botones de gestión (2) y T30 medido (3).*

El techo de cada aula tiene asignado el material **“techo (incógnita)”**: su absorción no se conoce y es precisamente lo que se calcula. No se debe cambiar.

En la pestaña **“Fichas de fabricante”** (Figura 4.3) se escriben las curvas ISO 354 de cada placa. La gráfica de debajo se actualiza al instante. Una ficha nueva se añade con **“Añadir ficha”**; después se puede usar en un plan del optimizador (Sección [6.2](@ref guia-sec-editor)).

![Figura](../assets/guia/fig07.png)

*Figura 4.3. Fichas de fabricante (ISO 354).*

## [4.2 Datos y Monte Carlo](@id guia-sec-mc)

Esta página prepara la entrada del optimizador: la absorción del techo que se deduce del T30 medido en el aula, que en el TFG se llama **residuo del techo**, con su incertidumbre. A la izquierda hay una lista con los pasos y a la derecha el panel del paso elegido (Figura 4.4).

- **Flujo principal**: los pasos 1, 2 y 3, que se ejecutan en orden.
- **Complementarios**: cálculos auxiliares (comparación entre Eyring y Sabine, absorción del aire y su sensibilidad). No hacen falta para el ajuste.

### 4.2.1 Paso 1: residuo del techo

![Figura](../assets/guia/fig08.png)

*Figura 4.4. Paso 1 de Monte Carlo: residuo del techo del aula 016.*

1. Se elige **“Residuo del techo (aula 016)”** en la lista de la izquierda.
2. **“Partir de una ejecución anterior”**: cada ejecución guarda sus parámetros, así que se puede elegir una de la lista y pulsar **“Cargar”** para repetirla exactamente. **“Por defecto”** vuelve a los valores iniciales.
3. **“Aula”**: el aula del catálogo cuyo T30 se usa. Debajo se muestran sus superficies y materiales.
4. **“Ejecutar mc\_residuo\_016.jl”**: lanza el cálculo. El mismo botón está repetido al final del panel.

Más abajo en el mismo panel, en la tarjeta **“Datos de entrada y método”**, se elige la **“Fórmula del residuo”** (Eyring, Sabine o Fitzroy-Kuttruff) y el número de muestras del Monte Carlo.

En el TFG se usó la fórmula de Fitzroy-Kuttruff. Para reproducirlo se elige **“Fitzroy-Kuttruff”** en **“Fórmula del residuo”** y **“Por posición”** en **“Incertidumbre del T30”**, y se dejan los demás valores por defecto (``N=20\,000``, semilla 1).

El cálculo tarda unos minutos y su progreso se ve en el registro. Los resultados se guardan en una carpeta nueva con la fecha y la hora dentro de `Resultados/MonteCarloTecho/`.

### 4.2.2 Paso 2: Monte Carlo del modelo acoplado

Este paso propaga la incertidumbre de los materiales y de la cara de la placa a través del mismo modelo que usa el optimizador, centrado en un caso ya ajustado. Por eso se ejecuta *después* del optimizador, aunque aparezca aquí.

![Figura](../assets/guia/fig09.png)

*Figura 4.5. Paso 2: Monte Carlo del modelo acoplado.*

1. **“Ejecución del MC”**: el residuo del paso 1 con el que se compara. Las etiquetas **“ENCONTRADO”** confirman que existen sus archivos.
2. **“Carpeta de ajuste”**: el plan del optimizador del que se toma el caso. Para el TFG, `fit_results_geometria`.
3. **“Caso”**: se hace clic en el caso que se quiere analizar. El caso final del TFG es `GE dA=0.86 d2=0.5 fv=0.15 f2=0.5 p=1.0`.
4. **“Ejecutar mc\_acoplado.jl”**: lanza el cálculo. Los resultados se guardan en la carpeta `MonteCarloAcoplado/` de `Resultados/`.

Si no se elige ningún caso se usa el primero de la lista, que es el de menor pérdida, *no* el caso final del TFG.

### 4.2.3 Paso 3: residuo en dos aulas

Calcula el residuo del techo en las aulas 016 y 013 a la vez y comprueba si el modelo del paso 2 es compatible con las dos (Figura 4.6). Se eligen las dos aulas en **“Aula pequeña”** y **“Aula grande”** y se pulsa **“Ejecutar mc\_residuo\_dos\_aulas.jl”**.

![Figura](../assets/guia/fig10.png)

*Figura 4.6. Paso 3: residuo en las aulas 016 y 013.*

## 4.3 Imagen de la placa

Esta página mide, a partir de una foto de la placa, qué fracción de la superficie ocupan los huecos visibles (perforaciones y fisuras). Sirve para comprobar que la fracción abierta de la cara que da el ajuste es razonable. No hace falta para el resto del trabajo.

![Figura](../assets/guia/fig11.png)

*Figura 4.7. Foto de la placa con los bordes marcados (líneas verdes).*

1. **“Cara”**: **“aula”** (la cara de la placa que se ve desde el aula) o **“ficha”** (la cara de fábrica).
2. **“Elegir...”**: abre la foto (`.jpg`, `.png`).
3. **“Borde izquierdo”** y **“Borde derecho”** de la placa, en píxeles de la foto. Deben coincidir con las líneas verdes de la imagen, que marcan los bordes; la distancia entre ellas da la escala en milímetros.
4. **“Analizar la foto”**: ejecuta el análisis.

El análisis se muestra paso a paso en las pestañas de la derecha (Figura 4.8): foto, recorte, umbral, limpieza, etiquetado y clasificación. En la última, las perforaciones aparecen en rojo y las fisuras en azul. Los criterios de clasificación se pueden cambiar en el panel de la izquierda y el resultado se actualiza al instante. Con la rueda del ratón se hace zoom y, al pasar por encima de un hueco, se ven sus medidas.

![Figura](../assets/guia/fig12.png)

*Figura 4.8. Pestañas del etiquetador y clasificación de los huecos.*

Bajando la página aparecen los resultados (Figura 4.9): la fracción de perforaciones y de todos los huecos, histogramas, la variación entre bloques de la placa, la sensibilidad al umbral y una tabla que compara las caras **“ficha”** y **“aula”**.

![Figura](../assets/guia/fig13.png)

*Figura 4.9. Resultados del análisis de la foto.*

Los resultados se guardan en `Resultados/Imagenes/`.
