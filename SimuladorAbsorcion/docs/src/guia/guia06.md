# [6. Optimizador](@id guia-cap-optimizador)

El optimizador busca los parámetros de la placa y del plenum que reproducen a la vez la ficha ISO 354 y el residuo del techo medido en el aula. El trabajo se organiza en **planes**: un plan es una lista de casos, y cada caso indica qué parámetros se ajustan, cuáles se fijan y contra qué datos.

## 6.1 Ejecutar un plan

![Figura](../assets/guia/fig17.png)

*Figura 6.1. Pestaña “Ejecutar un plan” del optimizador.*

En la pestaña **“Ejecutar un plan”** (Figura 6.1):

1. Se elige el plan en la lista. Debajo aparece su descripción y la carpeta donde guardará los resultados.
2. Se elige la ejecución del Monte Carlo del residuo (paso 1 de la Sección [4.2](@ref guia-sec-mc)) que se usará como objetivo. La primera de la lista es la más reciente.
3. Se pulsa **“Ejecutar plan”**.

Los planes que vienen definidos son:

| **Plan** | **Qué hace** |
|:--- |:--- |
| `autotest` | Autocomprobación del optimizador sobre un caso inventado con solución conocida. Sirve para ver que funciona. |
| `ficha` | Ajusta solo la ficha ISO 354. |
| `pelicula` | Ajuste con la película de pintura de la cara vista. |
| `conjunto` | Ajusta a la vez la ficha y el aula, con el modelo de cara por áreas. |
| `geometria` | Barrido de la forma del plenum partiendo del resultado de `conjunto`. Es el plan del que sale el caso final del TFG. |

*Planes predefinidos del optimizador.*

El plan se ejecuta en un proceso aparte, así que se puede seguir usando la ventana. Su progreso se ve en el registro. Si el proceso se cae, se reanuda solo desde donde iba.

Los ajustes son largos: de decenas de minutos a varias horas según el plan. El plan `geometria` tardó unas 3 horas en un ordenador de 12 hilos.

## [6.2 Editor de planes](@id guia-sec-editor)

En la pestaña **“Editor de planes”** se crean planes nuevos o se modifican los existentes (Figura 6.2).

![Figura](../assets/guia/fig18.png)

*Figura 6.2. Editor de planes.*

1. **“Abrir un plan guardado”**: se elige un plan y se pulsa **“Abrir”** para editarlo.
2. **“Plan nuevo”**: empieza un plan vacío. Se le da un nombre y una descripción.
3. Pestañas de cada caso:

   - **“Objetivo”**: si se ajusta a la ficha, al aula o a ambas, y el número de arranques del optimizador.
   - **“Parámetros”**: qué parámetros se ajustan y entre qué límites (Figura 6.3).
   - **“Modelo”**: opciones físicas del modelo (forma del plenum, modelo de la cara, etc.).
   - **“Ficha ISO 354”**: qué ficha de fabricante se usa.
   - **“Aula / residuo”**: qué residuo se usa como objetivo y con qué pesos.
   - **“Barridos”**: repite el caso variando un valor (por ejemplo, la profundidad del plenum).
4. **“Añadir caso”**: añade otro caso al plan. **“Duplicar”** copia el caso abierto.
5. **“Comprobar”** revisa que el plan no tenga errores, **“Guardar”** lo guarda en la carpeta `planes/` del optimizador y **“Guardar y ejecutar”** además lo lanza.

En la pestaña **“Parámetros”** (Figura 6.3), la columna **“Modo”** indica qué se hace con cada parámetro: **“defecto”** (lo que diga el plan), **“libre”** (se ajusta entre **“Rango mín.”** y **“Rango máx.”**) o **“fijo”** (se mantiene en **“Valor fijo”**).

![Figura](../assets/guia/fig19.png)

*Figura 6.3. Pestaña de parámetros de un caso.*
