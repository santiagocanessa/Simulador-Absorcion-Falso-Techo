# [3. La ventana del simulador](@id guia-cap-ventana)

Al arrancar se muestra la página **“Inicio”** (Figura 3.1).

![Figura](../assets/guia/fig02.png)

*Figura 3.1. Página de inicio del simulador.*

1. **Barra lateral.** Es el menú del programa. Las páginas están agrupadas en cuatro pasos (**“Datos”**, **“Modelo”**, **“Ajuste”** y **“Validación”**) en el orden en que se usan. Se hace clic en el nombre de una página para abrirla.
2. **Los cuatro pasos del trabajo.** Cada tarjeta resume un paso, indica en qué carpeta guarda sus resultados y tiene un botón **“Abrir paso”** que lleva a su página.
3. **Estado del entorno.** Comprueba que la versión de Julia es la correcta y cuenta los resultados que ya hay guardados. Si todo está en verde (**“OK”**), el simulador está listo.
4. **Barra de estado.** Está siempre abajo. A la izquierda indica qué se está calculando y cuánto lleva, y a la derecha tiene los botones del registro.

## 3.1 El registro

Cada página escribe en el **registro** lo que va haciendo: avisos, errores y el progreso de los cálculos largos. Se abre con el botón **“Registro”** de la barra de estado (Figura 3.2).

![Figura](../assets/guia/fig03.png)

*Figura 3.2. Registro abierto en la parte inferior de la ventana.*

Los demás botones de la barra de estado son:

- **“Consola”**: abre el registro completo en una ventana aparte.
- **“Copiar”**: copia todo el registro al portapapeles, para pegarlo en un correo si algo falla.
- **“Guardar”**: guarda el registro en un archivo de texto en `SimuladorAbsorcion/Logs/`.

El registro también se guarda solo al cerrar el simulador si está marcada la casilla **“Guardar el registro automáticamente”** de la página de inicio.

## 3.2 Elementos comunes de las páginas

Todas las páginas tienen la misma estructura:

- Arriba, el título y una frase que explica qué hace la página.
- Debajo, las etiquetas **“LEE”** y **“ESCRIBE”** indican de qué carpeta toma los datos y en qué carpeta guarda los resultados.
- Los cálculos largos se lanzan con un botón azul y no bloquean la ventana: se puede seguir navegando mientras tanto. Mientras hay un cálculo en marcha, los demás botones de cálculo aparecen desactivados.
- Al pasar el ratón por encima del nombre de un parámetro aparece una explicación de qué es (Figura 3.3).

![Figura](../assets/guia/fig04.png)

*Figura 3.3. Explicación que aparece al pasar el ratón sobre un parámetro.*
