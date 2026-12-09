# [2. Instalación y arranque](@id guia-cap-instalacion)

## 2.1 Requisitos

- Windows 10 u 11.
- Unos 6 GB libres en el disco.
- Conexión a internet la primera vez, para descargar Julia y sus librerías.
- Una tarjeta gráfica con OpenGL, que tienen todos los ordenadores normales. El simulador no se abre en máquinas virtuales ni a través de escritorio remoto.

No hace falta tener permisos de administrador ni instalar nada a mano: el asistente se encarga de todo.

## 2.2 Primer arranque

1. Si el simulador se ha recibido en un archivo `.zip`, primero se descomprime entero (clic derecho, **“Extraer todo”**). No funciona si se abre directamente desde dentro del `.zip`.
2. En la carpeta descomprimida se hace doble clic en `Iniciar simulador.bat`.
3. Si Windows muestra el aviso **“Windows protegió su PC”**, se hace clic en **“Más información”** y después en **“Ejecutar de todas formas”**.
4. Se abre el asistente de instalación (Figura 2.1). Se hace clic en **“Instalar”**.

![Figura](../assets/guia/fig01.png)

*Figura 2.1. Asistente de instalación mientras instala los paquetes.*

En la Figura 2.1 se ve:

1. La lista de componentes y su estado: las dos versiones de Julia (1.11 para el simulador y 1.10 para la validación FEM) y los paquetes de cada parte.
2. Las opciones: **“Incluir la validación FEM”** (opcional, ocupa 1 GB más) y **“Arrancar el simulador al terminar”**.
3. El botón **“Instalar”**.
4. El botón **“Abrir registro”**, que muestra todo lo que ha hecho el asistente. Es útil si algo falla.

La instalación descarga unos 3–4 GB y tarda entre 20 y 45 minutos, según la conexión y el ordenador. Al terminar, el simulador se abre solo.

## 2.3 Siguientes arranques

Las siguientes veces basta con hacer doble clic en `Iniciar simulador.bat`: si todo está instalado, el simulador arranca directamente sin mostrar el asistente.

Junto a la ventana del simulador se abre una ventana negra de consola. **No hay que cerrarla**: es el propio simulador funcionando, y cerrarla lo cierra. La ventana tarda alrededor de un minuto en aparecer, porque Julia compila el programa al arrancar.

## 2.4 Reparar o desinstalar

Si algo deja de funcionar, se hace doble clic en `instalador/Reparar o reinstalar.bat`. Este archivo abre siempre el asistente, aunque todo esté instalado, y permite volver a instalar los componentes que falten.

Para desinstalar el simulador por completo se borran estas tres carpetas:

- `%LOCALAPPDATA%\ SimuladorAbsorcion` (Julia y el estado del asistente).
- `%USERPROFILE%\ .julia` (las librerías descargadas).
- La carpeta del simulador.
