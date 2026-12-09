# [10. Problemas frecuentes](@id guia-cap-problemas)

- **Windows no deja abrir `Iniciar simulador.bat`.**
  Se hace clic en **“Más información”** y en **“Ejecutar de todas formas”**. Si el antivirus lo bloquea, hay que permitirlo.
- **El asistente se para con un error.**
  Se pulsa **“Abrir registro”** para ver el motivo. Lo más habitual es un corte de la conexión: basta con volver a pulsar **“Instalar”**, que continúa donde se quedó.
- **La ventana del simulador no aparece.**
  Hay que esperar alrededor de un minuto; la primera vez después de instalar puede tardar algo más. Si sigue sin aparecer, se mira el último archivo de `SimuladorAbsorcion/Logs/`.
- **El simulador se cierra al abrirse en una máquina virtual o por escritorio remoto.**
  Necesita una tarjeta gráfica con OpenGL. Hay que usarlo directamente en el ordenador.
- **Se ha cerrado la ventana negra y se ha cerrado el simulador.**
  Es normal: la ventana negra es el propio simulador. Para volver a abrirlo se hace doble clic en `Iniciar simulador.bat`.
- **Un botón de cálculo aparece desactivado.**
  Hay otro cálculo en marcha. Se espera a que termine (se ve en la barra de estado y en el registro).
- **Un cálculo da error.**
  El motivo aparece en el registro. Con **“Copiar”** se copia entero para enviarlo.
- **El simulador se ha cerrado de golpe.**
  Al volver a abrirlo, el registro de la sesión anterior está en `SimuladorAbsorcion/Logs/`. Si el archivo `Logs/_autoguardado.txt` existe, la sesión anterior terminó de forma inesperada.
- **Algo ha dejado de funcionar después de actualizar el simulador.**
  Se ejecuta `instalador/Reparar o reinstalar.bat`, que reinstala lo que haya cambiado.
