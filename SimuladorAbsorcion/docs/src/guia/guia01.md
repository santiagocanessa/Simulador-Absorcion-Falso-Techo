# 1. Introducción

El simulador calcula el coeficiente de absorción ``\alpha`` de un falso techo de placas porosas colgado sobre un plenum de aire. La placa se describe con el modelo de Biot con fluido equivalente JCAL y el plenum como una cavidad acoplada. Los parámetros de la placa no se conocen de antemano: se obtienen ajustando el modelo a la vez a la ficha técnica del fabricante (ensayo ISO 354) y a la absorción del techo que se deduce del T30 medido en el aula.

Esta guía explica cómo usar la interfaz gráfica del simulador paso a paso, sin necesidad de saber programar ni conocer Julia, el lenguaje en el que está escrito. Está pensada para seguirse en orden:

- El Capítulo [2](@ref guia-cap-instalacion) explica cómo instalarlo y arrancarlo.
- El Capítulo [3](@ref guia-cap-ventana) presenta la ventana principal.
- Los Capítulos [4](@ref guia-cap-datos) a [8](@ref guia-cap-fem) recorren cada página de la interfaz en el orden en que se usan.
- El Capítulo [9](@ref guia-cap-flujo) resume qué hay que pulsar para obtener los resultados del TFG.
- El Capítulo [10](@ref guia-cap-problemas) recoge los problemas más habituales y cómo resolverlos.

En las capturas, los recuadros y flechas en rojo señalan los botones y campos que se mencionan en el texto, y los círculos numerados indican el orden en que se usan.

El repositorio no incluye la carpeta `Resultados/`: se crea al usar el simulador. Los resultados del TFG se obtienen siguiendo los pasos del Capítulo [9](@ref guia-cap-flujo); una vez calculados, se consultan en las páginas **“Resultados del ajuste”** y **“Validación FEM”** (Capítulos [7](@ref guia-cap-resultados) y [8](@ref guia-cap-fem)).
