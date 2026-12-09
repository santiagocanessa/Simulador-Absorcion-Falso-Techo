# [9. Flujo completo para obtener los resultados del TFG](@id guia-cap-flujo)

La Tabla 9.1 resume los pasos en orden. Los pasos 1 a 3 calculan los resultados; los pasos 4 y 5 los consultan y validan.

| **Paso** | **Página** | **Qué se hace** | **Tiempo** |
|:--- |:--- |:--- |:--- |
| 1 | Datos y Monte Carlo | Paso 1 con **“Fitzroy-Kuttruff”** y **“Por posición”**, el resto por defecto; se pulsa **“Ejecutar”**. | minutos |
| 2 | Optimizador | Se ejecuta el plan `conjunto` con ese residuo. | horas |
| 3 | Optimizador | Se ejecuta el plan `geometria`, que parte del resultado de `conjunto`. | ``\approx`` 3 h |
| 4 | Resultados del ajuste | Se elige **“Plan geometria”** y el caso `GE dA=0.86 d2=0.5 fv=0.15 f2=0.5 p=1.0`. | inmediato |
| 5 | Validación FEM | Plan `geometria`, bandas `125,250,500,1000`, **“Celda completa”** y `--Lp 0.4 --paris`. | 2,5 min/caso |
| 6 | Datos y Monte Carlo | Paso 2 con `fit_results_geometria` y el caso final; después, paso 3 para el aula 013. | minutos |

*Pasos para reproducir los resultados del TFG.*

Cada ejecución crea una carpeta nueva con la fecha y la hora, así que repetir un cálculo nunca borra los resultados anteriores.

Todas las carpetas de resultados están dentro de `SimuladorAbsorcion/Resultados/`:

| **Carpeta** | **Contenido** |
|:--- |:--- |
| `MonteCarloTecho/` | Residuo del techo del aula 016 (paso 1). |
| `MonteCarloAcoplado/` | Monte Carlo del modelo acoplado (paso 2). |
| `MonteCarloResiduoTecho/` | Residuo en las dos aulas (paso 3). |
| `Optimizador/ajustes/fit_results_<plan>/` | Resultados de cada plan del optimizador y, dentro, la carpeta `fem/` con la validación. |
| `Optimizador/planes/` | Planes creados con el editor. |
| `Calculos/` | Cálculos guardados desde **“Modelo de absorción”**. |
| `Imagenes/` | Análisis de la foto de la placa. |

*Carpetas de resultados.*
