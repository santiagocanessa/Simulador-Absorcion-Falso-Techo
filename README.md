# Simulador de absorción de falso techo

Simulador con interfaz gráfica para calcular el coeficiente de absorción acústica α(f)
de un falso techo de placas porosas con plenum, y para ajustar ese modelo a medidas
reales: la ficha del fabricante (ISO 354) y el tiempo de reverberación (T30) de un aula.
Está escrito en [Julia](https://julialang.org/).

Qué permite hacer:

- **Modelo de absorción**: α(f) en tercios y octavas con un modelo Biot-JCAL de la
  placa (con doble porosidad, cara pintada y rendijas), la cavidad del plenum con
  acoplamiento lateral y el promedio en incidencia difusa.
- **Materiales y fichas**: catálogo editable de materiales, aulas y fichas de fabricante.
- **Datos y Monte Carlo**: Sabine/Eyring, absorción del aire e incertidumbre del
  residuo del techo a partir del T30 medido en el aula.
- **Optimizador**: ajuste conjunto ficha + aula (Nelder-Mead multiarranque en paralelo)
  y visualización de los resultados del ajuste.
- **Validación FEM** (opcional): comparación con un FEM 2D del plenum (Gridap + Gmsh).
- **Imagen de la placa**: análisis de una foto de la placa para estimar perforaciones
  y poros.

Hay dos formas de usarlo:

- **[Opción A](#opción-a--windows-sin-saber-julia)**: si usas Windows y no sabes nada de Julia.
- **[Opción B](#opción-b--ya-tengo-julia-instalado)**: si ya tienes Julia o usas Linux/macOS.

---

## Opción A — Windows, sin saber Julia

**Requisitos:** Windows 10 u 11 (64 bits), conexión a Internet la primera vez y unos
6 GB libres en el disco C:. No hace falta ser administrador ni instalar nada a mano.

1. Ve a **[Releases](../../releases/latest)** y descarga el `.zip` de la última versión.
   (Si usas el botón verde «Code → Download ZIP» también funciona, pero te bajas la
   versión en desarrollo, que puede no ser estable.)
2. **Descomprímelo.** No funciona si lo abres desde dentro del `.zip`.
3. Haz doble clic en **`Iniciar simulador.bat`**.
   Si Windows muestra «Windows protegió su PC», pulsa «Más información» →
   «Ejecutar de todas formas».
4. La primera vez se abre un asistente. Pulsa **«Instalar»**. Se descargan Julia (el
   lenguaje en que está escrito el simulador) y las librerías que usa: unos 3–4 GB,
   entre 20 y 45 minutos según la conexión. Al terminar, el simulador se abre solo.
   La validación FEM es opcional (casilla del asistente, ~1 GB más).
5. Las siguientes veces, `Iniciar simulador.bat` abre el simulador directamente.

Al arrancar aparece una ventana negra («no cierres esta ventana»): es el motor de
cálculo, y si la cierras se cierra también el simulador. La ventana del simulador
tarda en torno a un minuto en aparecer.

### Si algo falla

- `instalador\Reparar o reinstalar.bat` siempre abre el asistente. «Reparar /
  reinstalar» vuelve a comprobar todo e instala lo que falte. «Abrir registro»
  muestra el detalle de lo que ha pasado.
- Si el simulador se cierra con un error, la ventana negra se queda abierta con el
  mensaje. Para saber qué ha pasado, ayuda tener una captura de esa ventana o el
  archivo de `SimuladorAbsorcion\Logs\`. Puedes adjuntarlos en un
  [issue](../../issues).
- El simulador usa OpenGL, así que puede que no abra la ventana en máquinas virtuales
  o por escritorio remoto.

### Dónde se instala y cómo quitarlo

| Qué        | Dónde                                                                |
|------------|----------------------------------------------------------------------|
| Julia      | `%LOCALAPPDATA%\SimuladorAbsorcion` (solo si no estaba ya instalada) |
| Librerías  | `%USERPROFILE%\.julia`                                               |

Para desinstalarlo todo, basta con borrar esas dos carpetas y la del simulador.

---

## Opción B — Ya tengo Julia instalado

Requiere **Julia 1.11** (el `Manifest.toml` está generado con la 1.11.9). Con Julia
1.12 los ajustes largos pueden acabar en un fallo del recolector de memoria, así que
de momento no se recomienda. Con [juliaup](https://github.com/JuliaLang/juliaup):
`juliaup add 1.11`.

```bash
git clone https://github.com/smaque121/Simulador-Absorcion-Falso-Techo.git
cd Simulador-Absorcion-Falso-Techo/SimuladorAbsorcion
julia +1.11 --project=. -e "using Pkg; Pkg.instantiate()"
julia +1.11 -t auto,1 --gcthreads=1 --project=. main_gui.jl
```

`Pkg.instantiate()` instala exactamente las versiones de las librerías que fija
`Manifest.toml`. Solo hace falta la primera vez. En Windows, después basta con
`SimuladorAbsorcion\lanzar_gui.bat`.

También hay un menú de terminal sin interfaz gráfica: `julia +1.11 --project=. main.jl`.

Las partes opcionales tienen su propio entorno de Julia:

| Parte              | Carpeta                                  | Julia |
|--------------------|------------------------------------------|-------|
| Validación FEM     | `SimuladorAbsorcion/src/modos`           | 1.10  |
| Imagen de la placa | `SimuladorAbsorcion/src/scripts/Imagenes`| 1.11  |

Para usarlas, haz `Pkg.instantiate()` también en esas carpetas (con la versión de Julia
indicada). Para el FEM, si Julia 1.10 no es la versión por defecto, indica su
ejecutable en la variable de entorno `FEM_JULIA_EXE`.

---

## Estructura del repositorio

```
Iniciar simulador.bat          Lanzador para Windows (opción A)
LEEME - Cómo arrancar...txt    Instrucciones rápidas que van dentro del .zip
instalador/                    Asistente de instalación / reparación (PowerShell)
SimuladorAbsorcion/
├── main_gui.jl                Punto de entrada de la interfaz gráfica
├── main.jl                    Menú de terminal (lo reutiliza la GUI)
├── lanzar_gui.bat             Lanza la GUI con la línea de comandos recomendada
├── Project.toml               Dependencias de Julia
├── Manifest.toml              Versiones exactas de las dependencias
├── gui/                       Páginas de la interfaz (CImGui + ImPlot)
├── src/                       Modelo de absorción, optimizador y gráficas
│   ├── modos/                 FEM del plenum (entorno propio, Julia 1.10)
│   └── scripts/               Scripts de Monte Carlo, figuras, análisis de imagen y validación
├── Datos/                     Catálogo de materiales, aulas, fichas y medidas de T30
├── Logs/                      Registros de cada sesión (se crea al usar el simulador)
└── Resultados/                Salidas de los cálculos (se crea al usar el simulador)
```

## Créditos

El modelo de absorción de la placa porosa parte del código MATLAB original de
Luc Jaouen (Matelys, 2012). El modelo de doble porosidad sigue a Olny y Boutin,
*J. Acoust. Soc. Am.* 114(1), 2003.

## Licencia

<!-- Elige una licencia y añade el archivo LICENSE. Ten en cuenta que parte del código
     deriva de un original con licencia copyleft: revisa qué licencia tenía. -->
