# preparar.jl: instala los paquetes exactos del Manifest.toml de un entorno y los precompila.
# Lo lanza lanzador.ps1 con --project=<entorno>; toda la salida va a stdout para el registro del asistente.
redirect_stderr(stdout)
using Pkg
println(">> Julia ", VERSION, " | entorno: ", dirname(Base.active_project()))
flush(stdout)
Pkg.instantiate()
println(">> Paquetes instalados. Precompilando (la primera vez puede tardar 10-30 min)...")
flush(stdout)
Pkg.precompile()
println(">> Entorno listo.")
