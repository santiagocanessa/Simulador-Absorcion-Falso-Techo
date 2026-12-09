# validar_vs_fem.jl: compara la alfa de un caso del ajuste con la del FEM para la misma impedancia.
# Lee: la carpeta fit_results_<plan> y el slug del caso (argumentos).

include(joinpath(@__DIR__, "cavidad_acoplada.jl"))
using DelimitedFiles, Printf

length(ARGS) >= 2 || error("uso: julia validar_vs_fem.jl <carpeta_fit> <slug_del_caso> [f1,f2,...]")
dir, slug = ARGS[1], ARGS[2]
freqs = length(ARGS) >= 3 ? parse.(Float64, split(ARGS[3], ',')) :
        [175.9, 250.1, 300.6, 400.5, 500.0, 600.9, 800.7, 999.7, 1250.0]

M, hdr = readdlm(joinpath(dir, "fem_entrada.csv"), ','; header = true)
col = Dict(strip(string(h)) => i for (i, h) in enumerate(vec(hdr)))
row = findfirst(r -> String(M[r, col["slug"]]) == slug, 1:size(M, 1))
row === nothing && error("slug '$slug' no está en fem_entrada.csv")
g(name) = M[row, col[name]]

geom = CavAc.Geom(Lp = 1.0, dA = Float64(g("dA_m")), d2 = Float64(g("d2_m")),
                  fv = Float64(g("fv")), f2 = Float64(g("f2")),
                  curvep = Float64(g("curvep")), form = :fit)
rho0, c0 = Float64(g("rho0")), Float64(g("c0"))
th0, sth, thmin = Float64(g("th0")), Float64(g("sth")), Float64(g("thmin"))
thmaxs, thmaxl = Float64(g("thmax_small")), Float64(g("thmax_large"))

# Zs del FEM, interpolada igual que en fem_config.jl
raw = readdlm(joinpath(dir, String(g("zs_file"))), ','; skipstart = 1)
fz = Float64.(raw[:, 1]); zz = ComplexF64.(Float64.(raw[:, 2]), Float64.(raw[:, 3]))
function zs_at(f)
    f <= fz[1] && return zz[1]
    f >= fz[end] && return zz[end]
    i = searchsortedfirst(fz, f); t = (f - fz[i-1]) / (fz[i] - fz[i-1])
    return (1 - t) * zz[i-1] + t * zz[i]
end
zs = ComplexF64[zs_at(f) for f in freqs]

println("Caso ", slug, "   dA=", geom.dA, " d2=", geom.d2, " fv=", geom.fv, " f2=", geom.f2,
        "   rho0=", rho0, " c0=", c0)
th = vcat(CavAc.theta_nodes(thmin, thmaxs), CavAc.theta_nodes(thmin, thmaxl), [0.0])
t0 = time()
cc = CavAc.build_cache(geom, freqs, th; rho0 = rho0, c0 = c0, M = 24, N = 24, nc = 32)
@printf("caché: %.1f s\n\n", time() - t0)

a0  = CavAc.alpha_normal_f(cc, zs)
as  = CavAc.alpha_weighted_f(cc, zs, thmin, thmaxs, th0, sth)
al  = CavAc.alpha_weighted_f(cc, zs, thmin, thmaxl, th0, sth)
println(rpad("f [Hz]", 9), rpad("α(θ=0)", 10), rpad("aula peq.", 11), rpad("aula gran.", 12), "aula (media)")
for (i, f) in enumerate(freqs)
    @printf("%-9.1f %-10.4f %-11.4f %-12.4f %.4f\n", f, a0[i], as[i], al[i], (as[i] + al[i]) / 2)
end
println("\nCompara con el log del FEM (columnas alpha_FEM y aula_FEM) en esas frecuencias.")
