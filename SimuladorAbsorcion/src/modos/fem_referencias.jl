# fem_referencias.jl: referencias analíticas del FEM (TMM y reacción local), promedio del aula, autotest y convergencia.
# Lo incluye fem.jl.

function absorption_from_impedance(Zin::ComplexF64, cfg::FemConfig)
    Z0 = cfg.rho0 * cfg.c0
    R = (Zin - Z0) / (Zin + Z0)
    return real(1 - abs(R)^2)
end

# Referencias TMM / reaccion local (solo sobre la parte cubierta por el panel)

cavity_impedance_normal(f::Float64, d::Float64, cfg::FemConfig) =
    -im * cfg.rho0 * cfg.c0 * cot(2 * pi * f * d / cfg.c0)

function cavity_impedance_oblique(f::Float64, d::Float64, theta::Float64, cfg::FemConfig)
    kz = (2 * pi * f / cfg.c0) * cos(theta)
    return -im * cfg.rho0 * cfg.c0 * cot(kz * d)
end

function region_weights(cfg::FemConfig)
    Lp = cfg.Lp
    Lv = cfg.fv * Lp
    Lc = cfg.f2 * Lp
    d2 = min(cfg.d2, cfg.dA)
    xa, xb = cfg.outside == "local" ? (0.0, Lp) : panel_extent(cfg)
    ov(a, b) = max(0.0, min(b, xb) - max(a, xa))

    regions = [
        (d = d2, w = ov(0.0, Lv) / Lp),
        (d = cfg.dA, w = ov(Lv + Lc, Lp) / Lp),
    ]
    n = cfg.n_curve
    for j in 1:n
        s = (j - 0.5) / n
        push!(regions, (d = curve_depth(cfg, s),
                        w = ov(Lv + (j - 1) * Lc / n, Lv + j * Lc / n) / Lp))
    end
    return regions
end

function alpha_local_normal(f::Float64, cfg::FemConfig, Zs::ComplexF64)
    alpha = 0.0
    for region in region_weights(cfg)
        region.w == 0 && continue
        Zcav = cavity_impedance_normal(f, region.d, cfg)
        alpha += region.w * absorption_from_impedance(ComplexF64(Zs + Zcav), cfg)
    end
    return alpha
end

function alpha_diffuse_tmm(f::Float64, cfg::FemConfig, Zs::ComplexF64;
                           dtheta_deg::Float64=5.0)
    thetas = collect(0.0:deg2rad(dtheta_deg):deg2rad(78.0))
    num = 0.0
    den = 0.0
    Z0 = cfg.rho0 * cfg.c0
    regs = [r for r in region_weights(cfg) if r.w != 0]

    for theta in thetas
        wtheta = sin(2 * theta)
        alpha_theta = 0.0
        for region in regs
            Zcav = cavity_impedance_oblique(f, region.d, theta, cfg)
            Ztot = Zs + Zcav
            R = (Ztot * cos(theta) - Z0) / (Ztot * cos(theta) + Z0)
            alpha_theta += region.w * real(1 - abs(R)^2)
        end
        num += alpha_theta * wtheta
        den += wtheta
    end
    return num / den
end

# Absorcion de campo difuso (Paris, peso sin 2theta) por trapecio sobre los angulos dados.
function paris_diffuse(thetas_deg::Vector{Float64}, alphas::AbstractVector{Float64})
    length(thetas_deg) >= 3 || return NaN
    th = deg2rad.(thetas_deg)
    nt = length(th)
    num = 0.0
    den = 0.0
    for i in 1:nt
        lo = i == 1 ? th[1] : 0.5 * (th[i-1] + th[i])
        hi = i == nt ? th[nt] : 0.5 * (th[i] + th[i+1])
        wi = sin(2 * th[i]) * (hi - lo)
        num += wi * alphas[i]
        den += wi
    end
    return den > 0 ? num / den : NaN
end

# Malla de ángulos del aula (grados): 0 y, si se simetriza, +-theta
function aula_thetas(cfg::FemConfig)
    if cfg.paris
        g = collect(range(0.0, cfg.paris_thmax; length = max(cfg.n_ang, 10)))[2:end]
        th = cfg.simetrizar ? vcat(-reverse(g), g) : g
        return sort(unique(vcat(0.0, th)))
    end
    tmax = max(cfg.thmax_small, cfg.thmax_large)
    g = collect(range(cfg.thmin, tmax; length = cfg.n_ang))
    for t in (cfg.thmax_small, cfg.thmax_large)
        any(abs.(g .- t) .< 1e-6) || push!(g, t)
    end
    sort!(g)
    th = cfg.simetrizar ? vcat(-reverse(g), g) : g
    return sort(unique(vcat(0.0, th)))
end

# Cfg listo para correr: resuelve rad = auto y fija la malla de ángulos del aula
function prep_cfg(cfg::FemConfig)
    c = cfg.rad == "auto" ? with_cfg(cfg; rad = "none") : cfg
    c.aula_on && (c = with_cfg(c; thetas = aula_thetas(c)))
    return c
end

# Promedio de alpha(theta) con peso gaussiano entre thmin y thmax (trapecio); +theta y -theta se promedian antes
function room_weighted(cfg::FemConfig, thetas::Vector{Float64}, row::AbstractVector{Float64},
                       thmax::Float64)
    pos = sort(unique(round.(abs.(thetas); digits = 9)))
    sel = [t for t in pos if cfg.thmin - 1e-9 <= t <= thmax + 1e-9]
    length(sel) >= 2 || return NaN
    a = Float64[]
    for t in sel
        v = [row[j] for j in eachindex(thetas) if abs(abs(thetas[j]) - t) < 1e-6]
        push!(a, sum(v) / length(v))
    end
    th = deg2rad.(sel)
    w = exp.(-(th .- deg2rad(cfg.th0)) .^ 2 ./ (2 * deg2rad(cfg.sth)^2))
    cfg.peso_sen2t && (w .*= sin.(2 .* th))
    num = 0.0
    den = 0.0
    for i in 1:length(sel)-1
        dt = th[i+1] - th[i]
        num += 0.5 * dt * (w[i] * a[i] + w[i+1] * a[i+1])
        den += 0.5 * dt * (w[i] + w[i+1])
    end
    return num / den
end

# Promedio de Paris: peso sin 2theta de 0 a paris_thmax (trapecio); +theta y -theta se promedian antes
function room_paris(cfg::FemConfig, thetas::Vector{Float64}, row::AbstractVector{Float64})
    pos = sort(unique(round.(abs.(thetas); digits = 9)))
    sel = [t for t in pos if t <= cfg.paris_thmax + 1e-9]
    a = [sum(row[j] for j in eachindex(thetas) if abs(abs(thetas[j]) - t) < 1e-6) /
         count(j -> abs(abs(thetas[j]) - t) < 1e-6, eachindex(thetas)) for t in sel]
    th = deg2rad.(sel)
    w = sin.(2 .* th)
    num = 0.0
    den = 0.0
    for i in 1:length(sel)-1
        dt = th[i+1] - th[i]
        num += 0.5 * dt * (w[i] * a[i] + w[i+1] * a[i+1])
        den += 0.5 * dt * (w[i] + w[i+1])
    end
    return num / den
end

# Media de las dos aulas (pequeña y grande)
function aula_alpha(cfg::FemConfig, thetas, row)
    cfg.paris && return room_paris(cfg, thetas, row)
    v = [room_weighted(cfg, thetas, row, tm) for tm in (cfg.thmax_small, cfg.thmax_large)]
    return sum(v) / length(v)
end

# Referencia de reacción local con ángulo: Zin = Zs + Zcav(normal), R con cos(theta)
function alpha_local_theta(f::Float64, th_deg::Float64, cfg::FemConfig, Zs::ComplexF64)
    th = deg2rad(th_deg)
    Z0 = cfg.rho0 * cfg.c0
    a = 0.0
    for r in region_weights(cfg)
        r.w == 0 && continue
        Z = Zs + cavity_impedance_normal(f, r.d, cfg)
        R = (Z * cos(th) - Z0) / (Z * cos(th) + Z0)
        a += r.w * (1 - abs2(R))
    end
    return a
end

# Autotest ampliado

mutable struct Tally
    ok::Int
    bad::Int
end

function check!(t::Tally, name::String, cond::Bool, detail::String="")
    if cond
        t.ok += 1
        println("  [OK]    ", name, "   ", detail)
    else
        t.bad += 1
        println("  [FALLO] ", name, "   ", detail)
    end
end

# Referencia analítica: cavidad uniforme con paredes rígidas, incidencia oblicua y capa local Zs
function alpha_modal_oblique(f, theta, Zs, d, L, cfg::FemConfig; nmax::Int=800)
    w = 2pi * f
    k = w / cfg.c0
    kx = k * sin(theta)
    iexp(a) = abs(a) < 1e-12 ? complex(L) : (1 - exp(-im * a * L)) / (im * a)
    V0 = 0.0 + 0.0im
    for n in 0:nmax
        q = n * pi / L
        Pc = 0.5 * (iexp(kx - q) + iexp(kx + q))        # int P cos(qx) dx
        epsn = n == 0 ? 1.0 : 0.5
        Pn = Pc / (L * epsn)
        kz = sqrt(complex(k^2 - q^2))
        Zn = -im * w * cfg.rho0 * cot(kz * d) / kz
        vn = Pn / (Zs + Zn)
        V0 += vn * conj(Pc) / L                          # (1/L) int v e^(+i kx x) dx
    end
    zeta = (1 / V0) * cos(theta)
    Z0 = cfg.rho0 * cfg.c0
    return 4 * real(zeta) * Z0 / abs2(zeta + Z0)
end

function run_selftest(cfg::FemConfig)
    t = Tally(0, 0)
    d = 0.40
    base = with_cfg(cfg; dA=d, d2=d, fv=0.0, f2=0.0, curvep=2.0, curve_form="power",
        plate_on=false, panel_x0=0.0, panel_len=0.0, outside="rigid", rad="none",
        zs_file="", thetas=[0.0], outdir=joinpath(cfg.outdir, "selftest"))
    msh = build_mesh(base)
    fem = assemble_plenum(base, msh)
    println("SELFTEST: cavidad uniforme de $d m, Lp = $(base.Lp) m, h = $(base.mesh_h), orden $(base.order)")

    # [1] Normal, local, contra Zs + Zcav
    println("\n[1] Cavidad uniforme, incidencia normal: Zin_FEM vs Zs + Zcav")
    maxerr = 0.0
    for f in (125.0, 250.0, 500.0, 1000.0)
        Zs = surface_impedance(f, base)
        r = solve_frequency(fem, f, Zs, base; thetas_deg=[0.0])[1]
        Zref = Zs + cavity_impedance_normal(f, d, base)
        err = abs(r.Zin - Zref) / abs(Zref)
        maxerr = max(maxerr, err)
        @printf("      f=%7.1f  Zin=%10.3f%+10.3fi  ref=%10.3f%+10.3fi  err=%.2e\n",
            f, real(r.Zin), imag(r.Zin), real(Zref), imag(Zref), err)
    end
    check!(t, "Zin normal", maxerr < 1e-3, @sprintf("(err max %.2e)", maxerr))

    # [2] Oblicua: serie modal analitica
    println("\n[2] Incidencia oblicua (rad = none): alpha FEM vs serie modal en cosenos")
    maxd = 0.0
    for th in (30.0, 60.0), f in (250.0, 500.0, 1000.0)
        Zs = surface_impedance(f, base)
        a_fem = solve_frequency(fem, f, Zs, base; thetas_deg=[th])[1].alpha
        a_ref = alpha_modal_oblique(f, deg2rad(th), Zs, d, base.Lp, base)
        maxd = max(maxd, abs(a_fem - a_ref))
        @printf("      th=%4.0f f=%7.1f  FEM=%.5f  analitico=%.5f\n", th, f, a_fem, a_ref)
    end
    check!(t, "alpha oblicua", maxd < 3e-3, @sprintf("(|dalpha| max %.2e)", maxd))

    # [3] Floquet: balance de energia
    println("\n[3] Radiacion de Floquet: potencia absorbida vs 1 - sum|R_m|^2")
    cfgF = with_cfg(base; rad="floquet")
    maxd = 0.0
    bad_range = false
    for th in (0.0, 30.0), f in (250.0, 500.0, 1000.0, 1500.0)
        Zs = surface_impedance(f, cfgF)
        r = solve_frequency(fem, f, Zs, cfgF; thetas_deg=[th])[1]
        maxd = max(maxd, abs(r.alpha - r.alphaR))
        bad_range |= !(-1e-6 <= r.alpha <= 1 + 1e-6)
        @printf("      th=%4.0f f=%7.1f  alpha_pot=%.5f  alpha_R=%.5f\n", th, f, r.alpha, r.alphaR)
    end
    check!(t, "balance de energia", maxd < 5e-3, @sprintf("(|dif| max %.2e)", maxd))
    check!(t, "0 <= alpha <= 1", !bad_range)

    # [4] Modos de viga
    println("\n[4] Modos de la placa: autovalores analiticos y ortonormalidad")
    a = base.Lp
    xl = collect(range(0.0, a, length=11))
    lam, _ = beam_modes(a, 6, :ss, :ss, xl)
    err_ss = maximum(abs.(lam[1:5] ./ [(m * pi / a)^4 for m in 1:5] .- 1))
    check!(t, "apoyada-apoyada", err_ss < 1e-4, @sprintf("(err rel %.1e)", err_ss))
    lamc, _ = beam_modes(a, 3, :clamped, :clamped, xl)
    err_c = abs(lamc[1] / (4.7300407 / a)^4 - 1)
    check!(t, "empotrada-empotrada", err_c < 1e-4, @sprintf("(err rel %.1e)", err_c))
    lamf, _ = beam_modes(a, 4, :free, :free, xl)
    err_f = abs(lamf[3] / (4.7300407 / a)^4 - 1)
    check!(t, "libre-libre (2 modos rigidos + 1o flexible)",
        lamf[1] < 1e-6 && lamf[2] < 1e-6 && err_f < 1e-4, @sprintf("(err rel %.1e)", err_f))

    cfgP = with_cfg(base; plate_on=true, Rf=0.0, ms=0.0, E=2.0e9, nu=0.3, eta=0.03,
        rho_plate=700.0, h_plate=15e-3, n_modes=60, bc_left="ss", bc_right="ss")
    femP = assemble_plenum(cfgP, msh)
    SP = femP.surf
    G = SP.Phi' * SP.C
    err_orth = maximum(abs.(G[1:8, 1:8] - I))
    check!(t, "Phi' Bp Phi = I (8 primeros modos)", err_orth < 2e-3, @sprintf("(%.1e)", err_orth))

    # [5] Limites de la placa
    println("\n[5] Limites de la placa acoplada")
    cfg_rigid = with_cfg(cfgP; E=1.0e15)
    amax = 0.0
    for f in (250.0, 500.0, 1000.0)
        Zs = surface_impedance(f, cfg_rigid)
        amax = max(amax, solve_frequency(femP, f, Zs, cfg_rigid; thetas_deg=[0.0])[1].alpha)
    end
    check!(t, "E -> inf: placa rigida, alpha -> 0", amax < 1e-6, @sprintf("(alpha max %.1e)", amax))

    cfg_mass = with_cfg(cfgP; E=1.0e-2, Rf=200.0)
    maxerr = 0.0
    for f in (125.0, 250.0, 500.0, 1000.0)
        Zs = surface_impedance(f, cfg_mass)
        r = solve_frequency(femP, f, Zs, cfg_mass; thetas_deg=[0.0])[1]
        Zref = Zs + im * 2pi * f * cfg_mass.rho_plate * cfg_mass.h_plate +
               cavity_impedance_normal(f, d, cfg_mass)
        maxerr = max(maxerr, abs(r.Zin - Zref) / abs(Zref))
    end
    check!(t, "E -> 0: ley de masa (Zs + i w rho h + Zcav)", maxerr < 3e-2,
        @sprintf("(err max %.2e, limitado por n_modes)", maxerr))

    cfg_sym = with_cfg(cfgP; E=2.0e9)
    f = 400.0
    rs = solve_frequency(femP, f, surface_impedance(f, cfg_sym), cfg_sym;
        thetas_deg=[0.0], fields=true)[1]
    ratio = abs(rs.a[2]) / abs(rs.a[1])
    check!(t, "incidencia normal: modos pares no excitados", ratio < 1e-3,
        @sprintf("(|a2|/|a1| = %.1e, |a3|/|a1| = %.2f)", ratio, abs(rs.a[3]) / abs(rs.a[1])))

    f = 500.0
    r2 = solve_frequency(femP, f, surface_impedance(f, cfg_sym), cfg_sym;
        thetas_deg=[30.0, -30.0])
    check!(t, "simetria alpha(+th) = alpha(-th)", abs(r2[1].alpha - r2[2].alpha) < 2e-3,
        @sprintf("(%.5f vs %.5f)", r2[1].alpha, r2[2].alpha))

    # [6] Resonancia de la placa en vacio
    println("\n[6] Resonancia de la placa (sin cavidad) frente a la frecuencia analitica")
    D = plate_D(cfg_sym)
    rhoh = cfg_sym.rho_plate * cfg_sym.h_plate
    f1 = (pi / a)^2 * sqrt(D / rhoh) / (2pi)
    s = SP.C' * ones(length(SP.idx))
    fs = collect(range(0.6 * f1, 1.4 * f1, length=4001))
    zmin = Inf
    fmin_z = 0.0
    for f in fs
        w = 2pi * f
        Lam = (D * (1 + im * 0.001)) .* SP.lam .- w^2 * rhoh
        Zeq = a / (im * w * sum(s .^ 2 ./ Lam))
        if abs(Zeq) < zmin
            zmin = abs(Zeq)
            fmin_z = f
        end
    end
    check!(t, "|Zeq| minimo en f1", abs(fmin_z / f1 - 1) < 3e-2,
        @sprintf("(f1 = %.1f Hz, minimo en %.1f Hz)", f1, fmin_z))

    println("\nRESUMEN SELFTEST: $(t.ok) OK, $(t.bad) fallos")
    return t.bad
end

# Convergencia (malla, orden, modos, armonicos)

function run_convergence(cfg::FemConfig)
    fchk = (250.0, 500.0, 1000.0)
    th = [cfg.thetas[end]]
    zs_table = isempty(cfg.zs_file) ? nothing : load_zs_table(cfg.zs_file)
    function alphas(c::FemConfig, tag::String)
        c2 = with_cfg(c; outdir=joinpath(cfg.outdir, "conv_" * tag))
        fem = assemble_plenum(c2, build_mesh(c2))
        return [solve_frequency(fem, f, surface_impedance(f, c2, zs_table), c2;
                                thetas_deg=th)[1].alpha for f in fchk]
    end
    function series(title, items)
        println("\n", title, "   (theta = ", th[1], " grados, f = ", fchk, ")")
        res = [(lbl, alphas(c, replace(lbl, r"[^A-Za-z0-9]" => "_"))) for (lbl, c) in items]
        ref = res[end][2]
        for (lbl, a) in res
            @printf("  %-18s alpha = %s   max|d| vs ultimo = %.2e\n", lbl,
                join([@sprintf("%.4f", x) for x in a], " "), maximum(abs.(a .- ref)))
        end
    end

    h = cfg.mesh_h
    series("Malla", [("h=$(fmt(2h))", with_cfg(cfg; mesh_h=2h)),
                     ("h=$(fmt(h))", cfg),
                     ("h=$(fmt(h/2))", with_cfg(cfg; mesh_h=h / 2))])
    series("Orden", [("order=1", with_cfg(cfg; order=1)), ("order=2", with_cfg(cfg; order=2)),
                     ("order=3", with_cfg(cfg; order=3))])
    if cfg.plate_on
        n = cfg.n_modes
        series("Modos de placa", [("n_modes=$(div(n, 2))", with_cfg(cfg; n_modes=max(1, div(n, 2)))),
                                  ("n_modes=$n", cfg), ("n_modes=$(2n)", with_cfg(cfg; n_modes=2n))])
    end
    if cfg.rad == "floquet"
        n = cfg.n_harm
        series("Armonicos de Floquet", [("n_harm=$(div(n, 2))", with_cfg(cfg; n_harm=max(1, div(n, 2)))),
                                        ("n_harm=$n", cfg), ("n_harm=$(2n)", with_cfg(cfg; n_harm=2n))])
    end
    return nothing
end
