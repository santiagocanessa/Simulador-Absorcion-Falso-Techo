# autotest_fit.jl: autotest del solver acoplado y del optimizador (bloques A, B, C... con un resumen al final).
# Lo incluye fit_joint_v12.jl y se ejecuta con RUN=autotest; usa los símbolos de ese script (S, CavAc, F_GRID, predict...).
# También guarda aquí el modelo de losa antiguo (jcal_vec, jcal_rhoK, slab_zs, layers_mat) que el ajuste ya no usa.

# Modelo de losa antiguo (solo autotest): (rho, K) del fluido equivalente JCAL como en CavAc.Layer (K = K_e/phi_b)
function jcal_vec(fr, d, air)
    bk = biot_bulk_waves(collect(Float64, fr), d.sigma, d.phi, d.tort, d.Lambda, d.Lambdap, d.k0p,
                         (1 - d.phi) * RHO_S, 1e9, POISSON, ETA_S, air)
    return ComplexF64.(bk.rho_eq), ComplexF64.(bk.K_e ./ bk.phi_b)
end
jcal_rhoK(f, d, air) = (r = jcal_vec([Float64(f)], d, air); (r[1][1], r[2][1]))

# Capa exacta a partir de un material suelto
layers_mat(fr, m, air, h, Rf, ms) =
    S.slab_layers(biot_bulk_waves(collect(Float64, fr), m.sigma, m.phi, m.tort, m.Lambda, m.Lambdap,
                                  m.k0p, (1 - m.phi) * RHO_S, 1e9, POISSON, ETA_S, air), h, Rf, ms)

# Antiguo: Zs = 2i Zc tan(kc h/2) + Rf + i w ms (sin rama en paralelo)
function slab_zs(freqs, d, air, h, Rf, ms)
    fr = collect(Float64, freqs)
    rho, K = jcal_vec(fr, d, air)
    return map(eachindex(fr)) do i
        omega = 2pi * fr[i]
        Zc = sqrt(rho[i] * K[i])
        kc = omega * sqrt(rho[i] / K[i])
        imag(kc) > 0 && (kc = -kc)
        ComplexF64(2im * Zc * tan(kc * h / 2) + Rf + im * omega * ms)
    end
end

function autotest(; dir = OUT_DIR)
    t0 = time()
    air  = air_properties(AIR_AULA_T, AIR_AULA_P)
    rho0, c0 = air.rho0, air.c0
    Z0 = rho0 * c0
    f   = collect(100.0:50.0:5000.0)
    thp = collect(0.0:6.0:78.0)
    rows = NamedTuple[]

    function reg!(grupo, caso, val; tol = NaN, nivel = :duro)
        est = !isfinite(val) ? "FALLO" :
              nivel == :info ? "INFO" :
              val <= tol ? "ok" : (nivel == :blando ? "AVISO" : "FALLO")
        push!(rows, (grupo = String(grupo), caso = String(caso), valor = Float64(val),
                     tol = Float64(tol), estado = est))
    end

    function grupo!(fn, nombre)
        try
            fn()
        catch e
            @warn "grupo $nombre falló y se salta" exception = (e, catch_backtrace())
            reg!("$nombre (excepción)", first(sprint(showerror, e), 120), NaN)
        end
    end

    mat0 = (sigma = 12000.0, phi = 0.92, tort = 1.4, Lambda = 90e-6, Lambdap = 270e-6, k0p = 5e-10)
    matsG = [("fibra tipica", mat0),
             ("ajuste sigma~1000", (sigma = 1000.0, phi = 0.97, tort = 1.0, Lambda = 33e-6,
                                    Lambdap = 317e-6, k0p = 18e-10)),
             ("denso sigma=40000", (sigma = 40000.0, phi = 0.90, tort = 1.6, Lambda = 40e-6,
                                    Lambdap = 120e-6, k0p = 2e-10))]

    function zsfam(nombre, fr)
        n = length(fr)
        nombre == "absorbente" ? fill(ComplexF64(0.5Z0 + 0.3im * Z0), n) :
        nombre == "blanda"     ? fill(ComplexF64(0.05Z0), n) :
        nombre == "rigida"     ? fill(ComplexF64(50Z0), n) :
        nombre == "nula"       ? zeros(ComplexF64, n) :
        nombre == "muy rigida" ? fill(ComplexF64(1e9 * Z0), n) :
        nombre == "JCAL"       ? slab_zs(fr, mat0, air, H_SAMPLE, 0.0, 0.0) :
                                 slab_zs(fr, mat0, air, H_SAMPLE, 0.0, 0.065)   # "JCAL+pintura" (Zs en serie, antiguo)
    end

    # cavidad plana de fondo rígido, reacción extendida, losa con Zs en serie (sin pérdidas de cavidad)
    function alpha_plana(fr, d, theta, zs)
        c = cosd(theta)
        Zc = [-im * Z0 / c * cot(2pi * x * d * c / c0) for x in fr]
        Z  = zs .+ Zc
        return [1 - abs2((Z[i] * c - Z0) / (Z[i] * c + Z0)) for i in eachindex(fr)]
    end

    geom(Lp, dA, d2, fv, f2) = CavAc.Geom(Lp = Lp, dA = dA, d2 = d2, fv = fv, f2 = f2,
                                          curvep = 2.0, form = :fit)
    # delta = pérdidas del plenum (IDL del ajuste); 0 = cavidad sin pérdidas
    cache(g, fr, th; M = 20, N = 20, nc = 24, delta = 0.0) =
        CavAc.build_cache(g, fr, th; rho0 = rho0, c0 = c0, M = M, N = N, nc = nc, delta = delta)
    maxdif(a, b) = maximum(abs.(a .- b))
    zsn = ("absorbente", "blanda", "rigida", "JCAL", "JCAL+pintura")
    ths = [0.0, 15.0, 30.0, 45.0, 60.0, 75.0]
    DELTAS = (0.005, 0.02, 0.06, 0.15)          # pérdidas del plenum probadas (el ajuste usa 0-0.15)

    malla(f0, f1, npo) = [f0 * 2.0^(k / npo) for k in 0:floor(Int, npo * log2(f1 / f0))]
    fz  = malla(60.0, 5700.0, 48)      # rejilla fina (curvas)
    fz2 = malla(80.0, 5700.0, 24)      # rejilla media (8 puntos por tercio)

    bandas_fino(fr, a) = [(ix = findall(x -> fc * 2.0^(-1/6) <= x < fc * 2.0^(1/6), fr);
                           isempty(ix) ? NaN : mean(a[ix])) for fc in THIRDS]

    function trap2(fr, nodes, wfun, afun)
        num = zeros(length(fr)); den = 0.0
        for i in 1:length(nodes)-1
            dT = nodes[i+1] - nodes[i]
            w0 = wfun(nodes[i]); w1 = wfun(nodes[i+1])
            num .+= 0.5 * dT .* (w0 .* afun(nodes[i]) .+ w1 .* afun(nodes[i+1]))
            den  += 0.5 * dT * (w0 + w1)
        end
        return num ./ den
    end
    paris_prom(fr, fa; dth = 3.0, thmax = 78.0) =
        trap2(fr, collect(0.0:dth:thmax), t -> sind(t) * cosd(t), fa)

    # A: cavidad plana acoplada == fórmula analítica
    grupo!("A") do
        println("[A] cavidad plana vs analítica")
        for d in (0.3, 0.45, 0.5, 0.9), Lp in (0.2, 0.4, 0.5)
            cc = cache(geom(Lp, d, d, 0.0, 0.0), f, ths)
            for zn in zsn
                zs = zsfam(zn, f)
                err = maximum(maxdif(CavAc.alpha_theta(cc, theta, zs), alpha_plana(f, d, theta, zs)) for theta in ths)
                reg!("A plana vs analitica", "d=$d Lp=$Lp zs=$zn", err; tol = 1e-7)
            end
        end
    end

    # B: geometrías degeneradas que deben ser planas
    grupo!("B") do
        println("[B] degeneradas")
        for d in (0.45, 0.9), fv in (0.1, 0.25), f2 in (0.0, 0.3), zn in ("JCAL+pintura", "absorbente")
            cc = cache(geom(0.4, d, d, fv, f2), f, ths)       # dA = d2: sin rebanadas
            zs = zsfam(zn, f)
            err = maximum(maxdif(CavAc.alpha_theta(cc, theta, zs), alpha_plana(f, d, theta, zs)) for theta in ths)
            reg!("B dA=d2 -> plana", "d=$d fv=$fv f2=$f2 zs=$zn", err; tol = 1e-6)
        end
        for zn in ("JCAL+pintura", "absorbente")
            cc = cache(geom(0.4, 0.9, 0.45, 1.0, 0.0), f, ths)   # fv = 1: todo a d2
            zs = zsfam(zn, f)
            err = maximum(maxdif(CavAc.alpha_theta(cc, theta, zs), alpha_plana(f, 0.45, theta, zs)) for theta in ths)
            reg!("B fv=1 -> plana a d2", "zs=$zn", err; tol = 1e-6)
        end
        # fv = f2 = 0 con dA > d2: solo es plana a incidencia normal
        for (dA, d2) in ((0.9, 0.45), (0.8, 0.5), (0.9, 0.5)), Lp in (0.4, 0.5),
            zn in ("JCAL+pintura", "absorbente")
            cc = cache(geom(Lp, dA, d2, 0.0, 0.0), f, [0.0])
            zs = zsfam(zn, f)
            reg!("B fv=f2=0, theta=0 -> plana dA", "dA=$dA d2=$d2 Lp=$Lp zs=$zn",
                 maxdif(CavAc.alpha_theta(cc, 0.0, zs), alpha_plana(f, dA, 0.0, zs)); tol = 1e-6)
        end
    end

    # C: continuidad cuando dA -> d2 (rejilla F_GRID; informativo)
    grupo!("C") do
        println("[C] continuidad dA -> d2")
        for (d2, fv, f2) in ((0.45, 0.25, 0.30), (0.50, 0.10, 0.45), (0.45, 0.30, 0.00))
            zs  = zsfam("JCAL+pintura", F_GRID)
            cc0 = cache(geom(0.4, d2, d2, fv, f2), F_GRID, ths)
            for Delta_D in (0.01, 0.005, 0.001, 0.0001)
                cc  = cache(geom(0.4, d2 + Delta_D, d2, fv, f2), F_GRID, ths)
                err = maximum(maxdif(aula_bands(CavAc.alpha_theta(cc, theta, zs)),
                                     aula_bands(CavAc.alpha_theta(cc0, theta, zs))) for theta in ths[1:5])
                reg!("C continuidad dA-d2=$(Delta_D)", "d2=$d2 fv=$fv f2=$f2", err; nivel = :info)
            end
        end
    end

    # Cf: lo mismo por tercios en rejilla fina (escalón de 1 mm). Si C avisa y Cf baja de 0.01, era aliasing
    grupo!("Cf") do
        println("[Cf] continuidad (por tercios, rejilla fina fz2)")
        for (d2, fv, f2) in ((0.45, 0.25, 0.3), (0.5, 0.1, 0.45), (0.45, 0.3, 0.0))
            cc = cache(geom(0.4, d2 + 0.001, d2, fv, f2), fz2, ths)
            zs = zsfam("JCAL+pintura", fz2)
            err = maximum(maxdif(bandas_fino(fz2, CavAc.alpha_theta(cc, theta, zs)),
                                 bandas_fino(fz2, alpha_plana(fz2, d2, theta, zs))) for theta in ths[1:5])
            reg!("Cf escalon 1 mm ~ plana (fz2)", "d2=$d2 fv=$fv f2=$f2", err; tol = 0.02, nivel = :blando)
        end
    end

    # E: pasividad, conservación de energía y losa rígida, sin y con pérdidas de cavidad (dloss)
    grupo!("E") do
        println("[E] pasividad / energía / rígida (δ = 0 y δ > 0)")
        for dl in (0.0, 0.02, 0.1),
            dA in (0.8, 0.9), d2 in (0.45, 0.5), fv in (0.0, 0.1, 0.25, 0.3), f2 in (0.0, 0.15, 0.3, 0.45)
            fv + f2 > 0.95 && continue
            dl > 0 && !(fv in (0.1, 0.3)) && continue          # con dloss > 0 solo un subconjunto (coste)
            cc  = cache(geom(0.4, dA, d2, fv, f2), f, thp; delta = dl)
            tag = "dA=$dA d2=$d2 fv=$fv f2=$f2 δ=$dl"
            exc = 0.0
            for zn in ("absorbente", "JCAL+pintura", "nula")
                zs = zsfam(zn, f)
                for theta in thp
                    a = CavAc.alpha_theta(cc, theta, zs)
                    exc = max(exc, maximum(a) - 1, -minimum(a))
                end
            end
            reg!("E pasividad 0<=alpha<=1", tag, exc; tol = 1e-8)
            if dl == 0.0     # sin pérdidas y con Zs imaginaria pura o nula no absorbe; con dloss > 0 sí puede
                z0 = zsfam("nula", f)
                reg!("E sin perdidas: alpha=0", tag,
                     maximum(maximum(abs.(CavAc.alpha_theta(cc, theta, z0))) for theta in thp); tol = 1e-5)
            end
            zr = zsfam("muy rigida", f)
            reg!("E losa rigida: alpha->0", tag,
                 maximum(maximum(abs.(CavAc.alpha_theta(cc, theta, zr))) for theta in thp); tol = 1e-5)
        end
    end

    # F: Paris y ponderada frente a la trapezoidal analítica (cavidad plana)
    grupo!("F") do
        println("[F] integración angular")
        function trap(nodes, wfun, afun)
            num = zeros(length(f)); den = 0.0
            for i in 1:length(nodes)-1
                dT = nodes[i+1] - nodes[i]
                num .+= 0.5 * dT .* (wfun(nodes[i]) .* afun(nodes[i]) .+ wfun(nodes[i+1]) .* afun(nodes[i+1]))
                den  += 0.5 * dT * (wfun(nodes[i]) + wfun(nodes[i+1]))
            end
            return num ./ den
        end
        for d in (0.45, 0.9), zn in ("JCAL+pintura", "absorbente")
            zs = zsfam(zn, f)
            g  = geom(0.4, d, d, 0.0, 0.0)
            cc6 = cache(g, f, collect(0.0:6.0:78.0))
            cc2 = cache(g, f, collect(0.0:2.0:78.0))
            ref = trap(collect(0.0:6.0:78.0), t -> sind(t) * cosd(t), t -> alpha_plana(f, d, t, zs))
            p6  = CavAc.alpha_paris_f(cc6, zs; dth = 6.0)
            reg!("F Paris == trapecio analitico", "d=$d zs=$zn", maxdif(p6, ref); tol = 1e-7)
            reg!("F Paris dth=6 vs dth=2", "d=$d zs=$zn",
                 maxdif(p6, CavAc.alpha_paris_f(cc2, zs; dth = 2.0)); tol = 0.01, nivel = :blando)
            nodes = CavAc.theta_nodes(30.0, 53.0)
            ccw = cache(g, f, nodes)
            refw = trap(nodes, t -> exp(-(t - 45.0)^2 / (2 * 16.0^2)), t -> alpha_plana(f, d, t, zs))
            reg!("F ponderada == trapecio analitico", "d=$d zs=$zn",
                 maxdif(CavAc.alpha_weighted_f(ccw, zs, 30.0, 53.0, 45.0, 16.0), refw); tol = 1e-7)
        end
    end

    # H: simetría theta <-> -theta (también con dloss)
    grupo!("H") do
        println("[H] simetría")
        for dl in (0.0, 0.05), (dA, d2, fv, f2) in ((0.9, 0.45, 0.25, 0.3), (0.8, 0.5, 0.1, 0.45), (0.9, 0.5, 0.25, 0.0))
            cc = cache(geom(0.4, dA, d2, fv, f2), f, [-45.0, -20.0, 20.0, 45.0]; delta = dl)
            zs = zsfam("JCAL+pintura", f)
            err = max(maxdif(CavAc.alpha_theta(cc, -45.0, zs), CavAc.alpha_theta(cc, 45.0, zs)),
                      maxdif(CavAc.alpha_theta(cc, -20.0, zs), CavAc.alpha_theta(cc, 20.0, zs)))
            reg!("H simetria theta/-theta", "dA=$dA d2=$d2 fv=$fv f2=$f2 δ=$dl", err; tol = 1e-6)
        end
    end

    # M: el perfil del ajuste (depth_profile) y las rebanadas del solver tienen el mismo volumen
    grupo!("M") do
        println("[M] profundidad media")
        pf0, cp0 = PROFILE[], CURVE_P[]
        try
            PROFILE[] = :curve; CURVE_P[] = 2.0
            for dA in (0.8, 0.9), d2 in (0.45, 0.5), fv in (0.0, 0.1, 0.25, 0.3), f2 in (0.0, 0.15, 0.3, 0.45)
                fv + f2 > 0.95 && continue
                m1 = sum(w * dd for (dd, w) in depth_profile(dA, f2, d2, fv))
                L, dtop, w, h = CavAc.build_slices(geom(0.4, dA, d2, fv, f2); nc = 24)
                m2 = dtop + (isempty(w) ? 0.0 : sum(w .* h) / L)
                reg!("M profundidad media ajuste vs solver", "dA=$dA d2=$d2 fv=$fv f2=$f2",
                     abs(m1 - m2); tol = 1e-3)
            end
        finally
            PROFILE[] = pf0; CURVE_P[] = cp0
        end
    end

    # D: convergencia en M, N y número de rebanadas (Paris, Lp = 0.4); M y N son topes. Se repite con dloss > 0
    grupo!("D") do
        println("[D] convergencia (lento)")
        rfast = (CC_FAST.M, CC_FAST.N, CC_FAST.nc)
        rref  = (52, 36, 48)
        resols = unique(((12, 12, 16), (20, 20, 24), rfast, rref))
        for dl in (0.0, 0.03),
            (dA, d2, fv, f2) in ((0.9, 0.45, 0.25, 0.3), (0.9, 0.45, 0.25, 0.0),
                                 (0.8, 0.5, 0.25, 0.45), (0.9, 0.5, 0.25, 0.15))
            dl > 0 && f2 == 0.0 && continue
            g  = geom(0.4, dA, d2, fv, f2)
            zs = zsfam("JCAL+pintura", f)
            a = Dict(r => CavAc.alpha_paris_f(cache(g, f, thp; M=r[1], N=r[2], nc=r[3], delta = dl), zs; dth = 6.0) for r in resols)
            tag = "dA=$dA d2=$d2 fv=$fv f2=$f2 δ=$dl"
            lo  = f .<= 2000
            dd  = abs.(a[rfast] .- a[rref])
            reg!("D CC_FAST vs (52,36,48), f<=2k", tag, maximum(dd[lo]); tol = 0.02, nivel = :blando)
            reg!("D CC_FAST vs (52,36,48), f<=5k", tag, maximum(dd); tol = 0.02, nivel = :blando)
            reg!("D (20,20,24) vs (52,36,48), f<=5k", tag, maxdif(a[(20, 20, 24)], a[rref]); nivel = :info)
            reg!("D (12,12,16) vs (52,36,48), f<=5k", tag, maxdif(a[(12, 12, 16)], a[rref]); nivel = :info)
        end
    end

    # G: modelo de losa. Zs (JCAL rígido, red en T, antiguo) frente a Biot completo, cavidad plana, theta = 0
    grupo!("G") do
        println("[G] Zs (legacy) vs Biot")
        for (nm, m) in matsG, d in (0.45, 0.9), ms in (0.0, 0.065)
            tag = "$nm d=$d ms=$ms"
            try
                rho1 = (1 - m.phi) * RHO_S
                ab(E) = real.(alpha_at_angle(0.0,
                        biot_bulk_waves(F_GRID, m.sigma, m.phi, m.tort, m.Lambda, m.Lambdap, m.k0p,
                                        rho1, E, POISSON, ETA_S, air),
                        biot_porosity(m.phi, nothing), H_SAMPLE, air;
                        d_air = d, Rf = 0.0, ms = ms, react = :extended))
                az = alpha_plana(F_GRID, d, 0.0, slab_zs(F_GRID, m, air, H_SAMPLE, 0.0, ms))
                arig, asof = ab(1e12), ab(1e6)
                reg!("G Zs vs Biot rigido (E=1e12): red en T", tag, maxdif(az, arig); nivel = :info)
                reg!("G Biot rigido vs Biot E=1e6: marco elastico", tag, maxdif(arig, asof); nivel = :info)
                reg!("G Zs vs Biot E=1e6: total", tag, maxdif(az, asof); nivel = :info)
            catch e
                @warn "grupo G falló" caso = tag exception = e
                reg!("G Zs vs Biot (error)", tag, NaN)
            end
        end
    end

    # Fluido equivalente JCAL (rho, K macroscópicos) como lo usa la capa
    fluido(fr, m) = jcal_vec(fr, m, air)

    # :serie = modelo antiguo (Zs de incidencia normal, sin rama en paralelo) + cavidad plana a theta
    # :exacto = capa de fluido equivalente con matriz ABCD completa, ángulo incluido
    function alpha_modelo(fr, m, d, ms, theta; modo = :exacto, h = H_SAMPLE)
        rho, K = fluido(fr, m)
        c_theta = cosd(theta); s_theta = sind(theta)
        a = zeros(length(fr))
        for (i, x) in enumerate(fr)
            om = 2pi * x; k0 = om / c0
            kc = om * sqrt(rho[i] / K[i]); imag(kc) > 0 && (kc = -kc)
            ZL = -im * Z0 / c_theta * cot(k0 * d * c_theta)
            if modo == :exacto
                kz = sqrt(kc^2 - (k0 * s_theta)^2); imag(kz) > 0 && (kz = -kz)
                Zz = om * rho[i] / kz
                Zin = (cos(kz * h) * ZL + im * Zz * sin(kz * h)) /
                      (im * sin(kz * h) / Zz * ZL + cos(kz * h))
            else
                Zc = sqrt(rho[i] * K[i])
                Zin = ZL + 2im * Zc * tan(kc * h / 2)
            end
            Z = Zin + im * om * ms
            a[i] = 1 - abs2((Z * c_theta - Z0) / (Z * c_theta + Z0))
        end
        return a
    end

    # Biot completo; rho1 = nothing -> (1-phi) rho_s; rho1 grande = marco que no se traslada
    function alpha_biot(fr, m, d, ms, theta, E; rho1 = nothing)
        bk = biot_bulk_waves(fr, m.sigma, m.phi, m.tort, m.Lambda, m.Lambdap, m.k0p,
                             rho1 === nothing ? (1 - m.phi) * RHO_S : rho1, E, POISSON, ETA_S, air)
        return real.(alpha_at_angle(theta, bk, biot_porosity(m.phi, nothing), H_SAMPLE, air;
                                    d_air = d, Rf = 0.0, ms = ms, react = :extended))
    end

    # F2: Paris, paso angular (cavidad plana analítica, a nivel de tercio)
    grupo!("F2") do
        println("[F2] Paris: paso angular, plana analítica")
        pasos = (6.0, 3.0, 2.0, 1.5, 1.0)
        peor = Dict(p => 0.0 for p in pasos)
        for d in (0.3, 0.45, 0.5, 0.9), zn in zsn
            zs  = zsfam(zn, F_GRID)
            fa  = theta -> alpha_plana(F_GRID, d, theta, zs)
            ref = aula_bands(paris_prom(F_GRID, fa; dth = 0.25))
            for p in pasos
                e = maxdif(aula_bands(paris_prom(F_GRID, fa; dth = p)), ref)
                peor[p] = max(peor[p], e)
                reg!("F2 Paris plana dth=$(p) vs 0.25 (tercio)", "d=$d zs=$zn", e; tol = 0.01, nivel = :blando)
            end
        end
        println("  peor error por tercio según dth: ",
                join(["$(p)°: $(round(peor[p], digits = 4))" for p in pasos], "   "))
    end

    # F2b: lo mismo con el solver acoplado (bóveda), referencia dth = 1 grado
    grupo!("F2b") do
        println("[F2b] Paris: paso angular, bóveda acoplada")
        for (dA, d2, fv, f2) in ((0.9, 0.45, 0.25, 0.3), (0.8, 0.5, 0.25, 0.45), (0.9, 0.45, 0.25, 0.0))
            g  = geom(0.4, dA, d2, fv, f2)
            cc = cache(g, F_GRID, collect(0.0:1.0:78.0))
            zs = zsfam("JCAL+pintura", F_GRID)
            ref = aula_bands(CavAc.alpha_paris_f(cc, zs; dth = 1.0))
            for p in (6.0, 3.0, 2.0)
                e = maxdif(aula_bands(CavAc.alpha_paris_f(cc, zs; dth = p)), ref)
                reg!("F2b Paris bóveda dth=$(p) vs 1 (tercio)", "dA=$dA d2=$d2 fv=$fv f2=$f2", e;
                     tol = 0.01, nivel = :blando)
            end
        end
    end

    # F3: ponderada 30-53 grados, paso angular
    grupo!("F3") do
        println("[F3] ponderada 30–53°: paso angular")
        gw = t -> exp(-(t - 45.0)^2 / (2 * 16.0^2))
        for d in (0.45, 0.9), zn in ("JCAL+pintura", "absorbente")
            zs = zsfam(zn, F_GRID)
            fa = theta -> alpha_plana(F_GRID, d, theta, zs)
            ref = aula_bands(trap2(F_GRID, CavAc.theta_nodes(30.0, 53.0; dth = 0.25), gw, fa))
            for p in (4.0, 3.0, 2.0, 1.0, 0.5)
                e = maxdif(aula_bands(trap2(F_GRID, CavAc.theta_nodes(30.0, 53.0; dth = p), gw, fa)), ref)
                reg!("F3 ponderada plana dth=$(p) vs 0.25 (tercio)", "d=$d zs=$zn", e; tol = 0.005, nivel = :blando)
            end
        end
        for (dA, d2, fv, f2) in ((0.9, 0.45, 0.25, 0.3), (0.8, 0.5, 0.25, 0.45))
            g  = geom(0.4, dA, d2, fv, f2)
            cc = cache(g, F_GRID, collect(30.0:1.0:53.0))
            zs = zsfam("JCAL+pintura", F_GRID)
            ref = aula_bands(CavAc.alpha_weighted_f(cc, zs, 30.0, 53.0, 45.0, 16.0; dth = 1.0))
            for p in (4.0, 3.0, 2.0)
                e = maxdif(aula_bands(CavAc.alpha_weighted_f(cc, zs, 30.0, 53.0, 45.0, 16.0; dth = p)), ref)
                reg!("F3 ponderada bóveda dth=$(p) vs 1 (tercio)", "dA=$dA d2=$d2 fv=$fv f2=$f2", e;
                     tol = 0.005, nivel = :blando)
            end
        end
    end

    # F4: efecto del ángulo máximo de Paris (solo informativo)
    grupo!("F4") do
        println("[F4] Paris: ángulo máximo")
        for d in (0.45, 0.9), zn in ("JCAL+pintura", "absorbente")
            zs = zsfam(zn, F_GRID)
            fa = theta -> alpha_plana(F_GRID, d, theta, zs)
            wp = t -> sind(t) * cosd(t)
            a78 = aula_bands(trap2(F_GRID, collect(0.0:1.0:78.0), wp, fa))
            for tm in (70.0, 85.0, 89.0)
                at = aula_bands(trap2(F_GRID, collect(0.0:1.0:tm), wp, fa))
                reg!("F4 Paris thmax=$(tm) vs 78 (tercio)", "d=$d zs=$zn", maxdif(at, a78); nivel = :info)
            end
        end
    end

    # F5: Gauss-Legendre compuesto frente a trapecio fino
    grupo!("F5") do
        println("[F5] cuadratura de Gauss compuesta vs trapecio fino")
        wp = t -> sind(t) * cosd(t)
        gw = t -> exp(-(t - 45.0)^2 / (2 * 16.0^2))
        for d in (0.45, 0.9), zn in ("JCAL+pintura", "absorbente")
            zs = zsfam(zn, F_GRID)
            fa = theta -> alpha_plana(F_GRID, d, theta, zs)
            ref = aula_bands(trap2(F_GRID, collect(0.0:0.25:78.0), wp, fa))
            for np in (2, 3, 4, 6)
                nodes, wq = CavAc.paris_rule(78.0; npan = np, order = 4)
                ag = sum(wq[i] .* fa(nodes[i]) for i in eachindex(nodes))
                reg!("F5 Paris Gauss npan=$np ($(4np) nodos) vs trapecio 0.25 (plana, tercio)", "d=$d zs=$zn",
                     maxdif(aula_bands(ag), ref); tol = 0.01, nivel = :blando)
            end
            refw = aula_bands(trap2(F_GRID, CavAc.theta_nodes(30.0, 53.0; dth = 0.25), gw, fa))
            for np in (1, 2, 4)
                nodes, wq = CavAc.weighted_rule(30.0, 53.0; npan = np, order = 4)
                ww = wq .* gw.(nodes)
                aw = sum(ww[i] .* fa(nodes[i]) for i in eachindex(nodes)) ./ sum(ww)
                reg!("F5 ponderada Gauss npan=$np ($(4np) nodos) vs trapecio 0.25 (plana, tercio)", "d=$d zs=$zn",
                     maxdif(aula_bands(aw), refw); tol = 0.005, nivel = :blando)
            end
        end
        for (dA, d2, fv, f2) in ((0.9, 0.45, 0.25, 0.3), (0.8, 0.5, 0.25, 0.45))
            g = geom(0.4, dA, d2, fv, f2)
            gn = [CavAc.paris_nodes(78.0; npan = np, order = 4) for np in (3, 4, 6)]
            cc = cache(g, F_GRID, vcat(collect(0.0:1.0:78.0), gn...))
            zs = layers_mat(F_GRID, mat0, air, H_SAMPLE, 0.0, 0.065)
            ref = aula_bands(CavAc.alpha_paris_f(cc, zs; dth = 1.0))
            for np in (3, 4, 6)
                e = maxdif(aula_bands(CavAc.alpha_paris_f(cc, zs; rule = :gauss, npan = np)), ref)
                reg!("F5 Paris Gauss npan=$np ($(4np) nodos) vs trapecio 1° (bóveda, tercio)",
                     "dA=$dA d2=$d2 fv=$fv f2=$f2", e; tol = 0.01, nivel = :blando)
            end
        end
    end

    # F6: Paris acoplado, convergencia de Gauss en u = sin^2(theta) (sin y con dloss)
    grupo!("F6") do
        println("[F6] Paris acoplado: convergencia de Gauss en u = sin²θ")
        nps, nref = (8, 12, 16, 22, 32, 48), 64
        for dl in (0.0, 0.03), (dA, d2, fv, f2) in ((0.9, 0.45, 0.25, 0.3), (0.9, 0.5, 0.10, 0.45))
            g   = geom(0.4, dA, d2, fv, f2)
            th  = unique(vcat([CavAc.paris_nodes(78.0; npan = np, order = 4) for np in (nps..., nref)]...))
            cc  = CavAc.build_cache(g, F_GRID, th; rho0 = rho0, c0 = c0, M = CC_FAST.M,
                                    N = CC_FAST.N, nc = CC_FAST.nc, store_Y = false, delta = dl)
            ly  = layers_mat(F_GRID, mat0, air, H_SAMPLE, 0.0, 0.065)
            ref = CavAc.alpha_paris_f(cc, ly; rule = :gauss, npan = nref)
            tag = "dA=$dA d2=$d2 fv=$fv f2=$f2 δ=$dl"
            for np in nps
                a = CavAc.alpha_paris_f(cc, ly; rule = :gauss, npan = np)
                e3 = maxdif(aula_bands(a), aula_bands(ref))
                ep = maxdif(a, ref)
                jp = argmax(abs.(a .- ref))
                reg!("F6 Paris npan=$np ($(4np) nodos) vs $nref (tercio)", tag, e3; tol = 0.005, nivel = :blando)
                reg!("F6 Paris npan=$np vs $nref (punto, f=$(round(Int, F_GRID[jp])) Hz)", tag, ep; nivel = :info)
            end
        end
    end

    # G2: curvas Zs (serie, antiguo), fluido exacto (ABCD), capa exacta y Biot rígido
    curvas = Vector{Vector{Any}}()
    grupo!("G2") do
        println("[G2] Zs serie vs ABCD exacto vs Biot rígido (rejilla fina)")
        bb(a, b) = maximum(abs.(bandas_fino(fz, a) .- bandas_fino(fz, b)))
        mxT = Dict("ex_bio" => 0.0, "se_bio" => 0.0, "se_ex" => 0.0)
        mxP = Dict("ex_bio" => 0.0, "se_bio" => 0.0, "se_ex" => 0.0)
        for (nm, m) in matsG, d in (0.45, 0.9), ms in (0.0, 0.065)
            tag = "$nm d=$d ms=$ms"
            se = alpha_modelo(fz, m, d, ms, 0.0; modo = :serie)
            reg!("G2 réplica serie == slab_zs", tag,
                 maxdif(se, alpha_plana(fz, d, 0.0, slab_zs(fz, m, air, H_SAMPLE, 0.0, ms))); tol = 1e-9)
            ex = alpha_modelo(fz, m, d, ms, 0.0; modo = :exacto)
            br = alpha_biot(fz, m, d, ms, 0.0, 1e12)
            bs = alpha_biot(fz, m, d, ms, 0.0, 1e6)
            cap = CavAc.alpha_theta(cache(geom(0.4, d, d, 0.0, 0.0), fz, [0.0]), 0.0,
                                    layers_mat(fz, m, air, H_SAMPLE, 0.0, ms))
            reg!("G2 capa exacta == ABCD exacto", tag, maxdif(cap, ex); tol = 1e-6)
            reg!("G2 tercio: capa exacta vs Biot rigido", tag, bb(cap, br); tol = 0.02, nivel = :blando)
            if nm == "ajuste sigma~1000" && d == 0.9 && ms == 0.065
                println("  Pr real = ", round(air.Pr, digits = 3), "  (la capa y slab_zs usan el mismo Pr, de biot_bulk_waves)")
                for E in (1e8, 1e10, 1e12, 1e14)
                    try
                        @printf("  E=%.0e: capa-Biot %.3f\n", E, bb(cap, alpha_biot(fz, m, d, ms, 0.0, E)))
                    catch e
                        @printf("  E=%.0e: falló (%s)\n", E, first(sprint(showerror, e), 80))
                    end
                end
            end
            t_eb, t_sb, t_se = bb(ex, br), bb(se, br), bb(se, ex)
            p_eb, p_sb, p_se = maxdif(ex, br), maxdif(se, br), maxdif(se, ex)
            mxT["ex_bio"] = max(mxT["ex_bio"], t_eb); mxT["se_bio"] = max(mxT["se_bio"], t_sb); mxT["se_ex"] = max(mxT["se_ex"], t_se)
            mxP["ex_bio"] = max(mxP["ex_bio"], p_eb); mxP["se_bio"] = max(mxP["se_bio"], p_sb); mxP["se_ex"] = max(mxP["se_ex"], p_se)
            reg!("G2 tercio: ABCD exacto vs Biot rigido", tag, t_eb; tol = 0.02, nivel = :blando)
            reg!("G2 tercio: Zs serie vs Biot rigido", tag, t_sb; nivel = :info)
            reg!("G2 tercio: Zs serie vs ABCD exacto", tag, t_se; nivel = :info)
            reg!("G2 punto: ABCD exacto vs Biot rigido", tag, p_eb; nivel = :info)
            reg!("G2 punto: Zs serie vs Biot rigido", tag, p_sb; nivel = :info)
            reg!("G2 punto: Zs serie vs ABCD exacto", tag, p_se; nivel = :info)
            reg!("G2 tercio: Biot rigido vs E=1e6", tag, bb(br, bs); nivel = :info)
            @printf("  %-38s tercio: serie-Biot %.3f  exacto-Biot %.3f  serie-exacto %.3f\n", tag, t_sb, t_eb, t_se)
            for i in eachindex(fz)
                push!(curvas, Any[tag, fz[i], se[i], ex[i], br[i], bs[i]])
            end
        end
        println("\n  DIAGNÓSTICO G2 (máximo sobre los 12 casos)")
        @printf("    a nivel de tercio: ABCD-Biot %.3f | serie-Biot %.3f | serie-ABCD %.3f\n",
                mxT["ex_bio"], mxT["se_bio"], mxT["se_ex"])
        @printf("    punto a punto:     ABCD-Biot %.3f | serie-Biot %.3f | serie-ABCD %.3f\n",
                mxP["ex_bio"], mxP["se_bio"], mxP["se_ex"])
        if mxT["se_bio"] > 0.05
            println("    → Zs serie NO reproduce Biot rígido (", round(mxT["se_bio"], digits = 3), "): ya no se usa; el ajuste, la GUI y el FEM usan la capa exacta.")
            mxT["ex_bio"] >= 0.03 && println("    (ABCD exacto difiere de Biot rígido en ", round(mxT["ex_bio"], digits = 3), ": mira G5 — probablemente es marco libre, no un error)")
        elseif mxT["ex_bio"] >= 0.03
            println("    → el fluido equivalente difiere de Biot rígido: mira G5 (marco libre) y la convención.")
        else
            println("    → coinciden por tercios.")
        end
        try
            mkpath(dir)
            write_csv(joinpath(dir, "autotest_G2_curvas.csv"),
                      ["caso", "f_Hz", "alpha_serie", "alpha_abcd", "alpha_biot_rigido", "alpha_biot_E1e6"], curvas)
            println("  Curvas: ", joinpath(dir, "autotest_G2_curvas.csv"))
        catch e
            @warn "no se pudo escribir autotest_G2_curvas.csv" exception = e
        end
    end

    # G5: la diferencia de 0.07 entre ABCD y Biot "rígido" se debe al marco libre? (rho1 = 1e6 deja el marco quieto)
    grupo!("G5") do
        println("[G5] ¿el 0.07 ABCD/Biot es marco libre? (ρ1 → 1e6)")
        bb(a, b) = maximum(abs.(bandas_fino(fz, a) .- bandas_fino(fz, b)))
        for (nm, m) in matsG, d in (0.45, 0.9), ms in (0.0, 0.065)
            tag = "$nm d=$d ms=$ms"
            try
                ex  = alpha_modelo(fz, m, d, ms, 0.0; modo = :exacto)
                b_n = alpha_biot(fz, m, d, ms, 0.0, 1e12)
                b_p = alpha_biot(fz, m, d, ms, 0.0, 1e12; rho1 = 1e6)
                e_n, e_p = bb(ex, b_n), bb(ex, b_p)
                reg!("G5 tercio: ABCD vs Biot E=1e12 (ρ1 normal)", tag, e_n; nivel = :info)
                reg!("G5 tercio: ABCD vs Biot E=1e12, ρ1=1e6 (marco inmóvil)", tag, e_p; tol = 0.02, nivel = :blando)
                @printf("  %-38s ABCD-Biot: ρ1 normal %.3f | ρ1=1e6 %.3f\n", tag, e_n, e_p)
            catch e
                @warn "grupo G5 falló" caso = tag exception = e
                reg!("G5 (error)", tag, NaN)
            end
        end
    end

    # G3: ángulos y promedio Paris (la ficha usa Biot a 600 mm; el aula usa la capa exacta)
    grupo!("G3") do
        println("[G3] Biot vs ABCD vs modelo del ajuste, según el ángulo y en Paris")
        bb(a, b) = maximum(abs.(bandas_fino(fz2, a) .- bandas_fino(fz2, b)))
        for (nm, m) in matsG[1:2], d in (0.45, 0.9), theta in (0.0, 30.0, 45.0, 60.0, 75.0)
            tag = "$nm d=$d th=$(round(Int, theta))"
            br = alpha_biot(fz2, m, d, 0.065, theta, 1e12)
            ex = alpha_modelo(fz2, m, d, 0.065, theta; modo = :exacto)
            se = alpha_modelo(fz2, m, d, 0.065, theta; modo = :serie)
            cap = CavAc.alpha_theta(cache(geom(0.4, d, d, 0.0, 0.0), fz2, [theta]), theta,
                                    layers_mat(fz2, m, air, H_SAMPLE, 0.0, 0.065))
            reg!("G3 capa exacta == ABCD oblicuo (punto)", tag, maxdif(cap, ex); tol = 1e-6)
            reg!("G3 Biot rigido vs ABCD exacto (tercio)", tag, bb(br, ex); tol = 0.02, nivel = :blando)
            reg!("G3 modelo antiguo (serie) vs ABCD oblicuo (tercio)", tag, bb(se, ex); nivel = :info)
        end
        for (nm, m) in matsG, d in (0.6, 0.9)
            ms = d == 0.6 ? 0.0 : 0.065
            tag = "$nm d=$d (" * (d == 0.6 ? "ficha" : "aula plana") * ")"
            fb = paris_prom(fz2, theta -> alpha_biot(fz2, m, d, ms, theta, 1e12); dth = 6.0)
            fE = paris_prom(fz2, theta -> alpha_biot(fz2, m, d, ms, theta, 1e6); dth = 6.0)
            fe = paris_prom(fz2, theta -> alpha_modelo(fz2, m, d, ms, theta; modo = :exacto); dth = 6.0)
            fs = paris_prom(fz2, theta -> alpha_modelo(fz2, m, d, ms, theta; modo = :serie); dth = 6.0)
            reg!("G3 Paris: Biot rigido vs ABCD (tercio)", tag, bb(fb, fe); tol = 0.02, nivel = :blando)
            reg!("G3 Paris: Biot E=1e6 vs ABCD (tercio)", tag, bb(fE, fe); nivel = :info)
            reg!("G3 Paris: Zs serie vs ABCD (tercio)", tag, bb(fs, fe); nivel = :info)
        end
    end

    # G4: Biot rígido: onda de fluido frente a fluido equivalente (rho, K de la capa)
    grupo!("G4") do
        println("[G4] Biot rígido (E=1e12): onda de fluido vs fluido equivalente (ρ, K de la capa)")
        for (nm, m) in matsG
            bk = biot_bulk_waves(fz2, m.sigma, m.phi, m.tort, m.Lambda, m.Lambdap, m.k0p,
                                 (1 - m.phi) * RHO_S, 1e12, POISSON, ETA_S, air)
            rho_v, Kv = jcal_vec(fz2, m, air)
            k2  = [(2pi * x)^2 * rho_v[i] / Kv[i] for (i, x) in enumerate(fz2)]
            zc2 = rho_v .* Kv
            rk_ = bk.delta_1 .^ 2 ./ k2                  # debe ser 1
            rz_ = (bk.Z1f ./ m.phi) .^ 2 ./ zc2          # debe ser 1
            e_k = maximum(abs.(rk_ .- 1)); e_z = maximum(abs.(rz_ .- 1))
            reg!("G4 delta1^2 vs kc^2 (rigido)", nm, e_k; tol = 1e-4, nivel = :blando)
            reg!("G4 (Z1f/phi)^2 vs Zc^2 (rigido)", nm, e_z; tol = 1e-4, nivel = :blando)
            i1, i2, i3 = (argmin(abs.(fz2 .- f0)) for f0 in (100.0, 500.0, 2000.0))
            @printf("  %-20s max|δ1²/kc²-1| %.2e  max|(Z1f/φ)²/Zc²-1| %.2e | δ1²/kc² a 100/500/2k: %.4f %.4f %.4f\n",
                    nm, e_k, e_z, real(rk_[i1]), real(rk_[i2]), real(rk_[i3]))
        end
    end

    # P: basta F_GRID (3 puntos por tercio, +-1/9 de octava) para el promedio por tercios?
    grupo!("P") do
        println("[P] muestreo en frecuencia: F_GRID vs rejilla fina")
        for d in (0.3, 0.45, 0.9), zn in ("JCAL+pintura", "absorbente", "blanda", "JCAL")
            ag = aula_bands(paris_prom(F_GRID, theta -> alpha_plana(F_GRID, d, theta, zsfam(zn, F_GRID)); dth = 6.0))
            zf = zsfam(zn, fz2)
            af = bandas_fino(fz2, paris_prom(fz2, theta -> alpha_plana(fz2, d, theta, zf); dth = 6.0))
            reg!("P plana: F_GRID vs fina (tercio)", "d=$d zs=$zn", maxdif(ag, af); tol = 0.02, nivel = :blando)
        end
        for dl in (0.0, 0.03), (dA, d2, fv, f2) in ((0.9, 0.45, 0.25, 0.3), (0.9, 0.5, 0.25, 0.15))
            g = geom(0.4, dA, d2, fv, f2)
            ccg = cache(g, F_GRID, thp; delta = dl); ccf = cache(g, fz2, thp; delta = dl)
            ag = aula_bands(CavAc.alpha_paris_f(ccg, layers_mat(F_GRID, mat0, air, H_SAMPLE, 0.0, 0.065); dth = 6.0))
            af = bandas_fino(fz2, CavAc.alpha_paris_f(ccf, layers_mat(fz2, mat0, air, H_SAMPLE, 0.0, 0.065); dth = 6.0))
            reg!("P bóveda: F_GRID vs fina (tercio)", "dA=$dA d2=$d2 fv=$fv f2=$f2 δ=$dl", maxdif(ag, af);
                 tol = 0.02, nivel = :blando)
        end
    end

    # P2: puntos por tercio (bóveda, Paris Gauss 12 paneles)
    grupo!("P2") do
        println("[P2] puntos por tercio (bóveda, Paris Gauss 12 paneles)")
        gridn(n) = sort(vec([fc * 2.0^(((k - 0.5) / n - 0.5) / 3) for fc in THIRDS, k in 1:n]))
        nodes = CavAc.paris_nodes(78.0; npan = 12, order = 4)
        for (dA, d2, fv, f2) in ((0.9, 0.45, 0.25, 0.3), (0.9, 0.5, 0.25, 0.15))
            g = geom(0.4, dA, d2, fv, f2); tag = "dA=$dA d2=$d2 fv=$fv f2=$f2"
            res = Dict{Int, Vector{Float64}}()
            for n in (3, 5, 9, 15)
                fr = gridn(n)
                cc = CavAc.build_cache(g, fr, nodes; rho0 = rho0, c0 = c0, M = CC_FAST.M,
                                       N = CC_FAST.N, nc = CC_FAST.nc, store_Y = false)
                ly = layers_mat(fr, mat0, air, H_SAMPLE, 0.0, 0.065)
                res[n] = bandas_fino(fr, CavAc.alpha_paris_f(cc, ly; rule = :gauss, npan = 12))
            end
            for n in (3, 5, 9)
                reg!("P2 $n pts/tercio vs 15", tag, maxdif(res[n], res[15]); tol = 0.005, nivel = :blando)
            end
        end
    end

    # K: límites y convenciones de slab_zs (antiguo)
    grupo!("K") do
        println("[K] límites y convenciones de slab_zs (legacy)")
        m = mat0
        z = slab_zs([20.0], m, air, H_SAMPLE, 0.0, 0.0)[1]
        reg!("K Re(Zs) -> sigma*h a 20 Hz", "", abs(real(z) / (m.sigma * H_SAMPLE) - 1); tol = 0.05)
        reg!("K Re>0 e Im>0 (masa, exp(+iwt))", "", (real(z) > 0 && imag(z) > 0) ? 0.0 : 1.0; tol = 0)
        z2 = slab_zs([20.0], m, air, 2 * H_SAMPLE, 0.0, 0.0)[1]
        reg!("K Re(Zs) escala con el espesor", "", abs(real(z2) / real(z) / 2 - 1); tol = 0.01)
        fr = [200.0, 1000.0, 4000.0]
        z0 = slab_zs(fr, m, air, H_SAMPLE, 0.0, 0.0)
        dz = slab_zs(fr, m, air, H_SAMPLE, 0.0, 0.065) .- z0
        reg!("K ms suma i*omega*ms", "", maximum(abs.(dz .- im .* 2pi .* fr .* 0.065) ./ abs.(dz)); tol = 1e-12)
        dr = slab_zs(fr, m, air, H_SAMPLE, 100.0, 0.0) .- z0
        reg!("K Rf suma Rf", "", maximum(abs.(dr .- 100.0)); tol = 1e-9)
    end

    # PL: película de la cara del aula, serie (Rf + i w ms) y paralelo (Rf en paralelo con i w ms)
    grupo!("PL") do
        println("[PL] película serie / paralelo: límites, pasividad y coherencia entre modelos")
        fz = collect(50.0:50.0:6000.0); omega_z = 2pi .* fz
        zser = S.film_impedance.(500.0, 0.1, omega_z; film = :serie)
        reg!("PL serie == Rf + iωms", "", maximum(abs.(zser .- (500.0 .+ im .* omega_z .* 0.1))); tol = 1e-9)
        reg!("PL paralelo Rf=0 → sin película", "",
             maximum(abs.(S.film_impedance.(0.0, 0.1, omega_z; film = :paralelo))); tol = 0)
        reg!("PL paralelo ms=0 → sin película", "",
             maximum(abs.(S.film_impedance.(500.0, 0.0, omega_z; film = :paralelo))); tol = 0)
        # graves: w ms << Rf -> i w ms; agudos: w ms >> Rf -> Rf
        zlo = S.film_impedance(1e7, 0.1, 2pi * 50.0; film = :paralelo)
        reg!("PL paralelo graves → iωms", "", abs(zlo / (im * 2pi * 50.0 * 0.1) - 1); tol = 1e-4)
        zhi = S.film_impedance(100.0, 10.0, 2pi * 6000.0; film = :paralelo)
        reg!("PL paralelo agudos → Rf", "", abs(zhi / 100.0 - 1); tol = 1e-3)
        # pasividad: Re(Zf) >= 0 e Im(Zf) >= 0 (masa) para cualquier Rf, ms >= 0
        rg = Xoshiro(7); peor = 0.0
        for _ in 1:200
            R = 10.0^(1 + 3.5rand(rg)); ms = 0.4rand(rg)
            z = S.film_impedance.(R, ms, omega_z; film = :paralelo)
            peor = max(peor, -minimum(real.(z)), -minimum(imag.(z)))
        end
        reg!("PL paralelo pasiva (Re, Im ≥ 0)", "200 aleatorios", peor; tol = 1e-9)
        # modelo de columnas: con ms enorme la película paralela se reduce a una resistencia pura
        bk = biot_bulk_waves(fz, mat0.sigma, mat0.phi, mat0.tort, mat0.Lambda, mat0.Lambdap, mat0.k0p,
                             (1 - mat0.phi) * RHO_S, 1e7, POISSON, ETA_S, air)
        pb = biot_porosity(mat0.phi, nothing)
        a_par = real.(alpha_at_angle(45.0, bk, pb, H_SAMPLE, air; d_air = 0.6, Rf = 800.0, ms = 1e9,
                                     react = :cavity_local, film = :paralelo))
        a_res = real.(alpha_at_angle(45.0, bk, pb, H_SAMPLE, air; d_air = 0.6, Rf = 800.0, ms = 0.0,
                                     react = :cavity_local, film = :serie))
        reg!("PL columnas: paralelo con ms→∞ == serie solo Rf", "", maxdif(a_par, a_res); tol = 1e-6)
        # capa exacta: slab_layers lleva la Zf de film_impedance
        ly = S.slab_layers(bk, H_SAMPLE, 3000.0, 0.15; film = :paralelo)
        reg!("PL slab_layers usa film_impedance", "",
             maximum(abs(ly[n].Zf - S.film_impedance(3000.0, 0.15, omega_z[n]; film = :paralelo)) for n in eachindex(ly));
             tol = 1e-12)
        # efecto buscado: en agudos la película en paralelo no cae como la de serie (meseta)
        ser = real.(alpha_at_angle(45.0, bk, pb, H_SAMPLE, air; d_air = 0.6, Rf = 0.0, ms = 0.2,
                                   react = :cavity_local, film = :serie))
        par = real.(alpha_at_angle(45.0, bk, pb, H_SAMPLE, air; d_air = 0.6, Rf = 4000.0, ms = 0.2,
                                   react = :cavity_local, film = :paralelo))
        i4k = findfirst(>=(4000.0), fz)
        reg!("PL α(4 kHz) serie 200 g", "", ser[i4k]; nivel = :info)
        reg!("PL α(4 kHz) paralelo 200 g / 4000 Rayl", "", par[i4k]; nivel = :info)
        reg!("PL paralelo conserva agudos frente a serie", "", par[i4k] > ser[i4k] ? 0.0 : 1.0; tol = 0)
    end

    # CJ: cara de fábrica de la ficha (Rf_fab, ms_fab) y aula = fábrica + repintura
    grupo!("CJ") do
        println("[CJ] cara de fábrica de la ficha y película del aula sumada a ella")
        st = (COUPLED[], FILM_MODE[], PROFILE[], copy(ROOMS))
        try
            COUPLED[] = false; FILM_MODE[] = :paralelo; PROFILE[] = :curve
            empty!(ROOMS); push!(ROOMS, (:small, 53.0))
            airs = (aula = air, ficha = air_properties(AIR_FICHA_T, AIR_FICHA_P))
            mat = Dict{Int, Float64}(1 => 12000.0, IPHI => 0.92, IALPHA => 1.4, ICL => 1.0,
                                     IRL => 3.0, 6 => 2.0, IE => 1e7, IDA => 0.76, ID2 => 0.497,
                                     IFV => 0.35, IF2 => 0.3)
            # 1) sin cara de fábrica la ficha es la de siempre (alpha_diffuse sin película)
            p0 = make_p(Float64[], Int[], mat)
            pr0, d0 = predict(p0, airs, [:ficha], OPTS0)
            bk, pb, _ = material_bulk(p0, airs, OPTS0; need_a = false, need_f = true)
            ref = octave_means(real.(alpha_diffuse(bk.ficha, pb, OPTS0.h, airs.ficha; theta_max_deg = 78,
                                                   dtheta_deg = 2.0, d_air = OPTS0.d_ficha,
                                                   Rf = 0.0, ms = 0.0, react = :extended)))
            reg!("CJ ficha sin cara == modelo antiguo", "", maxdif(pr0[:ficha], ref); tol = 1e-12)
            # 2) la cara de fábrica cambia la ficha y no toca el aula si aula_sobre_ficha = false
            p1 = make_p(Float64[], Int[], merge(mat, Dict(IRFF => 1500.0, IMSF => 0.12)))
            pr1, _ = predict(p1, airs, [:ficha, :aula], OPTS0)
            pr0b, _ = predict(p0, airs, [:ficha, :aula], OPTS0)
            reg!("CJ la cara de fábrica cambia la ficha", "", maxdif(pr1[:ficha], pr0b[:ficha]) > 1e-3 ? 0.0 : 1.0; tol = 0)
            reg!("CJ sin sobre_ficha el aula ignora la cara", "", maxdif(pr1[:aula], pr0b[:aula]); tol = 1e-12)
            # 3) aula sobre ficha: (fábrica + incremento) igual que poner la suma directamente en el aula
            opsf = merge(OPTS0, (aula_sobre_ficha = true,))
            pa = make_p(Float64[], Int[], merge(mat, Dict(IRFF => 1500.0, IMSF => 0.12, IRF => 5000.0, IMS => 0.10)))
            pb2 = make_p(Float64[], Int[], merge(mat, Dict(IRF => 6500.0, IMS => 0.22)))
            pra, _ = predict(pa, airs, [:aula], opsf)
            prb, _ = predict(pb2, airs, [:aula], OPTS0)
            reg!("CJ aula = fábrica + repintura", "", maxdif(pra[:aula_f], prb[:aula_f]); tol = 1e-12)
            Rfa, msa = film_aula(pa, opsf)
            reg!("CJ film_aula suma", "", abs(Rfa - 6500.0) + abs(msa - 0.22); tol = 1e-9)
        finally
            COUPLED[], FILM_MODE[], PROFILE[] = st[1], st[2], st[3]
            empty!(ROOMS); append!(ROOMS, st[4])
        end
    end

    # CA: cara por áreas (placa fisurada: rendijas de Stinson + piel estanca)
    grupo!("CA") do
        println("[CA] cara por áreas: límites de la rendija, equivalencia con Rf‖iωms y uso en predict")
        rho_0, eta = air.rho0, air.eta
        # 1) rendija sola (tau = 1, sin corrección de extremos) en graves: 12 eta t/b^2 + i w 6/5 rho0 t
        c1 = S.cara_areas(1.0, 20e-6, 2e-3, 0.1, air)
        e1 = maximum(begin
                         om = 2pi * f
                         z = S.rendija_impedance(c1, om); zr = 12eta * 2e-3 / 20e-6^2 + 1im * om * 1.2rho_0 * 2e-3
                         abs(z - zr) / abs(zr)
                     end for f in (50.0, 125.0, 250.0))
        reg!("CA rendija → límite viscoso en graves", "", e1; tol = 2e-3)
        # 2) la serie de 1 - tanh(s)/s empalma con la fórmula directa en |s| = 0.1
        e2 = maximum(abs(S._uno_menos_tanh(s * 0.0999999) - (1 - tanh(s * 0.1000001) / (s * 0.1000001))) /
                     abs(S._uno_menos_tanh(s * 0.0999999)) for s in (cis(pi / 4), 1.0 + 0im, cis(pi / 3)))
        reg!("CA serie de Stinson continua en |s| = 0.1", "", e2; tol = 1e-5)
        # 3) equivalencia exacta en graves con (R + i w m_o) en paralelo con i w m/(1 - tau)
        tau, b, t, m = 0.2, 30e-6, 2e-3, 0.15
        c3 = S.cara_areas(tau, b, t, m, air)
        delt  = (2b / pi) * log(1 / sin(pi * tau / 2))
        R, mo = 12eta * t / (b^2 * tau), (1.2rho_0 * t + rho_0 * delt) / tau
        e3 = maximum(begin
                         om = 2pi * f
                         zo = R + 1im * om * mo; zp = 1im * om * m / (1 - tau)
                         abs(S.cara_impedance(c3, om) - zo * zp / (zo + zp)) / abs(zo * zp / (zo + zp))
                     end for f in (63.0, 125.0, 250.0, 500.0))
        reg!("CA cara = (R + iωm_o) ‖ iωm/(1−τ) en graves", "", e3; tol = 1e-2)
        eq = S.cara_equivalente(c3)
        e3b = abs(S.cara_impedance(c3, 2pi * 125) - S.film_impedance(eq.Rf, eq.ms, 2pi * 125; film = :paralelo)) /
              abs(S.film_impedance(eq.Rf, eq.ms, 2pi * 125; film = :paralelo))
        reg!("CA equivale a Rf‖iωms a 125 Hz", "", e3b; tol = 0.02)
        # 4) límites: sin piel no hay cara; sin rendijas es una membrana estanca
        reg!("CA m = 0 → Zf = 0", "", abs(S.cara_impedance(S.cara_areas(0.2, b, t, 0.0, air), 2pi * 1000)); tol = 0)
        reg!("CA τ = 0 → iω·m", "", abs(S.cara_impedance(S.cara_areas(0.0, b, t, m, air), 2pi * 1000) - 1im * 2pi * 1000 * m); tol = 1e-9)
        # 5) pasividad con caras aleatorias
        rg = Xoshiro(5); mre = Inf
        for _ in 1:200
            c = S.cara_areas(0.02 + 0.58rand(rg), 10.0^(-5.3 + 2.3rand(rg)), 5e-4 + 4.5e-3rand(rg), 0.02 + 0.78rand(rg), air)
            for f in (50.0, 200.0, 1000.0, 4000.0, 8000.0)
                mre = min(mre, real(S.cara_impedance(c, 2pi * f)))
            end
        end
        reg!("CA pasiva (Re Zf ≥ 0)", "", mre >= 0 ? 0.0 : -mre; tol = 0)
        # 6) repintar cerrando rendijas sube |Zf| en agudos
        pz = make_p(Float64[], Int[], Dict(ITAUF => tau, IBF => b, ITF => t, IMF => m))
        pk = make_p(Float64[], Int[], Dict(ITAUF => tau, IBF => b, ITF => t, IMF => m, IKTAU => 0.3, IDM => 0.1))
        z0 = abs(S.cara_impedance(cara_aula(pz, air), 2pi * 2000)); z1 = abs(S.cara_impedance(cara_aula(pk, air), 2pi * 2000))
        reg!("CA repintar sube |Zf| a 2 kHz", "", z1 > z0 ? 0.0 : 1.0; tol = 0)
        cf, ca = cara_ficha(pz, air), cara_aula(pz, air)
        reg!("CA sin repintura aula = fábrica", "", abs(cf.tau - ca.tau) + abs(cf.b - ca.b) + abs(cf.t - ca.t) + abs(cf.m - ca.m); tol = 1e-15)
        # 7) en predict: con cara = :areas la ficha cambia y Rf, ms del aula no intervienen
        st = (COUPLED[], FILM_MODE[], PROFILE[], copy(ROOMS))
        try
            COUPLED[] = false; FILM_MODE[] = :paralelo; PROFILE[] = :curve
            empty!(ROOMS); push!(ROOMS, (:small, 53.0))
            airs = (aula = air, ficha = air_properties(AIR_FICHA_T, AIR_FICHA_P))
            mat = Dict{Int, Float64}(1 => 12000.0, IPHI => 0.92, IALPHA => 1.4, ICL => 1.0,
                                     IRL => 3.0, 6 => 2.0, IE => 1e7, IDA => 0.76, ID2 => 0.497,
                                     IFV => 0.35, IF2 => 0.3, ITAUF => tau, IBF => b, ITF => t, IMF => m)
            opa = merge(OPTS0, (cara = :areas,))
            pA = make_p(Float64[], Int[], mat)
            pB = make_p(Float64[], Int[], merge(mat, Dict(IRF => 9000.0, IMS => 0.3, IRFF => 3000.0, IMSF => 0.2)))
            prA, _ = predict(pA, airs, [:ficha, :aula], opa)
            prB, _ = predict(pB, airs, [:ficha, :aula], opa)
            pr0, _ = predict(pA, airs, [:ficha, :aula], OPTS0)
            reg!("CA predict: Rf/ms ignorados con cara por áreas", "",
                 maxdif(prA[:aula_f], prB[:aula_f]) + maxdif(prA[:ficha], prB[:ficha]); tol = 1e-12)
            reg!("CA predict: la cara cambia la ficha", "", maxdif(prA[:ficha], pr0[:ficha]) > 1e-3 ? 0.0 : 1.0; tol = 0)
        finally
            COUPLED[], FILM_MODE[], PROFILE[] = st[1], st[2], st[3]
            empty!(ROOMS); append!(ROOMS, st[4])
        end
    end

    # Z: pasividad y convergencia angular de Biot en el rango del ajuste
    grupo!("Z") do
        println("[Z] pasividad y convergencia angular con 40 materiales aleatorios (Biot, ficha)")
        rg = Xoshiro(11)
        fz3 = collect(50.0:50.0:5000.0)

        function mat_aleatorio()
            sg = 10.0^(3.0 + rand(rg) * 1.5)                                  # 1000 a 31623
            ph = 0.90 + 0.08 * rand(rg)                                       # 0.90 a 0.98
            to = 1.1 + 0.8 * rand(rg)                                         # 1.1 a 1.9
            cL = 10.0^(log10(0.05) + rand(rg) * (log10(6.0) - log10(0.05)))
            rL = 2.0 + 3.0 * rand(rg)
            rK = 10.0^(-0.5 + rand(rg) * 0.5)
            Lam = cL * sqrt(8 * air.eta * to / (sg * ph))
            return (sigma = sg, phi = ph, tort = to, Lambda = Lam, Lambdap = rL * Lam, k0p = rK * air.eta / sg)
        end

        peor = 0.0
        for _ in 1:200
            zs = slab_zs(fz3, mat_aleatorio(), air, H_SAMPLE, 0.0, 0.065)
            peor = max(peor, maximum(-real.(zs) ./ abs.(zs)))
        end
        reg!("Z slab_zs: Re(Zs) >= 0", "200 materiales", peor; tol = 1e-9)

        pasos = (6.0, 3.0, 2.0, 1.0)
        dtheta_ref = 0.5
        err_ang = Dict(p => 0.0 for p in pasos)
        exc = 0.0; nexc = 0; nbad = 0; nok = 0

        for k in 1:40
            m = mat_aleatorio()
            E = exp(log(1e6) + rand(rg) * (log(1e9) - log(1e6)))
            try
                bk = biot_bulk_waves(F_GRID, m.sigma, m.phi, m.tort, m.Lambda, m.Lambdap, m.k0p,
                                     (1 - m.phi) * RHO_S, E, POISSON, ETA_S, air)
                pb = biot_porosity(m.phi, nothing)
                ad_ref = real.(alpha_diffuse(bk, pb, H_SAMPLE, air; theta_max_deg = 78.0,
                                             dtheta_deg = dtheta_ref, d_air = 0.6, react = :extended))
                an = real.(alpha_at_angle(0.0, bk, pb, H_SAMPLE, air; d_air = 0.5, react = :extended))

                if any(!isfinite, ad_ref) || any(!isfinite, an)
                    nbad += 1
                    if nbad == 1       # diagnóstico del primer material con alpha no finito
                        println("\n[Z-DIAG] material $k: σ=$(round(m.sigma)) φ=$(round(m.phi, digits = 3)) ",
                                "α∞=$(round(m.tort, digits = 2)) E=$(round(E / 1e6, digits = 1)) MPa")
                        for nmcampo in (:delta_1, :delta_2, :mu_1, :mu_2, :Z1f, :Z2f, :Z1s, :Z2s, :rho_eq, :K_e)
                            v = getproperty(bk, nmcampo)
                            println("  ", rpad(nmcampo, 8), ": no finitos = ", count(!isfinite, v))
                        end
                        println("  α(θ) con no finitos: ",
                                join([th for th in 0.0:5.0:85.0 if any(!isfinite,
                                      real.(alpha_at_angle(th, bk, pb, H_SAMPLE, air; d_air = 0.6, react = :extended)))], ", "), " °")
                    end
                else
                    exc = max(exc, maximum(ad_ref) - 1.0, -minimum(ad_ref), maximum(an) - 1.0, -minimum(an))
                end

                for p in pasos
                    ad = real.(alpha_diffuse(bk, pb, H_SAMPLE, air; theta_max_deg = 78.0,
                                             dtheta_deg = p, d_air = 0.6, react = :extended))
                    valid = isfinite.(ad) .& isfinite.(ad_ref)
                    any(valid) && (err_ang[p] = max(err_ang[p], maximum(abs.(ad[valid] .- ad_ref[valid]))))
                end
                nok += 1
            catch e
                nexc += 1
                nexc == 1 && println("\n[Z] Primera excepción Biot, material $k:\n", sprint(showerror, e),
                                     "\n", sprint(show, catch_backtrace()), "\n")
                @warn "Z: material Biot falló" caso = "material $k" exception = (e, catch_backtrace())
            end
        end

        exc_total = (nexc == 0 && nbad == 0) ? exc : Inf
        reg!("Z Biot: 0<=alpha<=1 (ficha, aleatorio)",
             "$(nok)/40 materiales calculados, $(nbad) con alpha no finito", exc_total; tol = 1e-9)
        reg!("Z Biot: alpha no finito", "40 materiales", Float64(nbad); tol = 0)
        reg!("Z Biot: excepciones", "40 materiales", Float64(nexc); tol = 0)
        for p in pasos
            reg!("Z Biot: alpha_diffuse dtheta=$(p) vs $(dtheta_ref) (ficha, aleatorio)",
                 "$(nok)/40 materiales calculados", err_ang[p]; tol = 0.01, nivel = :blando)
        end
        println("  Z Biot: materiales calculados = ", nok, "/40, excepciones = ", nexc, ", alpha no finito = ", nbad)
        for p in pasos
            @printf("  Z Biot: error angular máximo dtheta=%4.1f° vs %.1f°: %.4f\n", p, dtheta_ref, err_ang[p])
        end
    end

    # V: tests unitarios de las funciones de penalización y de bandas
    grupo!("V") do
        println("[V] penalizaciones y bandas")
        lo0, hi0 = PK_WINDOW[1], PK_WINDOW[2]
        try
            set_pk_window!(500.0, 630.0)
            a3 = fill(0.30, length(THIRDS))
            a3[findfirst(==(500), THIRDS)] = 0.50
            reg!("V pico dentro de ventana: exceso 0", "", peak_excess(a3); tol = 1e-12)
            a3[findfirst(==(250), THIRDS)] = 0.60
            reg!("V pico fuera de ventana: exceso 0.10", "", abs(peak_excess(a3) - 0.10); tol = 1e-12)
            v3 = fill(0.40, length(THIRDS)); v3[IVAL] = 0.30
            reg!("V valle profundo: exceso 0", "", valley_excess(v3); tol = 1e-12)
            reg!("V valle: profundidad 0.10", "", abs(valley_depth(v3) - 0.10); tol = 1e-12)
            reg!("V sin valle: exceso = margen", "", abs(valley_excess(fill(0.4, length(THIRDS))) - VAL_MARG); tol = 1e-12)
        finally
            set_pk_window!(lo0, hi0)
        end
        reg!("V octave_means de constante", "", maximum(abs.(octave_means(fill(0.37, length(F_GRID))) .- 0.37)); tol = 1e-12)
        reg!("V third_means de constante", "", maximum(abs.(third_means(fill(0.37, length(F_GRID))) .- 0.37)); tol = 1e-12)
        esp = [fc * (1 + 2.0^(1/9) + 2.0^(-1/9)) / 3 for fc in THIRDS]
        reg!("V third_means usa las frecuencias correctas", "", maximum(abs.(third_means(F_GRID) .- esp) ./ esp); tol = 1e-12)
    end

    # I: estructura de las rejillas de bandas
    grupo!("I") do
        println("[I] rejillas de bandas")
        reg!("I tercios con != 3 puntos", "", Float64(count(ix -> length(ix) != 3, THIRD_IDX)); tol = 0)
        reg!("I octavas con != 9 puntos", "", Float64(count(ix -> length(ix) != 9, OCT_IDX)); tol = 0, nivel = :blando)
        todos = vcat(THIRD_IDX...)
        reg!("I puntos de F_GRID en dos tercios", "", Float64(length(todos) - length(unique(todos))); tol = 0)
        reg!("I puntos de F_GRID sin tercio", "", Float64(length(F_GRID) - length(unique(todos))); tol = 0)
    end

    # Q: make_p respeta rangos
    grupo!("Q") do
        println("[Q] make_p: rangos y punto medio")
        b0 = copy(BOUNDS)
        lim = Dict{Int, Tuple{Float64, Float64}}(1 => (1e3, 2e4), IPHI => (0.88, 0.97), IALPHA => (1.0, 3.0),
                  ICL => (0.05, 6.0), IRL => (1.0, 10.0), 6 => (0.1, 10.0), IE => (1e6, 1e9))
        try
            empty!(BOUNDS); merge!(BOUNDS, lim)
            for (i, (lo, hi)) in lim
                lg = PSPACE[i][4]; nm = string(PSPACE[i][1])
                vals = [make_p([u], [i], Dict{Int, Float64}())[i] for u in (-50.0, -3.0, 0.0, 3.0, 50.0)]
                reg!("Q make_p dentro de [lo,hi]", nm, maximum(max(lo - v, v - hi, 0.0) / hi for v in vals); tol = 1e-9)
                mid = lg ? sqrt(lo * hi) : (lo + hi) / 2
                reg!("Q make_p(u=0) = punto medio", nm, abs(vals[3] / mid - 1); tol = 1e-9)
                reg!("Q make_p monótona en u", nm, issorted(vals) ? 0.0 : 1.0; tol = 0)
            end
        finally
            empty!(BOUNDS); merge!(BOUNDS, b0)
        end
    end

    # C2: matrices de acoplo entre rebanadas
    grupo!("C2") do
        println("[C2] acoplo")
        N = 12
        Id = [i == j ? 1.0 : 0.0 for i in 1:N, j in 1:N]
        for w in (0.2, 0.5, 0.8)
            reg!("C2 anchos iguales = identidad", "w=$w", maximum(abs.(CavAc.coupling(w, w, N) .- Id)); tol = 1e-10)
        end
        for (wn, ww) in ((0.3, 0.5), (0.45, 0.5), (0.2, 0.8)), N2 in (12, 24)
            C = CavAc.coupling(wn, ww, N2)
            reg!("C2 Bessel: sum_m C[m,n]^2 <= 1", "wn=$wn ww=$ww N=$N2",
                 max(0.0, maximum(sum(abs2, C; dims = 1)) - 1); tol = 1e-9)
        end
        for (dA, d2, fv, f2) in ((0.9, 0.45, 0.25, 0.3), (0.8, 0.5, 0.25, 0.45))
            L, dtop, w, h = CavAc.build_slices(geom(0.4, dA, d2, fv, f2); nc = 24)
            tag = "dA=$dA d2=$d2 fv=$fv f2=$f2"
            reg!("C2 suma de alturas = dA-d2", tag, abs(sum(h) - (dA - d2)); tol = 1e-12)
            reg!("C2 anchos > 0 y decrecientes", tag, (all(>(0), w) && issorted(w; rev = true)) ? 0.0 : 1.0; tol = 0)
        end
    end

    # DL: pérdidas de la cavidad acoplada (dloss)
    grupo!("DL") do
        println("[DL] pérdidas del plenum (δ): consistencia, pasividad, efecto físico")
        for (dA, d2, fv, f2) in ((0.9, 0.45, 0.25, 0.3), (0.8, 0.5, 0.10, 0.45))
            g   = geom(0.4, dA, d2, fv, f2)
            tag = "dA=$dA d2=$d2 fv=$fv f2=$f2"
            zs  = layers_mat(F_GRID, mat0, air, H_SAMPLE, 0.0, 0.065)
            a0  = CavAc.alpha_paris_f(cache(g, F_GRID, thp), zs; dth = 6.0)

            reg!("DL delta=0 explícito == sin delta", tag,
                 maxdif(a0, CavAc.alpha_paris_f(cache(g, F_GRID, thp; delta = 0.0), zs; dth = 6.0)); tol = 1e-12)
            reg!("DL continuidad: delta=1e-6 ~ delta=0", tag,
                 maxdif(a0, CavAc.alpha_paris_f(cache(g, F_GRID, thp; delta = 1e-6), zs; dth = 6.0)); tol = 1e-3)

            i2 = argmin(abs.(F_GRID .- 200.0))
            for dl in DELTAS
                cc = cache(g, F_GRID, thp; delta = dl)
                a1 = CavAc.alpha_paris_f(cc, zs; dth = 6.0)
                reg!("DL pasividad Paris, losa JCAL", "$tag δ=$dl", max(0.0, maximum(a1) - 1, -minimum(a1)); tol = 1e-8)
                # un plenum con pérdidas, bajo una losa rígida, sigue sin absorber
                zr = zsfam("muy rigida", F_GRID)
                reg!("DL losa rigida: alpha->0 con δ", "$tag δ=$dl",
                     maximum(maximum(abs.(CavAc.alpha_theta(cc, theta, zr))) for theta in (0.0, 30.0, 60.0)); tol = 1e-5)
                # con losa transparente (Zs = 0) y dloss > 0 sí puede absorber, pero nunca más de 1
                zn = zsfam("nula", F_GRID)
                an = [CavAc.alpha_theta(cc, theta, zn) for theta in (0.0, 30.0, 60.0)]
                reg!("DL Zs=0: 0<=alpha<=1 con δ", "$tag δ=$dl", maximum(max(maximum(a) - 1, -minimum(a)) for a in an); tol = 1e-8)
                # a baja frecuencia las pérdidas deben rellenar el hueco: alfa(200 Hz) no baja
                reg!("DL alpha(200Hz) no baja con δ", "$tag δ=$dl", max(0.0, a0[i2] - a1[i2]); tol = 1e-6, nivel = :blando)
                reg!("DL diferencia máxima vs δ=0", "$tag δ=$dl", maxdif(a0, a1); nivel = :info)
                reg!("DL α(200 Hz) δ - α(200 Hz) δ=0", "$tag δ=$dl", a1[i2] - a0[i2]; nivel = :info)
            end
        end
    end

    # T: repetibilidad con hilos (también con dloss)
    grupo!("T") do
        println("[T] repetibilidad (hilos = ", Threads.nthreads(), ")")
        g = geom(0.4, 0.9, 0.45, 0.25, 0.3)
        zs = zsfam("JCAL+pintura", F_GRID)
        for dl in (0.0, 0.03)
            a1 = CavAc.alpha_paris_f(cache(g, F_GRID, thp; delta = dl), zs; dth = 6.0)
            a2 = CavAc.alpha_paris_f(cache(g, F_GRID, thp; delta = dl), zs; dth = 6.0)
            reg!("T dos cachés iguales", "hilos=$(Threads.nthreads()) δ=$dl", maxdif(a1, a2); tol = 1e-12)
        end
    end

    # S: constantes y datos de entrada (residuo)
    grupo!("S") do
        println("[S] constantes y datos de entrada")
        af = air_properties(AIR_FICHA_T, AIR_FICHA_P)
        reg!("S c0 aula vs 331.3*sqrt(T/273.15)", "", abs(air.c0 / (331.3 * sqrt((AIR_AULA_T + 273.15) / 273.15)) - 1); tol = 0.005)
        reg!("S c0 ficha vs 331.3*sqrt(T/273.15)", "", abs(af.c0 / (331.3 * sqrt((AIR_FICHA_T + 273.15) / 273.15)) - 1); tol = 0.005)
        reg!("S rho0 aula en (1.0,1.2)", "", (1.0 < air.rho0 < 1.2) ? 0.0 : 1.0; tol = 0)
        reg!("S eta aula en (1.7e-5,1.95e-5)", "", (1.7e-5 < air.eta < 1.95e-5) ? 0.0 : 1.0; tol = 0)
        reg!("S gamma en (1.39,1.41)", "", (1.39 < air.gamma < 1.41) ? 0.0 : 1.0; tol = 0)
        reg!("S Pr en (0.69,0.73)", "", (0.69 < air.Pr < 0.73) ? 0.0 : 1.0; tol = 0)
        res, tl = RESIDUO[], TOL_AULA[]
        reg!("S residuo: valores no finitos", "RES_DEF_OK=$(RES_DEF_OK)", Float64(count(!isfinite, res) + count(!isfinite, tl)); tol = 0)
        if all(isfinite, res)
            reg!("S residuo en [0,1]", "", max(0.0, maximum(res) - 1, -minimum(res)); tol = 0)
            reg!("S tolerancia > 0", "", Float64(count(<=(0), tl)); tol = 0)
        end
        println("  residuo (100…5k): ", join([@sprintf("%.2f", x) for x in res], " "))
        println("  tolerancia      : ", join([@sprintf("%.2f", x) for x in tl], " "))
        println("  pesos del aula  : ", W_AULA)
        println("  LP_CELDA = ", LP_CELDA, "   CC_FAST = ", CC_FAST, "   CC_FULL = ", CC_FULL)
        println("  cuadratura = ", FIT_RULE, "   QUAD_FAST = ", QUAD_FAST)
        reg!("S LP_CELDA [m]", "", LP_CELDA; nivel = :info)
    end

    # W: conexión predict() -> solver (nodos de la caché = nodos de la cuadratura, capa de S.slab_layers); el IDL de c.fixed debe llegar a la caché
    grupo!("W") do
        println("[W] cableado del ajuste (con δ y con las dos películas)")
        st = (COUPLED[], CCACHE[], OBJ[], copy(ROOMS), PROFILE[], CURVE_P[], QUAD[], FILM_MODE[])
        try
            for film in S.FILM_MODES, obj in (:paris, :ponderada)
                FILM_MODE[] = film
                prev = nothing
                for dl in (0.0, 0.03)
                    # en paralelo hace falta Rf > 0 (con Rf = 0 la película desaparece)
                    c = acop_cfg("autotest W"; geom = (0.9, 0.45, 0.25, 0.3),
                                 fx = Dict{Int, Float64}(IMS => 0.065, IDL => dl,
                                                         IRF => film == :paralelo ? 3000.0 : 0.0),
                                 free = Int[], obj = obj, film = film)
                    empty!(ROOMS); push!(ROOMS, (:small, 53.0))
                    COUPLED[] = true; OBJ[] = obj; PROFILE[] = :curve; CURVE_P[] = 2.0; QUAD[] = QUAD_FAST
                    CCACHE[] = build_ccache(c; res = CC_FAST, quad = QUAD_FAST)
                    fx = merge(c.fixed, Dict{Int, Float64}(1 => 12000.0, IPHI => 0.92, IALPHA => 1.4,
                                                           ICL => 1.0, IRL => 3.0, 6 => 2.0, IE => 1e7))
                    p = make_p(Float64[], Int[], fx)
                    airs = (aula = air, ficha = air_properties(AIR_FICHA_T, AIR_FICHA_P))
                    pr, d = predict(p, airs, [:aula], OPTS0)
                    bulks, _, _ = material_bulk(p, airs, OPTS0; need_a = true, need_f = false)
                    zs = S.slab_layers(bulks.aula, OPTS0.h, p[IRF], p[IMS]; film = FILM_MODE[])
                    cc = CCACHE[]
                    directo = obj == :paris ? qparis(cc, zs) :
                              qweighted(cc, zs, p[10], ROOMS[1][2], p[8], p[9])
                    tag = "película=$film obj=$obj δ=$dl"
                    reg!("W predict == solver directo", tag, maxdif(pr[:aula_f], directo); tol = 1e-12)
                    reg!("W aula == aula_bands(aula_f)", tag, maxdif(pr[:aula], aula_bands(pr[:aula_f])); tol = 1e-12)
                    reg!("W 0<=alpha<=1", tag, max(0.0, maximum(pr[:aula_f]) - 1, -minimum(pr[:aula_f])); tol = 1e-8)
                    prev === nothing || reg!("W δ llega a la caché (predict cambia con δ)", tag,
                                             maxdif(prev, pr[:aula_f]) > 1e-6 ? 0.0 : 1.0; tol = 0)
                    prev = copy(pr[:aula_f])
                end
            end
        finally
            COUPLED[], CCACHE[], OBJ[] = st[1], st[2], st[3]
            empty!(ROOMS); append!(ROOMS, st[4])
            PROFILE[], CURVE_P[], QUAD[] = st[5], st[6], st[7]
            FILM_MODE[] = st[8]
        end
    end

    # R: el hueco de 200 Hz, es de la cavidad o del material? (capa exacta, sin y con dloss)
    grupo!("R") do
        println("[R] hueco de 125–400 Hz: efecto de dA, del material (σ) y de δ")
        mR = [("sigma~1000 (ajuste)", matsG[2][2]), ("sigma=12000", mat0), ("sigma=40000", matsG[3][2])]
        ii = findall(fc -> 125 <= fc <= 400, THIRDS)
        for dl in (0.0, 0.03), dA in (0.9, 0.8)
            cc = cache(geom(0.4, dA, 0.45, 0.25, 0.3), F_GRID, thp; delta = dl)
            for (nm, m) in mR
                zs = layers_mat(F_GRID, m, air, H_SAMPLE, 0.0, 0.065)
                a3 = aula_bands(CavAc.alpha_paris_f(cc, zs; dth = 6.0))
                k = ii[argmin(a3[ii])]
                tag = "dA=$dA δ=$dl $nm"
                @printf("  %-40s mínimo en %d Hz (α = %.2f)  | media onda de dA: %.0f Hz | α(160,200,250) = %.2f %.2f %.2f\n",
                        tag, THIRDS[k], a3[k], c0 / (2 * dA),
                        a3[findfirst(==(160), THIRDS)], a3[findfirst(==(200), THIRDS)], a3[findfirst(==(250), THIRDS)])
                reg!("R frecuencia del mínimo 125-400 Hz", tag, Float64(THIRDS[k]); nivel = :info)
                reg!("R alpha en el mínimo", tag, a3[k]; nivel = :info)
            end
        end
    end

    # L: capa exacta (aire sobre cavidad = cavidad más profunda), coste y pasividad
    grupo!("L") do
        println("[L] capa exacta: aire sobre cavidad == cavidad más profunda; coste; pasividad")
        for d in (0.3, 0.45), h in (0.015, 0.1), Lp in (0.4,)
            cc  = cache(geom(Lp, d, d, 0.0, 0.0), f, ths)
            zs  = zsfam("absorbente", f)
            lay = [CavAc.Layer(complex(rho0), complex(rho0 * c0^2), h, zs[i]) for i in eachindex(f)]
            err = maximum(maxdif(CavAc.alpha_theta(cc, theta, lay), alpha_plana(f, d + h, theta, zs)) for theta in ths)
            reg!("L capa de aire == plana d+h", "d=$d h=$h", err; tol = 1e-7)
        end

        gT  = geom(0.4, 0.9, 0.45, 0.25, 0.3)
        ccT = cache(gT, F_GRID, thp)
        zsT = zsfam("JCAL+pintura", F_GRID)
        lyT = layers_mat(F_GRID, mat0, air, H_SAMPLE, 0.0, 0.065)
        CavAc.alpha_paris_f(ccT, zsT; dth = 6.0); CavAc.alpha_paris_f(ccT, lyT; dth = 6.0)   # calentamiento
        t1 = @elapsed CavAc.alpha_paris_f(ccT, zsT; dth = 6.0)
        t2 = @elapsed CavAc.alpha_paris_f(ccT, lyT; dth = 6.0)
        @printf("  coste Paris dth=6: Zs serie %.2f s | capa exacta %.2f s (x%.1f)\n", t1, t2, t2 / t1)
        nq = QUAD_FAST.rule == :gauss ? 4 * QUAD_FAST.pnpan : 40
        @printf("  estimación por evaluación de la pérdida (%d nodos): %.2f s  (hilos = %d)\n",
                nq, t2 * nq / 14, Threads.nthreads())
        reg!("L coste capa/serie", "", t2 / t1; nivel = :info)

        for dl in (0.0, 0.03)
            ccE = cache(geom(0.4, 0.9, 0.45, 0.25, 0.3), f, thp; delta = dl)
            lyE = layers_mat(f, mat0, air, H_SAMPLE, 0.0, 0.065)
            exc = maximum(max(maximum(a) - 1, -minimum(a)) for a in (CavAc.alpha_theta(ccE, theta, lyE) for theta in thp))
            reg!("L pasividad con capa (boveda)", "δ=$dl", exc; tol = 1e-8)
        end
    end

    # Resumen
    println("\n", "="^72, "\nAUTOTEST: resumen por grupo")
    for g in unique(r.grupo for r in rows)
        rs = [r for r in rows if r.grupo == g]
        vals = [r.valor for r in rs if isfinite(r.valor)]
        @printf("%-46s casos %3d  FALLO %3d  AVISO %3d  max %.3g\n", g, length(rs),
                count(r -> r.estado == "FALLO", rs), count(r -> r.estado == "AVISO", rs),
                isempty(vals) ? NaN : maximum(vals))
    end
    malos = [r for r in rows if r.estado in ("FALLO", "AVISO")]
    if !isempty(malos)
        println("\nCasos con FALLO/AVISO:")
        for r in malos
            @printf("  %-6s %-44s %-40s valor %.3g (tol %.3g)\n", r.estado, r.grupo, r.caso, r.valor, r.tol)
        end
    end
    println("\nValores informativos de G y DL (diagnóstico del modelo de losa y de δ):")
    for r in rows
        (startswith(r.grupo, "G") || startswith(r.grupo, "DL")) && r.estado == "INFO" &&
            @printf("  %-46s %-40s %.3f\n", r.grupo, r.caso, r.valor)
    end
    nfail = count(r -> r.estado == "FALLO", rows)
    println("\n", nfail == 0 ? "Ningún FALLO duro." : "$nfail FALLOS duros: el solver tiene un problema.",
            "  [", length(rows), " comprobaciones, ", round(time() - t0, digits = 1), " s]")
    try
        mkpath(dir)
        write_csv(joinpath(dir, "autotest.csv"), ["grupo", "caso", "valor", "tol", "estado"],
                  [Any[r.grupo, r.caso, r.valor, r.tol, r.estado] for r in rows])
        println("CSV: ", joinpath(dir, "autotest.csv"))
    catch e
        @warn "no se pudo escribir autotest.csv" exception = e
    end
    return rows
end
