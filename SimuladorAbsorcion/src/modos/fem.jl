# fem.jl: FEM 2D del plenum con losa flexible, radiación de Floquet e incidencia oblicua (Julia 1.10, entorno src/modos).
# Modo ajuste (--fit): lee fem_entrada.csv y <slug>_layer.csv de fit_results_<plan> y escribe en su carpeta fem/
# (fem_resumen.csv, fem_delta.csv). Sin --fit escribe en fem_results/. Las opciones de línea de comandos son las tablas FLAG_ARGS, FLOAT_ARGS... de fem_config.jl.

include(joinpath(@__DIR__, "fem_config.jl"))
include(joinpath(@__DIR__, "fem_solver.jl"))
include(joinpath(@__DIR__, "fem_referencias.jl"))

# Gráfico opcional

function try_plot(cfg::FemConfig, freqs, alpha_fem, alpha_local, alpha_diff)
    try
        @eval Main using Plots
        Pl = Base.invokelatest(getfield, Main, :Plots)
        plt = Base.invokelatest(Pl.plot, freqs, [alpha_fem alpha_local alpha_diff];
            label=["FEM celda completa (theta=0)" "Promedio ponderado local" "Difuso TMM"],
            xlabel="f [Hz]", ylabel="alpha",
            title="FEM 2D: plenum + losa")
        Base.invokelatest(Pl.vline!, plt, [250.0, 500.0]; label="")
        out = joinpath(cfg.outdir, "alpha_fem_robin.png")
        Base.invokelatest(Pl.png, plt, out)
        @info "Grafico guardado" out
    catch err
        @warn "No se pudo generar el grafico" err
    end
end

# Barrido en frecuencia

function frequency_grid(cfg::FemConfig)
    if cfg.fgrid == "log"
        r = log2(cfg.fmax / cfg.fmin)
        n = max(1, round(Int, cfg.n_oct * r))
        return [cfg.fmin * 2.0^(k * r / n) for k in 0:n]
    end
    f = collect(cfg.fmin:cfg.df:cfg.fmax)
    for ftarget in (250.0, 500.0, 1000.0)
        if cfg.fmin <= ftarget <= cfg.fmax && !any(abs.(f .- ftarget) .< 1e-9)
            push!(f, ftarget)
        end
    end
    return sort(f)
end

function write_surface_dump(cfg::FemConfig, S::Surface, f::Float64, r::PointResult,
                            Zs::ComplexF64)
    path = joinpath(cfg.outdir, @sprintf("surface_f%d.csv", round(Int, f)))
    perm = sortperm(S.x)
    open(path, "w") do io
        println(io, "x_m,Re(p_cav),Im(p_cav),Re(Delta),Im(Delta),Re(v_in),Im(v_in),Re(Zs_eff),Im(Zs_eff)")
        for i in perm
            z = abs(r.vhat[i]) > 0 ? r.delta[i] / r.vhat[i] : complex(NaN, NaN)
            @printf(io, "%.6f,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n", S.x[i],
                real(r.phat[i]), imag(r.phat[i]), real(r.delta[i]), imag(r.delta[i]),
                real(r.vhat[i]), imag(r.vhat[i]), real(z), imag(z))
        end
    end
    if !isempty(r.a)
        pm = joinpath(cfg.outdir, @sprintf("modes_f%d.csv", round(Int, f)))
        open(pm, "w") do io
            println(io, "n,lambda,f_n_Hz,Re(a_n),Im(a_n)")
            D = plate_D(cfg)
            rhoh = cfg.rho_plate * cfg.h_plate
            for n in eachindex(r.a)
                fn = sqrt(S.lam[n] * D / rhoh) / (2pi)
                @printf(io, "%d,%.6g,%.4f,%.6g,%.6g\n", n, S.lam[n], fn, real(r.a[n]), imag(r.a[n]))
            end
        end
    end
    return path
end

# Un FEM completo (malla, ensamblado y barrido en frecuencias y ángulos), en paralelo por frecuencias

tiempo_txt(s) = s < 90 ? @sprintf("%.0f s", s) :
                s < 5400 ? @sprintf("%.1f min", s / 60) : @sprintf("%.1f h", s / 3600)

function run_case(cfg0::FemConfig)
    cfg = prep_cfg(cfg0)
    validate_cfg(cfg)
    cfg.aula_on && cfg.rad != "floquet" &&
        @warn "aula_on sin --rad floquet: el promedio angular no incluye la radiación al aula"
    @info "Configuracion FEM" cfg.Lp cfg.dA cfg.d2 cfg.fv cfg.f2 cfg.curvep cfg.curve_form
    @info "Losa" cfg.Rf cfg.ms cfg.zs_file cfg.plate_on cfg.rad cfg.outside
    cfg.plate_on && @info "Placa" cfg.E cfg.nu cfg.eta cfg.rho_plate cfg.h_plate cfg.bc_left cfg.bc_right cfg.n_modes
    @info "Angulos [grados]" cfg.thetas

    zs_table = isempty(cfg.zs_file) ? nothing : load_zs_table(cfg.zs_file)
    capa_tab = (cfg.salto_serie || isempty(cfg.zs_file)) ? nothing : load_layer_table(cfg.zs_file)
    if capa_tab !== nothing && !capa_exacta_posible(cfg)
        @warn "La capa exacta necesita --rad floquet, sin --plate y la losa en toda la celda: se usa el salto en serie"
        capa_tab = nothing
    end
    capa_en(f) = capa_tab === nothing ? nothing : layer_at(capa_tab, f)
    @info "Losa en el FEM" modelo = capa_tab === nothing ? "salto de impedancia en serie" :
        "capa exacta armónico a armónico (como CavAc)" dloss = cfg.dloss

    msh = build_mesh(cfg)
    @info "Malla generada" msh

    fem = assemble_plenum(cfg, msh)
    @info "Sistema ensamblado" fem.ndof length(fem.surf.idx)

    freqs = frequency_grid(cfg)
    n = length(freqs)
    nth = length(cfg.thetas)

    if cfg.plate_on
        D = plate_D(cfg)
        rhoh = cfg.rho_plate * cfg.h_plate
        w1 = sqrt(fem.surf.lam[min(1, length(fem.surf.lam))] * D / rhoh) / (2pi)
        wN = sqrt(fem.surf.lam[end] * D / rhoh) / (2pi)
        @info "Placa: primer modo flexible aproximado / ultimo modo retenido [Hz]" w1 wN
        wN < 3 * cfg.fmax && @warn "n_modes insuficiente: el ultimo modo ($(round(wN, digits=1)) Hz) < 3 fmax"
    end

    alpha_theta = zeros(n, nth)
    alpha_local = Vector{Float64}(undef, n)
    alpha_diff = Vector{Float64}(undef, n)
    Zin_fem = Vector{ComplexF64}(undef, n)
    P0v = Vector{ComplexF64}(undef, n)
    V0v = Vector{ComplexF64}(undef, n)
    aula_fem = fill(NaN, n)
    aula_loc = fill(NaN, n)

    tidx = cfg.dump ? [argmin(abs.(freqs .- ft)) for ft in (250.0, 500.0, 1000.0)] : Int[]
    dumps = Dict{Int,Tuple{PointResult,ComplexF64}}()
    lk = ReentrantLock()

    # Estimación: una resolución suelta (1 frecuencia, 1 ángulo)
    fmid = freqs[div(n, 2) + 1]
    t1 = @elapsed solve_frequency(fem, fmid, surface_impedance(fmid, cfg, zs_table), cfg;
                                  thetas_deg = [cfg.thetas[end]], capa = capa_en(fmid))
    @printf("Barrido: %d frecuencias × %d ángulos, ndof = %d, hilos = %d\n",
            n, nth, fem.ndof, nthreads())
    @printf("Una resolución: %.1f s → estimación ≥ %s (suponiendo reparto perfecto entre hilos)\n",
            t1, tiempo_txt(t1 * n * nth / nthreads()))
    flush(stdout)
    done = Threads.Atomic{Int}(0)
    t_ini = time()
    paso = max(1, div(n, 20))          # un aviso cada 5 % aprox.

    @threads :dynamic for i in 1:n
        f = freqs[i]
        Zs = surface_impedance(f, cfg, zs_table)
        want = i in tidx
        res = solve_frequency(fem, f, Zs, cfg; fields=want, capa=capa_en(f))

        for j in 1:nth
            alpha_theta[i, j] = res[j].alpha
        end
        Zin_fem[i] = res[1].Zin
        P0v[i] = res[1].P0
        V0v[i] = res[1].V0

        # Referencia local: con placa, masa pura (sin rigidez) para aislar su efecto
        Zs_ref = cfg.plate_on ? Zs + im * 2pi * f * cfg.rho_plate * cfg.h_plate : Zs
        alpha_local[i] = alpha_local_normal(f, cfg, Zs_ref)
        alpha_diff[i] = alpha_diffuse_tmm(f, cfg, Zs_ref)
        if cfg.aula_on
            aula_fem[i] = aula_alpha(cfg, cfg.thetas, [res[j].alpha for j in 1:nth])
            aula_loc[i] = aula_alpha(cfg, cfg.thetas,
                [alpha_local_theta(f, th, cfg, Zs_ref) for th in cfg.thetas])
        end
        if want
            lock(lk) do
                dumps[i] = (res[1], Zs)
            end
        end
		 k = Threads.atomic_add!(done, 1) + 1
        if k == 1 || k % paso == 0 || k == n
            t = time() - t_ini
            lock(lk) do
                @printf("  [FEM] %3d/%d frecuencias (%5.1f %%)  f = %7.1f Hz  transcurrido %s  restante ≈ %s\n",
                        k, n, 100k / n, f, tiempo_txt(t), tiempo_txt(t / k * (n - k)))
                flush(stdout)
            end
        end
    end

    alpha_fem = alpha_theta[:, 1]
    ipos = findall(>=(0.0), cfg.thetas)
    alpha_fem_diff = [paris_diffuse(cfg.thetas[ipos], alpha_theta[i, ipos]) for i in 1:n]
    has_diff = length(ipos) >= 3

    for i in 1:n
        @printf("f = %7.1f Hz | alpha_FEM = %.4f | alpha_local = %.4f | alpha_diff_TMM = %.4f",
            freqs[i], alpha_fem[i], alpha_local[i], alpha_diff[i])
        has_diff && @printf(" | alpha_FEM_difuso = %.4f", alpha_fem_diff[i])
        cfg.aula_on && @printf(" | aula_FEM = %.4f | aula_loc = %.4f", aula_fem[i], aula_loc[i])
        @printf(" | Zin = %9.1f%+9.1fi\n", real(Zin_fem[i]), imag(Zin_fem[i]))
    end

    csv = joinpath(cfg.outdir, "fem_results.csv")
    open(csv, "w") do io
        hdr = "f_Hz,alpha_fem_celda,alpha_promedio_ponderado,alpha_difuso_TMM,Re(Zin_fem),Im(Zin_fem),Re(P0),Im(P0),Re(V0),Im(V0)"
        hdr *= "," * join(["alpha_fem_th" * fmt(th) for th in cfg.thetas], ",")
        hdr *= ",alpha_fem_difuso,alpha_aula_fem,alpha_aula_local"
        println(io, hdr)
        for i in eachindex(freqs)
            @printf(io, "%.3f,%.6f,%.6f,%.6f,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g",
                freqs[i], alpha_fem[i], alpha_local[i], alpha_diff[i],
                real(Zin_fem[i]), imag(Zin_fem[i]),
                real(P0v[i]), imag(P0v[i]), real(V0v[i]), imag(V0v[i]))
            for j in 1:nth
                @printf(io, ",%.6f", alpha_theta[i, j])
            end
            @printf(io, ",%.6f,%.6f,%.6f\n", alpha_fem_diff[i], aula_fem[i], aula_loc[i])
        end
    end
    @info "Resultados escritos" csv

    for i in sort(collect(keys(dumps)))
        r, Zs = dumps[i]
        write_surface_dump(cfg, fem.surf, freqs[i], r, Zs)
    end
    isempty(dumps) || @info "Campos de superficie y modos escritos en" cfg.outdir

    for ftarget in (250.0, 500.0, 1000.0)
        i = argmin(abs.(freqs .- ftarget))
        @printf("A %4.0f Hz: alpha_FEM = %.3f | alpha_local = %.3f | alpha_diff_TMM = %.3f | diferencia FEM-local = %+.3f\n",
            freqs[i], alpha_fem[i], alpha_local[i], alpha_diff[i],
            alpha_fem[i] - alpha_local[i])
    end

    try_plot(cfg, freqs, alpha_fem, alpha_local, alpha_diff)

    return (; cfg, freqs, alpha_fem, alpha_local, alpha_diff, Zin_fem,
            alpha_fem_theta=alpha_theta, alpha_fem_diff, aula_fem, aula_loc)
end

# Modo ajuste: usar los valores de fit_joint_v12.jl

# Lee <fit_dir>/fem_entrada.csv y devuelve [(caso, slug, FemConfig)]. Geometría, aire y Zs salen del ajuste; malla, barrido, placa, ángulos y radiación, de la línea de comandos

const TOL_DIAG = 0.06      # |error| por debajo del cual la banda se da por corregible

# Rango de frecuencias del modo ajuste: solo las bandas pedidas, o el barrido amplio
function banda_rango(cfg::FemConfig)
    if cfg.todas || isempty(cfg.bandas)
        return (; fmin = min(cfg.fmin, 80.0), fmax = cfg.fmax, n_oct = cfg.n_oct)
    end
    lo = minimum(cfg.bandas) / sqrt(2) * 0.995
    hi = maximum(cfg.bandas) * sqrt(2) * 1.005
    return (; fmin = lo, fmax = hi, n_oct = max(cfg.n_oct, 48))
end

# Se queda con los top mejores casos según resumen_ajustes.csv
function seleccionar_mejores(cfg::FemConfig, cases)
    path = joinpath(cfg.fit_dir, "resumen_ajustes.csv")
    if !isfile(path)
        @warn "Sin $path: no se puede ordenar, se usan todos los casos"
        return cases
    end
    raw, hdr = readdlm(path, ','; header = true)
    nombres = [strip(string(h)) for h in vec(hdr)]
    col(n) = findfirst(==(n), nombres)
    ic, ia, ifi, il = col("caso"), col("rmse_aula"), col("rmse_ficha"), col("perdida")
    puntos = Dict{String,Float64}()
    for r in 1:size(raw, 1)
        a, f, l = Float64(raw[r, ia]), Float64(raw[r, ifi]), Float64(raw[r, il])
        puntos[String(raw[r, ic])] = cfg.rank == "aula" ? a :
            cfg.rank == "ficha" ? f : cfg.rank == "perdida" ? l : a + f
    end
    orden = sort(cases; by = c -> get(puntos, c[1], Inf))
    sel = orden[1:min(cfg.top, length(orden))]
    println("Mejores $(length(sel)) casos de $(length(cases)) (rank = $(cfg.rank)):")
    for c in sel
        @printf("  %-44s %.4f\n", c[1], get(puntos, c[1], NaN))
    end
    return sel
end

function load_fit_cases(cfg::FemConfig)
    path = joinpath(cfg.fit_dir, "fem_entrada.csv")
    isfile(path) || error("No existe $path (ejecuta antes fit_joint_v12.jl)")
    raw = readdlm(path, ',', Any; skipstart=1)
    flt = lowercase(cfg.case_filter)

    cases = Tuple{String,String,FemConfig}[]
    for r in 1:size(raw, 1)
        name, slug = String(raw[r, 1]), String(raw[r, 2])
        isempty(flt) || occursin(flt, lowercase(name)) || occursin(flt, slug) || continue

        dA, d2, fv, f2 = (Float64(raw[r, j]) for j in 3:6)
        curvep = Float64(raw[r, 7])
        perfil = String(raw[r, 8])
        form = "fit"
        if perfil == "ramp"
            curvep, form = 1.0, "power"
        elseif perfil == "discrete"
            fv, f2 = f2, 0.0
        end
        fv + f2 < 1 || (@warn "fv + f2 >= 1 en $name; se omite"; continue)

        rg = banda_rango(cfg)
        c0 = with_cfg(cfg;
            dA=dA, d2=d2, fv=fv, f2=f2, curvep=curvep, curve_form=form,
            ms=Float64(raw[r, 9]), Rf=Float64(raw[r, 10]),
            rho0=Float64(raw[r, 11]), c0=Float64(raw[r, 12]),
            h_fibra=Float64(raw[r, 13]),
            zs_file=joinpath(cfg.fit_dir, String(raw[r, 14])),
            outdir=joinpath(cfg.fit_dir, "fem", slug),
            aula_on=true, fgrid="log", fmin=rg.fmin, fmax=rg.fmax, n_oct=rg.n_oct)
        if size(raw, 2) >= 19
            # Ajustes con una sola aula escriben thmax_large = NaN: se usa la misma (media de dos iguales)
            ts, tl = Float64(raw[r, 18]), Float64(raw[r, 19])
            isfinite(tl) || (tl = ts)
            c0 = with_cfg(c0; th0=Float64(raw[r, 15]), sth=Float64(raw[r, 16]),
                thmin=Float64(raw[r, 17]), thmax_small=ts, thmax_large=tl)
        else
            @warn "fem_entrada.csv sin ángulos (versión antigua): se usan los valores por defecto 45/16/30/53/68"
        end
        if size(raw, 2) >= 20
            dl = Float64(raw[r, 20])
            c0 = with_cfg(c0; dloss=dl)
        end
        push!(cases, (name, slug, c0))
    end
    cfg.top > 0 && (cases = seleccionar_mejores(cfg, cases))
    return cases
end

const OCT_FC = (125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0)

# Compara con el aula del ajuste por octavas: delta = alfa_FEM - alfa_local (mismo Zs, incidencia normal); aula_corr = aula_pond(fit) + delta

# Octavas del ajuste [fc residuo aula] (125-4k). Cada octava es la media de sus 3 tercios de <slug>_tercios.csv
# y el "aula" es aula_peq (mismo promedio gaussiano que el FEM, no el de Paris). <slug>_octavas.csv es el formato antiguo.
function octavas_del_ajuste(fit_dir, slug; paris = false)
    vieja = joinpath(fit_dir, slug * "_octavas.csv")
    isfile(vieja) && return readdlm(vieja, ','; skipstart=1)
    path = joinpath(fit_dir, slug * "_tercios.csv")
    isfile(path) || return nothing
    M, hdr = readdlm(path, ','; header=true)
    ix = Dict(strip(string(h)) => i for (i, h) in enumerate(vec(hdr)))
    fc = Float64.(M[:, ix["fc_Hz"]])
    res = Float64.(M[:, ix["residuo_objetivo"]])
    # Con --paris se compara con residuo_modelo (alfa de Paris del ajuste); si no, con aula_peq (gaussiano)
    col = paris ? "residuo_modelo" : (haskey(ix, "aula_peq") ? "aula_peq" : "residuo_modelo")
    mod = Float64.(M[:, ix[col]])
    oc = zeros(length(OCT_FC), 3)
    for (k, f0) in enumerate(OCT_FC)
        idx = findall(f -> f0 / 2^(1/2) <= f < f0 * 2^(1/2), fc)
        length(idx) == 3 || error("$path: la octava de $f0 Hz no tiene sus 3 tercios")
        oc[k, :] = [f0, sum(res[idx]) / 3, sum(mod[idx]) / 3]
    end
    return oc
end

function compare_with_fit(name, slug, res, fit_dir)
    oc = octavas_del_ajuste(fit_dir, slug; paris = res.cfg.paris)
    if oc === nothing
        @warn "Sin $(slug)_tercios.csv ni $(slug)_octavas.csv en $fit_dir; no se compara con el aula"
        return NamedTuple[]
    end
    freqs, cfg = res.freqs, res.cfg
    af = cfg.aula_on ? res.aula_fem : res.alpha_fem
    al = cfg.aula_on ? res.aula_loc : res.alpha_local
    avg(v, idx) = sum(v[idx]) / length(idx)
    rows = NamedTuple[]
    for (k, fc) in enumerate(OCT_FC)
        lo, hi = fc / sqrt(2), fc * sqrt(2)
        idx = findall(f -> lo <= f < hi, freqs)
        isempty(idx) && continue
        a_fem = avg(af, idx)
        a_loc = avg(al, idx)
        delta = a_fem - a_loc
        resid = Float64(oc[k, 2])
        aula = Float64(oc[k, 3])
        partial = freqs[1] > lo * 1.03 || freqs[end] < hi / 1.03
                push!(rows, (caso=name, fc=Int(fc), residuo=resid, aula_fit=aula,
            alpha_fem=a_fem, alpha_local=a_loc, delta=delta,
            delta_tot=a_fem - aula,
            aula_corr=aula + delta, err_fit=aula - resid, err_fem=a_fem - resid,
            err_corr=aula + delta - resid, parcial=partial))
    end
    return rows
end

function run_fit_batch(cfg::FemConfig, flags=Set{Symbol}())
    cases = load_fit_cases(cfg)
    isempty(cases) && error("Ningun caso coincide con --caso \"$(cfg.case_filter)\"")
    println("Casos FEM: ", length(cases), "   |   Hilos de Julia: ", nthreads(),
            nthreads() == 1 ? "   (arranca con `julia -t 12`)" : "")

    rows = NamedTuple[]
    t0 = time()
    for (ic, (name, slug, ccfg)) in enumerate(cases)
        println("\n", "#"^72, "\n# Caso $ic de $(length(cases)): ", name, "\n", "#"^72)
        res = run_case(ccfg)
        append!(rows, compare_with_fit(name, slug, res, cfg.fit_dir))
        (:meshpng in flags || :anim in flags) && run_visual(ccfg, flags)
    end
    @printf("\nTiempo total FEM: %.1f s\n", time() - t0)

    mkpath(joinpath(cfg.fit_dir, "fem"))
    csv = joinpath(cfg.fit_dir, "fem", "fem_resumen.csv")
    open(csv, "w") do io
        println(io, "caso,fc_Hz,residuo,aula_fit,aula_fem,aula_local_fem,delta_fem,aula_corregida,err_fit,err_fem,err_corregido,banda_parcial")
        for r in rows
            @printf(io, "\"%s\",%d,%.5f,%.5f,%.5f,%.5f,%+.5f,%.5f,%+.5f,%+.5f,%+.5f,%d\n",
                r.caso, r.fc, r.residuo, r.aula_fit, r.alpha_fem, r.alpha_local,
                r.delta, r.aula_corr, r.err_fit, r.err_fem, r.err_corr, r.parcial)
        end
    end

    println("\nERROR RELATIVO del FEM completo vs residuo  |α_FEM − residuo| / residuo")
    println(rpad("caso", 34), join([rpad("$fc Hz", 12) for fc in (250, 500, 1000, 2000)]))
    for (name, _, _) in cases
        line = rpad(first(name, 32), 34)
        for fc in (250, 500, 1000, 2000)
            j = findfirst(r -> r.caso == name && r.fc == fc, rows)
            line *= j === nothing ? rpad("-", 12) :
                    rpad(@sprintf("%.1f%%%s", 100 * abs(rows[j].err_fem) / rows[j].residuo,
                                  rows[j].parcial ? "*" : ""), 12)
        end
        println(line)
    end
    println("* banda parcial (el barrido no cubre toda la octava)")
    # delta por banda: lo lee el optimizador (set_fem_delta!) para corregir el objetivo
        open(joinpath(cfg.fit_dir, "fem", "fem_delta.csv"), "w") do io
        println(io, "caso,fc_Hz,delta_fem,err_fit,err_fem,err_corregido,parcial,delta_total")
        for r in rows
            @printf(io, "\"%s\",%d,%+.5f,%+.5f,%+.5f,%+.5f,%d,%+.5f\n", r.caso, r.fc, r.delta,
                    r.err_fit, r.err_fem, r.err_corr, r.parcial, r.delta_tot)
        end
    end

    println("\nVALIDACIÓN DEL OPTIMIZADOR: α del aula, ajuste (modelo rápido) → FEM (mismo caso y promedio angular)")
    println(rpad("caso", 34), join([rpad("$fc Hz", 24) for fc in (125, 250, 500, 1000)]))
    for (name, _, _) in cases
        line = rpad(first(name, 32), 34)
        for fc in (125, 250, 500, 1000)
            j = findfirst(r -> r.caso == name && r.fc == fc, rows)
            line *= j === nothing ? rpad("-", 24) :
                rpad(@sprintf("%.3f → %.3f (%+.3f)%s", rows[j].aula_fit, rows[j].alpha_fem,
                              rows[j].delta_tot, rows[j].parcial ? "*" : ""), 24)
        end
        println(line)
    end
    println("(FEM − ajuste) con |dif| < $(TOL_DIAG): el modelo del optimizador queda validado en esa banda.  * banda parcial")

    println("\n(Lo siguiente solo tiene sentido para ajustes de COLUMNAS LOCALES; con cavidad acoplada vale la tabla de arriba)")
    println("DIAGNÓSTICO 250 / 500 Hz: ¿se arregla el error del ajuste Biot?")
    println("  error del ajuste → error tras sumar delta (FEM − local, mismo Zs)")
    for (name, _, _) in cases
        line = rpad(first(name, 32), 34)
        for fc in (250, 500)
            j = findfirst(r -> r.caso == name && r.fc == fc, rows)
            if j === nothing
                line *= rpad("-", 36)
            else
                r = rows[j]
                e0, e1 = abs(r.err_fit), abs(r.err_corr)
                est = r.parcial ? "parcial" : e1 < TOL_DIAG ? "corregible" :
                      e1 < e0 ? "mejora" : "NO se arregla"
                line *= rpad(@sprintf("%d Hz: %+.3f → %+.3f %s", fc, r.err_fit, r.err_corr, est), 36)
            end
        end
        println(line)
    end
    println("corregible: |error| < $(TOL_DIAG) con delta → reajusta con lanzar_ciclo / FEM_DELTA.")
    println("NO se arregla: el desajuste no es de no-localidad; revisa Zs, geometría o peso angular.")

    if cfg.octavas
        try
            Base.include(Main, joinpath(@__DIR__, "fem_octavas.jl"))
            Base.invokelatest(Main.FemOctavas.graficar, cfg.fit_dir)
        catch err
            @warn "fem_octavas.jl falló (los CSV están bien)" exception = (err, catch_backtrace())
        end
    end
    @info "Resumen escrito" csv
    return rows
end

# Gráficos opcionales (fem_visual.jl, necesita CairoMakie)
function run_visual(cfg0::FemConfig, flags)
    cfg = prep_cfg(cfg0)
    validate_cfg(cfg)
    mkpath(cfg.outdir)
    isdefined(Main, :FemVisual) ||
        Base.include(Main, joinpath(@__DIR__, "fem_visual.jl"))
    FV = Base.invokelatest(getfield, Main, :FemVisual)

    msh = build_mesh(cfg)
    fem = assemble_plenum(cfg, msh)
    panel = panel_extent(cfg)
    zs_table = isempty(cfg.zs_file) ? nothing : load_zs_table(cfg.zs_file)
    f = cfg.anim_f
    Zs = surface_impedance(f, cfg, zs_table)
    capa_tab = (cfg.salto_serie || isempty(cfg.zs_file) || !capa_exacta_posible(cfg)) ? nothing :
               load_layer_table(cfg.zs_file)
    capa = capa_tab === nothing ? nothing : layer_at(capa_tab, f)

    sol = solve_fields(fem, msh, cfg, f, Zs, cfg.anim_theta; capa = capa)

    if :meshpng in flags
        out = joinpath(cfg.outdir, "malla.png")
        Base.invokelatest(FV.plot_mesh, sol.x, sol.y, sol.tris, panel, Lcell(cfg),
                  cfg.mesh_h, out)
        @info "Malla guardada" out
    end

    if :anim in flags
        base = joinpath(cfg.outdir, @sprintf("campos_f%d_th%d", round(Int, f),
                                             round(Int, cfg.anim_theta)))
        Base.invokelatest(FV.animate_fields, sol.x, sol.y, sol.tris, sol.dof,
            sol.p, sol.gx, sol.gy, f, cfg.anim_theta, cfg.rho0, panel,
            base * "." * cfg.anim_fmt, base * "_amplitud.png", cfg.anim_frames)
        @info "Animacion y amplitud guardadas" base
    end
    return nothing
end

# --fit acepta ruta absoluta, relativa, "fit_results_<plan>" o "<plan>"; primero busca en Resultados/Optimizador/ajustes/
function resolver_fit_dir(p::AbstractString)
    isempty(p) && return p
    raiz = normpath(joinpath(@__DIR__, "..", ".."))
    aj = joinpath(raiz, "Resultados", "Optimizador", "ajustes")
    cands = [p, joinpath(aj, p), joinpath(aj, "fit_results_" * p), joinpath(raiz, p)]
    for c in cands
        isdir(c) && return abspath(c)
    end
    error("No encuentro la carpeta de ajuste '$p'. Probé:\n  " * join(abspath.(cands), "\n  "))
end

function main()
    cfg, flags = parse_args(FemConfig(), ARGS)
	isempty(cfg.fit_dir) || (cfg = with_cfg(cfg; fit_dir = resolver_fit_dir(cfg.fit_dir)))
    if cfg.rad == "auto"
        cfg = with_cfg(cfg; rad = isempty(cfg.fit_dir) ? "none" : "floquet")
    end
    validate_cfg(cfg)
    # Las operaciones densas son pequeñas: un hilo BLAS por hilo de Julia evita saturar la CPU
    nthreads() > 1 && BLAS.set_num_threads(1)

    if :selftest in flags
        bad = run_selftest(cfg)
        bad > 0 && exit(1)
        return
    end
    if :convergence in flags
        run_convergence(cfg)
        return
    end

    if isempty(cfg.fit_dir)
        if :meshpng in flags || :anim in flags
            run_visual(cfg, flags)      # solo gráficos, sin barrido
            return
        end
        return run_case(cfg)
    end
    return run_fit_batch(cfg, flags)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
