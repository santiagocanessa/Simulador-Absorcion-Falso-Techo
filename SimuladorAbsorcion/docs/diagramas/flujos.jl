# flujos.jl: diagramas de flujo de la documentación técnica (uno por función; devuelven la Fig).
# Lo incluye diagramas.jl. Coordenadas en px; caja!(F, x_centro, y_superior, ancho, texto; tipo).

function flujo_global()
    F = Fig("flujo_global", 826, 0)
    t30 = caja!(F, 85, 12, 146, "*T*_{30} medido\n20 × 18 tercios"; tipo = :datos)
    aul = caja!(F, 245, 12, 146, "Aula: superficies\ny α tabulados"; tipo = :datos)
    fic = caja!(F, 440, 12, 146, "Ficha ISO 354\nTatra, Thermatex"; tipo = :datos)
    geo = caja!(F, 596, 12, 146, "Forjado\nreticular"; tipo = :datos)
    fot = caja!(F, 750, 12, 140, "Foto de la placa\n`Imagen.jl`"; tipo = :ext)
    mc = caja!(F, 165, 100, 230, "**MC del residuo**\n`mc_residuo_016.jl`")
    res = caja!(F, 165, 186, 230, "residuo_techo_tercios.csv"; tipo = :arch)
    opt = caja!(F, 518, res.y - alto("a\nb") / 2, 230, "**Optimizador conjunto**\n`fit_joint_v12.jl`")
    fr = caja!(F, 750, res.y - alto("a\nb"; fs = FS - 1) / 2, 146, "fem_resumen.csv\nfem_delta.csv"; tipo = :arch)
    ent = caja!(F, 518, bajo(opt, 34), 256, "fem_entrada.csv\n<caso>_layer.csv, _tercios.csv"; tipo = :arch)
    fem = caja!(F, 750, ent.y - alto("a\nb") / 2, 146, "**FEM 2D**\n`fem.jl --fit`")
    mcm = caja!(F, 518, bajo(ent, 34), 230, "**MC del modelo**\n`mc_acoplado.jl`")
    val = caja!(F, 165, mcm.y - mcm.h / 2, 230, "**Validación en el aula 013**\n`validacion013/`")
    flecha!(F, abajo(t30), (t30.x, 82), (mc.x - 40, 82), (mc.x - 40, mc.y - mc.h / 2))
    flecha!(F, abajo(aul), (aul.x, 82), (mc.x + 40, 82), (mc.x + 40, mc.y - mc.h / 2))
    flecha!(F, abajo(mc), arriba(res))
    flecha!(F, der(res), izq(opt); etq = "objetivo")
    flecha!(F, abajo(fic), (fic.x, opt.y - opt.h / 2))
    flecha!(F, abajo(geo), (geo.x, opt.y - opt.h / 2))
    flecha!(F, abajo(fot), (fot.x, 140), (628, 140), (628, opt.y - opt.h / 2); disc = true,
            etq = "cota de τ", tramo = 2, lado = :arriba)
    flecha!(F, abajo(opt), arriba(ent))
    flecha!(F, der(ent), izq(fem))
    flecha!(F, arriba(fem), abajo(fr))
    flecha!(F, izq(fr), der(opt); disc = true)
    flecha!(F, abajo(res), (res.x - 40, res.y + res.h / 2), (res.x - 40, val.y - val.h / 2))
    flecha!(F, izq(ent), (res.x + 60, ent.y), (res.x + 60, val.y - val.h / 2))
    flecha!(F, abajo(ent), arriba(mcm))
    F.h = bajo(mcm, 12)
    F
end

function cara_codigo()
    F = Fig("cara_codigo", 780, 0)
    p = caja!(F, 390, 10, 430, "fábrica: τ, *b*, *t*, *m*\naula: τ·*k*_{τ}, *b*·*k*_{b}, *t* + Δ*m*/ρ_{p}, *m* + Δ*m*"; tipo = :datos)
    ca = caja!(F, 390, bajo(p), 400, "`cara_areas(τ, b, t, m, air)` → `CaraAreas`")
    ci = caja!(F, 390, bajo(ca), 400, "`cara_impedance(c, ω)`: ecs. (5.6)–(5.13)")
    fi = caja!(F, 390, bajo(ci), 400, "`film_impedance(Rf, ms, ω, c::CaraAreas)`\n(ignora *R*_{f} y *m*_{s})")
    y = bajo(fi, 44)
    m1 = caja!(F, 135, y, 250, "**Columnas / ficha**\n`alpha_at_angle`\n*Z*_{s} = *p*_{0}/*v*_{0} + *Z*_{f}")
    m2 = caja!(F, 390, y, 250, "**Cavidad acoplada**\n`slab_layers` → `Layer.Zf`\n*D*_{d} = A + B*Y* + *Z*_{f}*N*_{m}")
    m3 = caja!(F, 645, y, 250, "**FEM**\n`export_layer` → `Re_Zf`, `Im_Zf`\n*Z*_{t} = *Z*_{f} + *Z*_{rm}")
    foreach(((a, b),) -> flecha!(F, abajo(a), arriba(b)), ((p, ca), (ca, ci), (ci, fi), (fi, m2)))
    yj = y - 22
    flecha!(F, abajo(fi), (390, yj), (m1.x, yj), arriba(m1))
    flecha!(F, abajo(fi), (390, yj), (m3.x, yj), arriba(m3))
    F.h = bajo(m1, 10)
    F
end

function compute_alpha_flujo()
    F = Fig("compute_alpha", 700, 0)
    p = caja!(F, 350, 10, 300, "`p` (NamedTuple de la GUI)\nunidades de usuario"; tipo = :datos)
    cv = caja!(F, 350, bajo(p), 400, "Conversión a SI: mm → m, µm → m, ×10^{−10},\nkPa → Pa, g/m² → kg/m²; rejilla *f* (`make_freq`)")
    bw = caja!(F, 350, bajo(cv), 400, "`biot_bulk_waves` (+ doble porosidad)")
    d = caja!(F, 350, bajo(bw), 200, "¿`cav_on`?"; tipo = :dec)
    l = caja!(F, 175, bajo(d, 30), 320, "Columnas: `depth_profile`,\n∑ *w*_{j} α(*d*_{j}) con `alpha_at_angle`,\n`alpha_weighted` o `alpha_diffuse`")
    r = caja!(F, 525, bajo(d, 30), 320, "`alpha_coupled`: `CavAc.Geom`, `Ext`,\n`build_cache`, `slab_layers`\n→ `alpha_*_f`")
    t = caja!(F, 350, bajo(l, 30), 300, "`third_octave`: medias por tercio")
    o = caja!(F, 350, bajo(t), 300, "(*f*, α, *f*_{b}, α_{b}, título, `p`)"; tipo = :datos)
    foreach(((a, b),) -> flecha!(F, abajo(a), arriba(b)), ((p, cv), (cv, bw), (bw, d), (t, o)))
    flecha!(F, izq(d), (l.x, d.y), arriba(l); etq = "no")
    flecha!(F, der(d), (r.x, d.y), arriba(r); etq = "sí")
    flecha!(F, abajo(l), (l.x, t.y), izq(t))
    flecha!(F, abajo(r), (r.x, t.y), der(t))
    F.h = bajo(o, 10)
    F
end

function cache_cavac()
    F = Fig("cache_cavac", 700, 0)
    e = caja!(F, 350, 10, 400, "`Geom`, frecuencias, nodos θ,\nρ_{0}, *c*_{0}, *M*, *N*, *n*_{c}, δ, `Ext`"; tipo = :datos)
    b1 = caja!(F, 350, bajo(e), 380, "`build_slices`, `coupling` (*C*_{j})")
    b2 = caja!(F, 350, bajo(b1), 380, "`modal_sizes`: *N*_{f}(*f*), *M*_{f}(*f*)")
    b3 = caja!(F, 350, bajo(b2), 380, "`slice_stack` por frecuencia\n(`@threads`) → *Y*_{stack}(*f*)")
    d = caja!(F, 350, bajo(b3), 200, "¿`store_Y`?"; tipo = :dec)
    l = caja!(F, 175, bajo(d, 30), 310, "`cavity_Y` para todos los (θ, *f*)\n(`@threads`) y se guarda")
    r = caja!(F, 525, bajo(d, 30), 310, "*Y* vacía: se calcula al evaluar,\nen paralelo en *f*")
    a = caja!(F, 350, bajo(l, 30), 560, "`alpha_theta` / `alpha_paris_f` / `alpha_weighted_f`\n→ `alpha_ft(cc, iθ, jf, losa)`")
    foreach(((x, y),) -> flecha!(F, abajo(x), arriba(y)), ((e, b1), (b1, b2), (b2, b3), (b3, d)))
    flecha!(F, izq(d), (l.x, d.y), arriba(l); etq = "sí")
    flecha!(F, der(d), (r.x, d.y), arriba(r); etq = "no")
    flecha!(F, abajo(l), (l.x, a.y - a.h / 2))
    flecha!(F, abajo(r), (r.x, a.y - a.h / 2))
    F.h = bajo(a, 10)
    F
end

function mc_residuo_flujo()
    F = Fig("mc_residuo", 560, 0)
    j = caja!(F, 280, 10, 330, "`<nombre>_params.json`\n(escrito por la GUI)"; tipo = :datos)
    pasos = ["Carga: superficies, α por octava → tercios,\n*T*_{30} 20 × 18 (`T30_csv`) o media + tabla 20 × 6",
             "Residuo **nominal** de las 3 fórmulas (`residuo()`)",
             "LHS de los priors (*V*, *k*_{i}) + cuantiles",
             "Por muestra (`@threads`): RNG propio, remuestreo\ndel *T*_{30}, `simulate` → α_{techo} por tercio",
             "Descarta NaN; octava = media de 3 tercios por muestra;\nmedia, σ, p05, p95; Spearman",
             "Segundo MC con el otro modo de *T*_{30}\n(solo para la figura de 125 Hz)"]
    ant = j
    for s in pasos
        b = caja!(F, 280, bajo(ant, 20), 480, s)
        flecha!(F, abajo(ant), arriba(b)); ant = b
    end
    o = caja!(F, 280, bajo(ant, 20), 400, "<nombre>_residuo_techo_tercios.csv\n<nombre>_residuo_techo_resumen.csv\nmuestras_*, spearman.csv, figuras"; tipo = :arch)
    flecha!(F, abajo(ant), arriba(o))
    F.h = bajo(o, 10)
    F
end

function predict_flujo()
    F = Fig("predict", 790, 0)
    p = caja!(F, 390, 10, 240, "**p** (33 parámetros)"; tipo = :datos)
    mb = caja!(F, 390, bajo(p), 470, "`material_bulk`: Λ, Λ′, *k*′_{0}, ρ_{1};\n`biot_bulk_waves` con el aire del aula y/o de la ficha")
    fi = caja!(F, 140, bajo(mb, 44), 260, "**Ficha**: `alpha_diffuse`\n(Paris 0–78°, trapecio 2°),\n`:extended`, plenum `d_ficha`,\nδ = 0, cara de fábrica")
    fo = caja!(F, 140, bajo(fi), 260, "`octave_means` → 6 octavas")
    co = caja!(F, 543, bajo(mb, 44), 190, "¿`COUPLED`?"; tipo = :dec)
    al = caja!(F, 420, bajo(co, 30), 236, "**Columnas**: `depth_profile`\n× (`alpha_diffuse` o\n`alpha_weighted`), reacción\n`opts.react`")
    ac = caja!(F, 665, bajo(co, 30), 236, "**Acoplada**: `slab_layers`\n(marco `FRAME`, cara del aula)\nsobre `CCACHE`:\n`qparis` o `qweighted`")
    ab = caja!(F, 543, bajo(al, 30), 480, "`aula_bands` → 18 tercios")
    o = caja!(F, 430, bajo(ab, 30), 480, "`out[:ficha]`, `out[:aula]`, `out[:aula_f]`\n(+ `extra`: peq., Paris, normal, columnas)"; tipo = :datos)
    flecha!(F, abajo(p), arriba(mb))
    ym = mb.y + mb.h / 2 + 22
    flecha!(F, (240, mb.y + mb.h / 2), (240, ym), (fi.x, ym), arriba(fi))
    flecha!(F, (co.x, mb.y + mb.h / 2), arriba(co))
    flecha!(F, abajo(fi), arriba(fo))
    flecha!(F, izq(co), (al.x, co.y), arriba(al); etq = "no")
    flecha!(F, der(co), (ac.x, co.y), arriba(ac); etq = "sí")
    flecha!(F, abajo(al), (al.x, ab.y - ab.h / 2))
    flecha!(F, abajo(ac), (ac.x, ab.y - ab.h / 2))
    flecha!(F, abajo(ab), (ab.x, o.y - o.h / 2))
    flecha!(F, abajo(fo), (fo.x, o.y), izq(o))
    F.h = bajo(o, 10)
    F
end

function multiarranque()
    F = Fig("multiarranque", 690, 0)
    c = caja!(F, 260, 10, 300, "caso: libres, fijos, rangos,\nsets, `start`"; tipo = :datos)
    u = caja!(F, 260, bajo(c), 450, "Puntos iniciales (en serie, `Xoshiro(seed)`):\n*k* = 1: **u** = 0 o `u_de_valor(start)`\n*k* > 1: clamp(𝒩(0, 1), ±2) o **u**_{start} + clamp(0,6 𝒩, ±2)")
    nm = caja!(F, 260, bajo(u), 450, "`@threads` por arranque:\nNelder–Mead (`iters`, `TIME_LIMIT`)")
    d = caja!(F, 260, bajo(nm), 190, "¿cribado?"; tipo = :dec)
    s2 = caja!(F, 575, d.y - alto("a\nb\nc\nd") / 2, 210, "segunda pasada de\nNelder–Mead desde el\nmejor punto (reinicia\nel símplex)"; h = alto("a\nb\nc\nd"))
    o = caja!(F, 260, bajo(s2, 24), 450, "Ordena los arranques por pérdida;\nfallidos → ∞")
    r = caja!(F, 260, bajo(o), 360, "**p**^{★}, pérdida, todos los arranques"; tipo = :datos)
    foreach(((a, b),) -> flecha!(F, abajo(a), arriba(b)), ((c, u), (u, nm), (nm, d), (o, r)))
    flecha!(F, abajo(d), (d.x, o.y - o.h / 2); etq = "sí", lado = :der, frac = 0.4)
    flecha!(F, der(d), izq(s2); etq = "no")
    flecha!(F, abajo(s2), (s2.x, o.y), der(o))
    F.h = bajo(r, 10)
    F
end

function plan_flujo()
    F = Fig("plan", 800, 0)
    r = caja!(F, 270, 10, 200, "`RUN` = plan"; tipo = :datos)
    mk = caja!(F, 270, bajo(r), 440, "`make_configs(run)`: lista de casos (`mkcfg`/`acop_cfg`)\no plan JSON (`PLAN_CFGS`)")
    pr = caja!(F, 270, bajo(mk), 440, "`preparar_reanudar`: borra o conserva `_reanudar/`\n(`REANUDAR`)")
    cr = caja!(F, 270, bajo(pr, 26), 240, "¿`SCR_IT` > 0 y\nmás de un caso?"; tipo = :dec)
    hcb = alto("a\nb\nc\nd\ne")
    cb = caja!(F, 645, cr.y - hcb / 2, 290, "`cribar`: cada caso con `SCR_NS`\narranques y `SCR_IT` iteraciones;\npasan los de pérdida\n≤ (1 + `SCR_TOL`)·ref, máx. `SCR_MAX`;\n`cribado.csv`")
    lp = caja!(F, 270, bajo(cb, 30), 440, "Para cada caso: ¿`caso_<slug>.jls`? → se reutiliza;\nsi no, `run_config` = `setup_case` + `fit` + `report`")
    es = caja!(F, 270, bajo(lp), 440, "`guardar_caso_hecho`; `escribir_salidas`\n(tras *cada* caso); `GC.gc()`")
    rs = caja!(F, 270, bajo(es), 440, "Resumen, error por banda, ranking\n(pico en 500–630 Hz y valle)")
    foreach(((a, b),) -> flecha!(F, abajo(a), arriba(b)), ((r, mk), (mk, pr), (pr, cr), (lp, es), (es, rs)))
    flecha!(F, der(cr), izq(cb); etq = "sí")
    flecha!(F, abajo(cr), arriba(lp); etq = "no", lado = :der)
    flecha!(F, abajo(cb), (cb.x, lp.y - 8), (lp.x + lp.w / 2, lp.y - 8))
    flecha!(F, der(es), (560, es.y), (560, lp.y + 10), (lp.x + lp.w / 2, lp.y + 10); disc = true,
            etq = "siguiente caso", tramo = 2, lado = :der)
    F.h = bajo(rs, 10)
    F
end

function ciclo_fem()
    F = Fig("ciclo_fem", 640, 0)
    a = caja!(F, 280, 10, 400, "`lanzar(plan)` → `fit_results_<plan>`")
    f = caja!(F, 280, bajo(a), 400, "`lanzar_fem_dir` (mejores casos la 1.ª vuelta,\ndespués los corregidos)")
    e = caja!(F, 280, bajo(f), 400, "`_error_rel`: max_{b} |α_{FEM} − *r*| / *r* por caso;\nmínimo entre casos")
    d = caja!(F, 280, bajo(e), 230, "¿*e* < tol o\núltima vuelta?"; tipo = :dec)
    fin = caja!(F, 545, d.y - 18, 100, "fin"; tipo = :fin, h = 36)
    c = caja!(F, 280, bajo(d, 30), 400, "`set_fem_delta!(fem_delta.csv; amort)`:\nδ_{b} del FEM por caso y octava;\n`CASE_ONLY` = casos corregidos")
    r = caja!(F, 280, bajo(c), 400, "`lanzar(plan; dir = …_fem<v>)`\ncon objetivo *r̂* = *r* − δ_{FEM}")
    foreach(((x, y),) -> flecha!(F, abajo(x), arriba(y)), ((a, f), (f, e), (e, d), (c, r)))
    flecha!(F, der(d), izq(fin); etq = "sí")
    flecha!(F, abajo(d), arriba(c); etq = "no", lado = :der)
    flecha!(F, izq(r), (40, r.y), (40, f.y), izq(f); etq = "siguiente vuelta", tramo = 2, lado = :der, frac = 0.55)
    F.h = bajo(r, 10)
    F
end

function supervisor()
    F = Fig("supervisor", 780, 0)
    s = caja!(F, 420, 10, 440, "**Supervisor** (`julia lanzar_plan.jl <plan> [hilos]`)\nlog en `Logs/<fecha>_plan_<plan>.txt`")
    t = caja!(F, 420, bajo(s), 440, "Trabajador: `julia --threads=h --gcthreads=1`\n`lanzar_plan.jl --trabajo <plan>`\n→ `Ajuste.lanzar(plan)`")
    l = caja!(F, 420, bajo(t), 440, "Reenvía cada línea a la consola y al log; busca\n`EXCEPTION_*`, `signal (n)`, «Please submit a bug report»")
    c = caja!(F, 420, bajo(l), 190, "¿código 0?"; tipo = :dec)
    ok = caja!(F, 672, c.y - 18, 130, "terminado"; tipo = :fin, h = 36)
    n = caja!(F, 420, bajo(c, 30), 210, "¿fallo nativo?"; tipo = :dec)
    er = caja!(F, 672, n.y - alto("a\nb") / 2, 160, "error de Julia:\nno se reintenta"; tipo = :fin)
    re = caja!(F, 145, n.y - alto("a\nb") / 2, 250, "relanza con `REANUDAR=1`\n(hasta `LANZAR_REINTENTOS=8`)")
    foreach(((a, b),) -> flecha!(F, abajo(a), arriba(b)), ((s, t), (t, l), (l, c)))
    flecha!(F, der(c), izq(ok); etq = "sí")
    flecha!(F, abajo(c), arriba(n); etq = "no", lado = :der)
    flecha!(F, der(n), izq(er); etq = "no")
    flecha!(F, izq(n), der(re); etq = "sí")
    flecha!(F, arriba(re), (re.x, t.y), izq(t))
    F.h = bajo(er, 10)
    F
end

function fem_flujo()
    F = Fig("fem_jl", 800, 0)
    a = caja!(F, 260, 10, 330, "argumentos (`parse_args`) → `FemConfig`"; tipo = :datos)
    m = caja!(F, 260, bajo(a), 140, "modo"; tipo = :dec)
    st = caja!(F, 76, m.y - alto("a\nb") / 2, 148, "`run_selftest`\n`run_convergence`")
    lf = caja!(F, 260, bajo(m, 30), 300, "`--fit`: `load_fit_cases`\n(+ `seleccionar_mejores`)")
    rc = caja!(F, 260, bajo(lf), 300, "`run_case` para cada caso")
    cw = caja!(F, 260, bajo(rc), 300, "`compare_with_fit`:\noctavas, δ, errores")
    o2 = caja!(F, 260, bajo(cw), 260, "fem/fem_resumen.csv\nfem/fem_delta.csv"; tipo = :arch)
    oc = caja!(F, 260, bajo(o2), 300, "`FemOctavas.graficar`;\nopcional `run_visual`")
    hin = alto("a\nb\nc\nd")
    pc = caja!(F, 615, rc.y - hin / 2, 360, "`prep_cfg` (ángulos del aula), `validate_cfg`;\ntabla de capa (`load_layer_table`)\no de salto (`load_zs_table`);\n`build_mesh`; `assemble_plenum`")
    sw = caja!(F, 615, bajo(pc), 360, "`@threads` por frecuencia: `solve_frequency`\no `solve_frequency_capa`, para todos los θ;\nreferencias analíticas; promedio del aula")
    o1 = caja!(F, 615, bajo(sw), 300, "fem/<slug>/fem_results.csv\nsurface_f*.csv, modes_f*.csv"; tipo = :arch)
    flecha!(F, abajo(a), arriba(m))
    flecha!(F, izq(m), der(st); etq = "selftest")
    flecha!(F, abajo(m), arriba(lf); etq = "fit", lado = :der)
    flecha!(F, der(m), (pc.x, m.y), arriba(pc); disc = true, etq = "caso suelto")
    foreach(((x, y),) -> flecha!(F, abajo(x), arriba(y)), ((lf, rc), (rc, cw), (cw, o2), (o2, oc), (pc, sw), (sw, o1)))
    flecha!(F, der(rc), (pc.x - pc.w / 2, rc.y))
    F.h = max(bajo(oc, 10), bajo(o1, 10))
    F
end

function gui_hilos()
    F = Fig("gui", 770, 0)
    y0 = 46
    ui = caja!(F, 195, y0, 340, "**Hilo de la GUI** (bucle de `ui()`)\ndibuja la página activa;\n`drenar!()` ejecuta `COLA` y `DIFERIDAS`")
    t = caja!(F, 590, y0, 330, "**`tarea(f, título)`**\n`Threads.@spawn`: stdout y logger\nredirigidos a una tubería")
    lec = caja!(F, 590, bajo(t, 30), 330, "Lector (`spawn_ui`, hilo interactivo):\n`log_stream!` → `LOG_HIST`")
    ex = caja!(F, 195, bajo(ui, 30), 340, "Procesos aparte: `lanzar_plan.jl`,\nFEM (Julia 1.10), scripts,\n`grafico_externo` (GLMakie,\ndatos por `Serialization`)"; tipo = :ext)
    lg = caja!(F, 590, bajo(lec, 30), 300, "Logs/<fecha>_stderr.txt\nLogs/_autoguardado.txt"; tipo = :arch)
    flecha!(F, der(ui), izq(t); etq = "botón")
    flecha!(F, arriba(t), (t.x, 18), (ui.x, 18), arriba(ui); disc = true, etq = "`put!(COLA, then)`", tramo = 2, lado = :abajo)
    flecha!(F, abajo(t), arriba(lec))
    flecha!(F, abajo(lec), arriba(lg))
    flecha!(F, abajo(ui), arriba(ex))
    F.h = max(bajo(ex, 10), bajo(lg, 10))
    F
end

# ---------------------------------------------------------------- capítulos sin figura
function validacion_niveles()
    F = Fig("validacion", 810, 0)
    tx = ["**1. Autotest del solver**\n`RUN=autotest`\n\n`CavAc`, cuadraturas\ny caras frente a\nsoluciones analíticas\ny casos límite",
          "**2. Autotest del FEM**\n`fem.jl --selftest`\n\ncavidad uniforme,\nserie modal, vigas y\nbalance de energía",
          "**3. Ajuste y FEM**\n`fem.jl --fit`\n\nα del optimizador\nfrente al del FEM\nen el mismo caso",
          "**4. Aula 013**\n`validacion013/`\n\npredicción del techo\nfrente al residuo\nmedido en otra aula"]
    h = alto(tx[1]; fs = 13)
    cs = [caja!(F, 92 + 208k, 10, 180, tx[k+1]; tipo = k == 3 ? :datos : :proc, h, fs = 13) for k in 0:3]
    for k in 1:3
        flecha!(F, der(cs[k]), izq(cs[k+1]))
    end
    yb = bajo(cs[1], 16)
    linea!(F, (2, yb), (598, yb); clase = "cota")
    texto!(F, 300, yb + 18, "verificación: el código resuelve bien las ecuaciones"; fs = 13, clase = "suave", centrar_v = false)
    linea!(F, (626, yb), (806, yb); clase = "cota")
    texto!(F, 716, yb + 18, "validación: el modelo\nexplica la medida"; fs = 13, clase = "suave", centrar_v = false)
    F.h = yb + 48
    F
end

function flujo_uso()
    F = Fig("flujo_uso", 800, 0)
    tx = ["**1. Residuo**\n«Datos y Monte Carlo», paso 1\nFitzroy–Kuttruff, *N* ≈ 10^{4}",
          "**2. Ajuste**\nplan `:conjunto`\ncara por áreas, Paris",
          "**3. Geometría**\nplan `:geometria`, que arranca\ndel mejor `:conjunto`",
          "**4. FEM**\n3 mejores casos, «Celda completa»\n`--Lp 0.4 --paris`",
          "**5. Incertidumbre del modelo**\n«Datos y Monte Carlo», paso 2\n`mc_acoplado.jl`",
          "**6. Transferibilidad**\n«Datos y Monte Carlo», paso 3\ny `validacion013/`"]
    h = alto(tx[1]; fs = 13)
    xs = (130, 400, 670)
    c = Vector{Caja}(undef, 6)
    for k in 1:3
        c[k] = caja!(F, xs[k], 10, 250, tx[k]; h, fs = 13)
        c[7-k] = caja!(F, xs[k], 10 + h + 44, 250, tx[7-k]; h, fs = 13, tipo = k == 1 ? :datos : :proc)
    end
    flecha!(F, der(c[1]), izq(c[2])); flecha!(F, der(c[2]), izq(c[3]))
    flecha!(F, abajo(c[3]), arriba(c[4]))
    flecha!(F, izq(c[4]), der(c[5])); flecha!(F, izq(c[5]), der(c[6]))
    F.h = bajo(c[6], 10)
    F
end

function cadena_modelo()
    F = Fig("cadena_modelo", 800, 0)
    a = caja!(F, 105, 10, 190, "**Aire**\nρ_{0}, *c*_{0}, η, γ, Pr\ncap. 3")
    b = caja!(F, 390, 10, 300, "**Núcleo poroso**\nρ_{eq}(ω), *K*_{eq}(ω) (JCAL) y Biot\ncap. 4")
    c = caja!(F, 670, 10, 250, "**Cara de la placa**\n1/*Z*_{f} = τ/*Z*_{r} + (1 − τ)/(iω*m*)\ncap. 5")
    pl = caja!(F, 620, bajo(c, 44), 340, "**Losa sobre el plenum**\ncolumnas: α = ∑ *w*_{j} α(*d*_{j}) (cap. 6)\no cavidad acoplada con Floquet (cap. 7)")
    e = caja!(F, 200, pl.y - pl.h / 2, 300, "**Promedio angular**\nParis 0–78° o ponderado\ncap. 2"; h = pl.h)
    f = caja!(F, 200, bajo(e, 44), 300, "**α por banda**\nficha (octavas) y aula (tercios)"; tipo = :datos, h = alto("a\nb\nc"))
    g = caja!(F, 620, f.y - f.h / 2, 340, "**Ajuste conjunto**\nfrente a la ficha ISO 354 y al residuo\ncaps. 8 y 9")
    h = caja!(F, 620, bajo(g, 44), 340, "**FEM 2D**: el mismo plenum por otra vía;\ncomprueba el ajuste (caps. 10 y 11)"; tipo = :ext)
    flecha!(F, der(a), izq(b)); flecha!(F, der(b), izq(c))
    flecha!(F, abajo(c), (c.x, pl.y - pl.h / 2))
    flecha!(F, izq(pl), der(e))
    flecha!(F, abajo(e), arriba(f))
    flecha!(F, der(f), izq(g))
    flecha!(F, arriba(h), abajo(g); disc = true)
    F.h = bajo(h, 10)
    F
end
