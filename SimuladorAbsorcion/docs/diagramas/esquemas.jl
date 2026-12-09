# esquemas.jl: esquemas físicos de la documentación técnica (cara, reacción, forjado, cortes, celda de CavAc, Floquet).
# Lo incluye diagramas.jl. No están a escala; las proporciones son las de las figuras del documento LaTeX.

function cara_areas_esq()
    F = Fig("cara_areas", 760, 280)
    xl, xr = 70.0, 690.0
    rect!(F, xl, 20, xr - xl, 65; clase = "aula")
    texto!(F, 380, 52, "aula: presión *p*_{aula}, velocidad media de la cara *v̄*"; fs = 14)
    for k in 0:3
        x0 = xl + 155k
        rect!(F, x0, 85, 34, 50; clase = "rendija")
        rect!(F, x0 + 34, 85, 121, 50; clase = "piel")
        linea!(F, (x0, 85), (x0, 135); clase = "borde")
        linea!(F, (x0 + 34, 85), (x0 + 34, 135); clase = "borde")
        camino!(F, "M$(x0 + 1),122 Q$(x0 + 17),86 $(x0 + 33),122"; clase = "azul")
        flecha!(F, (x0 + 17, 133), (x0 + 17, 108); clase = "azul", punta = "p-azul")
    end
    texto!(F, xl + 94, 110, "piel pintada\nmasa *m*"; fs = 12)
    rect!(F, xl, 135, xr - xl, 70; clase = "losa")
    texto!(F, 380, 170, "núcleo poroso (capa exacta): presión *p*_{r}, velocidad *v*_{r} = *v̄*"; fs = 14)
    rect!(F, xl, 20, xr - xl, 185; clase = "borde")
    linea!(F, (xl, 85), (xr, 85); clase = "borde"); linea!(F, (xl, 135), (xr, 135); clase = "borde")
    x2 = xl + 310
    cota!(F, (x2, 222), (x2 + 34, 222), "*b*"; lado = :abajo)
    cota!(F, (x2, 252), (x2 + 155, 252), "*a* = *b*/τ"; lado = :abajo)
    cota!(F, (712, 85), (712, 135), "*t*"; lado = :der)
    flecha!(F, (30, 92), (30, 128); clase = "cota", punta = "punta-cota"); texto!(F, 22, 116, "*z*"; fs = 13, anchor = "end", centrar_v = false)
    flecha!(F, (30, 92), (60, 92); clase = "cota", punta = "punta-cota"); texto!(F, 45, 84, "ξ"; fs = 13, centrar_v = false)
    F
end

function reaccion_esq()
    F = Fig("reaccion", 790, 262)
    pat = rayado(F)
    tipos = [("azul", "p-azul", "`:local`", "losa local, cavidad local", "*k*_{x} = 0 en todo"),
             ("verde", "p-verde", "`:cavity_local` (por defecto)", "losa extendida, cavidad local: aula", "cavidad tabicada"),
             ("rojo", "p-rojo", "`:extended`", "losa y cavidad extendidas: ficha", "sin tabiques")]
    for (i, (cl, pc, tit, sub, nota)) in enumerate(tipos)
        x0 = 10 + 270(i - 1)
        rect!(F, x0, 30, 240, 65; clase = "aula")
        rect!(F, x0, 95, 240, 23; extra = "fill=\"$pat\"")
        rect!(F, x0, 118, 240, 82; clase = "plenum")
        rect!(F, x0, 200, 240, 8; clase = "forjado")
        rect!(F, x0, 95, 240, 113; clase = "borde"); linea!(F, (x0, 118), (x0 + 240, 118); clase = "borde")
        texto!(F, x0 + 4, 20, "incidente, θ"; fs = 12, anchor = "start", centrar_v = false)
        linea!(F, (x0 + 95, 40), (x0 + 95, 95); clase = "guia")
        flecha!(F, (x0 + 25, 36), (x0 + 94, 95); clase = "gris", punta = "p-gris")
        texto!(F, x0 + 234, 62, nota; fs = 12, anchor = "end", clase = "suave")
        texto!(F, x0 + 234, 110, "losa"; fs = 11.5, anchor = "end", halo = true, centrar_v = false)
        texto!(F, x0 + 234, 194, "plenum"; fs = 11.5, anchor = "end", halo = true, centrar_v = false)
        if i < 3
            foreach(x -> linea!(F, (x0 + x, 118), (x0 + x, 200); clase = "tabique"), (48, 96, 144, 192))
            foreach(x -> flecha!(F, (x0 + x, 125), (x0 + x, 194); clase = cl, punta = pc, doble = true), (72, 120, 168))
        end
        if i == 1
            foreach(x -> flecha!(F, (x0 + x, 97), (x0 + x, 117); clase = cl, punta = pc), (72, 120))
        else
            foreach(x -> flecha!(F, (x0 + x, 97), (x0 + x + 16, 117); clase = cl, punta = pc), (96, 124))
        end
        if i == 3
            flecha!(F, (x0 + 14, 122), (x0 + 48, 196), (x0 + 82, 122), (x0 + 116, 196), (x0 + 148, 124); clase = cl, punta = pc)
            texto!(F, x0 + 196, 150, "*k*_{zc} =\n√(*k*_{c}² − *k*_{x}²)"; fs = 11.5, halo = true)
        end
        texto!(F, x0 + 120, 230, tit; fs = 14, centrar_v = false)
        texto!(F, x0 + 120, 249, sub; fs = 12, clase = "suave", centrar_v = false)
    end
    F
end

function forjado_esq()
    F = Fig("forjado", 760, 0)
    # (a) planta vista desde abajo
    M = 78.0; ox, oy = 225.0, 40.0; ab, at = 0.72M, 0.40M
    rect!(F, ox, oy, 4M, 3M; clase = "forjado2")
    for i in 0:3, j in 0:2
        cx, cy = ox + (i + 0.5)M, oy + (j + 0.5)M
        A = (cx - ab / 2, cy - ab / 2); B = (cx + ab / 2, cy - ab / 2); C = (cx + ab / 2, cy + ab / 2); D = (cx - ab / 2, cy + ab / 2)
        a = (cx - at / 2, cy - at / 2); b = (cx + at / 2, cy - at / 2); c = (cx + at / 2, cy + at / 2); d = (cx - at / 2, cy + at / 2)
        poli!(F, [A, B, b, a]; clase = "forjado"); poli!(F, [B, C, c, b]; clase = "forjado")
        poli!(F, [C, D, d, c]; clase = "forjado"); poli!(F, [D, A, a, d]; clase = "forjado")
        poli!(F, [a, b, c, d]; clase = "forjado3")
        add!(F, "<path class=\"cota\" d=\"M$(num(A[1])),$(num(A[2])) L$(num(a[1])),$(num(a[2])) M$(num(B[1])),$(num(B[2])) L$(num(b[1])),$(num(b[2])) M$(num(C[1])),$(num(C[2])) L$(num(c[1])),$(num(c[2])) M$(num(D[1])),$(num(D[2])) L$(num(d[1])),$(num(d[2]))\"/>")
        rect!(F, A[1], A[2], ab, ab; clase = "cota")
    end
    rect!(F, ox, oy, 4M, 3M; clase = "borde")
    cota!(F, (ox + M, oy - 12), (ox + 2M, oy - 12), "*M*")
    cx0 = ox + 1.5M
    cota!(F, (cx0 - ab / 2, oy + 3M + 14), (cx0 + ab / 2, oy + 3M + 14), "*a*_{b}"; lado = :abajo)
    cx1, cy1 = ox + 2.5M, oy + 0.5M
    cota!(F, (cx1 - at / 2, cy1), (cx1 + at / 2, cy1), "*a*_{t}")
    ya = oy + 2.5M
    linea!(F, (ox - 14, ya), (ox + 4M + 14, ya); clase = "rojo-disc")
    texto!(F, ox + 4M + 20, ya + 4, "A–A"; fs = 13, anchor = "start", clase = "t-rojo", centrar_v = false)
    guia(p, q, s, anchor) = (linea!(F, p, q; clase = "cota"); circulo!(F, q..., 2.5; clase = "p-gris");
                             texto!(F, p[1] + (anchor == "end" ? -5 : 5), p[2], s; fs = 12.5, anchor))
    guia((200, 70), (ox + 0.5M, oy + 0.5M), "fondo del casetón\n(a *d*_{A})", "end")
    guia((200, 160), (ox + M, oy + 1.5M), "nervio\n(a *d*_{2})", "end")
    guia((570, 70), (ox + 3.5M + (ab + at) / 4, oy + 0.5M), "pared inclinada\n(transición)", "start")
    texto!(F, 380, oy + 3M + 56, "(a) forjado visto desde abajo, sin falso techo"; fs = 14, peso = "700")

    # (b) corte del conjunto
    y0 = oy + 3M + 90
    ys, yv, yr, yt = y0 + 22, y0 + 46, y0 + 132, y0 + 252
    x0 = 120.0; mod = 190.0; W = 3mod
    rect!(F, x0, ys, W, yt - ys; clase = "plenum")
    pts = [(x0, ys), (x0 + W, ys), (x0 + W, yr)]
    for k in 2:-1:0
        xk = x0 + k * mod
        append!(pts, [(xk + 0.86mod, yr), (xk + 0.70mod, yv), (xk + 0.30mod, yv), (xk + 0.14mod, yr)])
    end
    push!(pts, (x0, yr))
    poli!(F, pts; clase = "forjado")
    add!(F, "<polyline class=\"borde\" fill=\"none\" points=\"" * join(("$(num(p[1])),$(num(p[2]))" for p in pts[3:end]), " ") * "\"/>")
    for xc in (x0 + mod, x0 + 2mod)
        linea!(F, (xc, yr), (xc, yt); clase = "cota")
    end
    linea!(F, (x0 + 0.5mod, yv), (x0 + 0.5mod, yt); clase = "cota")
    rect!(F, x0, yt, W, 7; clase = "losa"); rect!(F, x0, yt, W, 7; clase = "borde")
    foreach(x -> rect!(F, x - 2, yt + 7, 4, 5; clase = "forjado2"), x0 .+ (0:4) .* (W / 4))
    rect!(F, x0, yt + 12, W, 70; clase = "aula")
    flecha!(F, (x0 + 120, yt + 74), (x0 + 175, yt + 20); clase = "azul", punta = "p-azul")
    flecha!(F, (x0 + 205, yt + 20), (x0 + 260, yt + 74); clase = "azul", punta = "p-azul")
    texto!(F, x0 + 380, yt + 50, "aula"; fs = 14)
    texto!(F, x0 + W - 8, yt + 28, "placas de 600 × 600 sobre perfilería vista"; fs = 12, anchor = "end", clase = "suave")
    texto!(F, x0 + mod, yr - 32, "nervio"; fs = 12.5)
    texto!(F, x0 + 1.5mod, yv + 34, "casetón\n(bóveda)"; fs = 12.5)
    texto!(F, x0 + 1.5mod, yr + 62, "plenum (aire, pérdidas δ)"; fs = 13, halo = true)
    texto!(F, x0 + 2mod + 6, yr + 30, "cuelgues"; fs = 12.5, anchor = "start", halo = true)
    texto!(F, x0 + W - 8, ys + 15, "corte A–A"; fs = 12.5, anchor = "end", clase = "t-rojo", centrar_v = false)
    cota!(F, (x0 + mod, ys - 12), (x0 + 2mod, ys - 12), "*M*")
    linea!(F, (x0 - 75, yv), (x0 + 0.30mod, yv); clase = "guia")
    linea!(F, (x0 - 40, yr), (x0, yr); clase = "guia")
    cota!(F, (x0 - 30, yt), (x0 - 30, yr), "*d*_{2}"; lado = :izq)
    cota!(F, (x0 - 65, yt), (x0 - 65, yv), "*d*_{A}"; lado = :izq)
    texto!(F, 380, yt + 110, "(b) conjunto cortado por el centro de una fila de casetones"; fs = 14, peso = "700")
    F.h = yt + 126
    F
end

function cortes_esq()
    F = Fig("cortes", 700, 0)
    s = 45.0; ox = 125.0
    dII, dAA, zt = 1.86, 3.20, 3.6
    X(u) = ox + u * s
    function panel(ytop, titulo, perfil)
        oy = ytop + 30 + zt * s
        Y(v) = oy - v * s
        texto!(F, ox, ytop + 14, titulo; fs = 14, anchor = "start", peso = "700", centrar_v = false)
        rect!(F, X(0), Y(dAA), 12s, (dAA - 0.12)s; clase = "plenum")
        if perfil === nothing
            return oy, Y
        end
        pts = [(X(0), Y(zt)); [(X(u), Y(v)) for (u, v) in perfil]; (X(12), Y(zt))]
        poli!(F, pts; clase = "forjado")
        add!(F, "<polyline class=\"borde\" fill=\"none\" points=\"" * join(("$(num(p[1])),$(num(p[2]))" for p in pts[2:end-1]), " ") * "\"/>")
        rect!(F, X(0), Y(0.12), 12s, 0.12s; clase = "losa")
        oy, Y
    end
    # (a)
    pa = [(0, dII), (0.468, dII), (2.45, dAA), (9.55, dAA), (11.532, dII), (12, dII)]
    oy, Y = panel(0, "(a) corte geométrico A–A por el centro del casetón", pa)
    texto!(F, X(6), Y(3.4), "forjado"; fs = 12.5)
    texto!(F, X(6), Y(1.0), "plenum"; fs = 13)
    cota!(F, (X(-0.35), Y(0.12)), (X(-0.35), Y(dII)), "*d*_{2}"; lado = :izq)
    cota!(F, (X(-1.1), Y(0.12)), (X(-1.1), Y(dAA)), "*d*_{A}"; lado = :izq)
    yc = oy + 14
    for (u1, u2) in ((0, 0.468), (0.468, 2.45), (2.45, 9.55))
        cota!(F, (X(u1), yc), (X(u2), yc), "")
    end
    texto!(F, X(0.234), yc + 34, "(*M* − *a*_{b})/2"; fs = 12, centrar_v = false)
    texto!(F, X(1.46), yc + 16, "(*a*_{b} − *a*_{t})/2"; fs = 12, centrar_v = false)
    texto!(F, X(6), yc + 16, "*a*_{t}"; fs = 12, centrar_v = false)
    # (b)
    pb = [(0, dII), (0.9, dII), (3.9, dAA), (8.1, dAA), (11.1, dII), (12, dII)]
    oy, Y = panel(oy + 66, "(b) corte equivalente por áreas: `CavAc` y FEM, celda *L* = 2*L*_{p}", pb)
    linea!(F, (X(6), Y(0)), (X(6), Y(zt)); clase = "rojo-disc")
    texto!(F, X(6) + 7, Y(2.4), "eje de simetría (*x* = *L*_{p})"; fs = 12, anchor = "start", clase = "t-rojo", halo = true)
    texto!(F, X(3), Y(1.0), "semicelda del FEM\n(*x* ∈ [0, *L*_{p}])"; fs = 12.5)
    texto!(F, X(9), Y(1.0), "imagen especular\n(`--mirror`)"; fs = 12.5)
    yc = oy + 14
    for (u1, u2, t) in ((0, 0.9, "*f*_{v}*L*/2"), (0.9, 3.9, "*f*_{2}*L*/2"), (3.9, 8.1, "(1 − *f*_{v} − *f*_{2})*L*"),
                        (8.1, 11.1, "*f*_{2}*L*/2"), (11.1, 12, "*f*_{v}*L*/2"))
        cota!(F, (X(u1), yc), (X(u2), yc), t; lado = :abajo, fs = 12)
    end
    # (c)
    oy, Y = panel(oy + 50, "(c) modelo de columnas (`depth_profile`): α = ∑ *w*_{j} α(*d*_{j})", nothing)
    rect!(F, X(0), Y(zt), 12s, (zt - 0.12)s; clase = "forjado")
    bordes = [0, 1.8, 2.84, 4.80, 6.76, 7.80, 12]
    alturas = [dII; [dII + (dAA - dII) * g for g in (0.0694, 0.33, 0.67, 0.9306)]; dAA]
    for k in 1:6
        rect!(F, X(bordes[k]), Y(alturas[k]), (bordes[k+1] - bordes[k])s, (alturas[k] - 0.12)s; clase = "plenum")
    end
    foreach(u -> linea!(F, (X(u), Y(0.12)), (X(u), Y(zt)); clase = "tabique"), bordes[2:6])
    rect!(F, X(0), Y(zt), 12s, (zt - 0.12)s; clase = "borde")
    rect!(F, X(0), Y(0.12), 12s, 0.12s; clase = "losa")
    texto!(F, X(0.9), Y(0.9), "*w* = *f*_{v}\na *d*_{2}"; fs = 12)
    texto!(F, X(4.8), Y(0.9), "4 columnas de Gauss:\n*w* = *f*_{2}*w*_{k}, *d* = *d*_{2} + (*d*_{A} − *d*_{2}) *g*(*t*_{k})"; fs = 12, halo = true)
    texto!(F, X(9.9), Y(0.9), "*w* = 1 − *f*_{v} − *f*_{2}\na *d*_{A}"; fs = 12)
    F.h = oy + 12
    F
end

function celda_cavac_esq()
    F = Fig("celda_cavac", 745, 0)
    s = 52.0; ox = 100.0; oy = 96.0
    X(u) = ox + u * s; Y(v) = oy - v * s
    pat = rayado(F)
    rect!(F, X(0), Y(1.5), 10s, 1.3s; clase = "aula")
    texto!(F, X(5), Y(0.95), "aula (semiespacio): incidencia exp(−i*k*_{x0}*x*) + órdenes reflejados *R*_{m}"; fs = 14)
    rect!(F, X(0), Y(0.2), 10s, 0.2s; extra = "fill=\"$pat\""); rect!(F, X(0), Y(0.2), 10s, 0.2s; clase = "borde")
    texto!(F, X(10) + 8, Y(0.1), "losa *h*"; fs = 12.5, anchor = "start")
    rect!(F, X(0), Y(0), 10s, 1.6s; clase = "plenum")
    texto!(F, X(5), Y(-0.8), "capa superior común: anchura *L* = 2*L*_{p},\nespesor *d*_{top} = min(*d*_{2}, *d*_{A}), base de Floquet"; fs = 14)
    rect!(F, X(0), Y(-1.6), 10s, 3.0s; clase = "forjado3")
    rect!(F, X(0), Y(-1.6), 1.4s, 3.0s; clase = "forjado"); rect!(F, X(8.6), Y(-1.6), 1.4s, 3.0s; clase = "forjado")
    rect!(F, X(0), Y(-4.4), 10s, 0.2s; clase = "forjado")
    anchos = [3.6, 3.25, 2.9, 2.55, 2.2, 1.9]
    for (k, w) in enumerate(anchos)
        yt = -1.6 - 0.42(k - 1); yb = k == 6 ? -4.4 : -1.6 - 0.42k
        rect!(F, X(5 - w), Y(yt), 2w * s, (yt - yb)s; clase = "plenum")
        rect!(F, X(5 - w), Y(yt), 2w * s, (yt - yb)s; clase = "cota")
    end
    linea!(F, (X(0), Y(0)), (X(0), Y(-4.6)), (X(10), Y(-4.6)), (X(10), Y(0)); clase = "borde")
    texto!(F, X(0.7), Y(-3.1), "nervio\n(rígido)"; fs = 12)
    texto!(F, X(9.3), Y(-3.1), "nervio\n(rígido)"; fs = 12)
    cota!(F, (X(-0.4), Y(0)), (X(-0.4), Y(-1.6)), "*d*_{2}"; lado = :izq)
    cota!(F, (X(-1.0), Y(0)), (X(-1.0), Y(-4.4)), "*d*_{A}"; lado = :izq)
    cota!(F, (X(1.4), Y(-4.95)), (X(8.6), Y(-4.95)), "*w*_{1} = 2*L*_{p}(1 − *f*_{v} − *f*_{2}*s*_{1})"; lado = :abajo)
    cota!(F, (X(3.1), Y(-5.6)), (X(6.9), Y(-5.6)), "*w*_{nc} ≈ 2*L*_{p}(1 − *f*_{v} − *f*_{2})"; lado = :abajo)
    texto!(F, X(10) + 8, Y(-2.6), "bolsillo:\n*n*_{c} rebanadas\ncentradas en *L*/2,\nbase de cosenos"; fs = 12.5, anchor = "start")
    flecha!(F, (X(-1.0), Y(1.45)), (X(-0.35), Y(1.45)); clase = "cota", punta = "punta-cota")
    flecha!(F, (X(-1.0), Y(1.45)), (X(-1.0), Y(0.8)); clase = "cota", punta = "punta-cota")
    texto!(F, X(-0.35) + 4, Y(1.45) + 4, "*x*"; fs = 13, anchor = "start", centrar_v = false)
    texto!(F, X(-1.0) - 5, Y(0.8) + 4, "*y*"; fs = 13, anchor = "end", centrar_v = false)
    F.h = Y(-5.6) + 30
    F
end

function floquet_esq()
    F = Fig("floquet", 760, 0)
    s = 50.0; ox = 120.0; oy = 145.0
    X(u) = ox + u * s; Y(v) = oy - v * s
    pat = rayado(F)
    gid = "evan-" * F.nombre
    push!(F.defs, "<linearGradient id=\"$gid\" x1=\"0\" y1=\"1\" x2=\"0\" y2=\"0\"><stop offset=\"0\" style=\"stop-color:var(--d-evan,#fbe3c4)\"/>" *
                  "<stop offset=\"1\" style=\"stop-color:var(--d-evan,#fbe3c4);stop-opacity:0\"/></linearGradient>")
    rect!(F, X(0), Y(0.55), 10.4s, 0.55s; extra = "fill=\"url(#$gid)\"")
    rect!(F, X(0), Y(0), 10.4s, 0.3s; extra = "fill=\"$pat\""); rect!(F, X(0), Y(0), 10.4s, 0.3s; clase = "borde")
    foreach(u -> linea!(F, (X(u), Y(-0.5)), (X(u), Y(0.1)); clase = "borde"), (0, 2.6, 5.2, 7.8, 10.4))
    cota!(F, (X(2.6), Y(-0.65)), (X(5.2), Y(-0.65)), "*L* = 2*L*_{p}"; lado = :abajo)
    texto!(F, X(7.8), Y(-0.85), "techo periódico (losa + plenum)"; fs = 12.5, clase = "suave")
    linea!(F, (X(5.2), Y(0)), (X(5.2), Y(2.5)); clase = "guia")
    flecha!(F, (X(3.0), Y(2.2)), (X(5.15), Y(0.05)); clase = "gris", punta = "p-gris")
    texto!(F, X(3.0), Y(2.2) - 8, "incidente, 45°"; fs = 12.5, centrar_v = false)
    flecha!(F, (X(5.25), Y(0.05)), (X(7.2), Y(2.0)); clase = "azul", punta = "p-azul")
    texto!(F, X(7.25) + 4, Y(2.0) - 2, "*m* = 0 (especular)\n45°"; fs = 12.5, anchor = "start", clase = "t-azul", centrar_v = false)
    flecha!(F, (X(5.18), Y(0.05)), (X(4.87), Y(2.2)); clase = "verde", punta = "p-verde")
    texto!(F, X(4.87), Y(2.2) - 25, "*m* = −1\n−8,6°"; fs = 12.5, clase = "t-verde", centrar_v = false)
    texto!(F, X(7.75), Y(0.95), "evanescentes (franja naranja):\n*m* = +1 decae en ≈ 9 cm,\n*m* = −2 en ≈ 0,9 m (casi rasante)"; fs = 12.5, anchor = "start")
    texto!(F, X(5.2), Y(-1.5), "(a) ondas en el aula"; fs = 14, peso = "700")

    # (b) plano (kx, ky)
    k = 14.0; bx = X(5.2); by = Y(-1.5) + 190
    Xk(u) = bx + u * k; Yk(v) = by - v * k
    r = 9.159k
    camino!(F, "M$(num(bx - r)),$(num(by)) A$(num(r)),$(num(r)) 0 0 1 $(num(bx + r)),$(num(by)) Z"; clase = "plenum")
    camino!(F, "M$(num(bx - r)),$(num(by)) A$(num(r)),$(num(r)) 0 0 1 $(num(bx + r)),$(num(by))"; clase = "azul")
    flecha!(F, (Xk(-18.6), by), (Xk(23.6), by); clase = "cota", punta = "punta-cota")
    flecha!(F, (bx, Yk(-0.4)), (bx, Yk(11.2)); clase = "cota", punta = "punta-cota")
    texto!(F, Xk(23.6) + 5, by + 4, "*k*_{x}"; fs = 13, anchor = "start", centrar_v = false)
    texto!(F, bx, Yk(11.2) - 6, "*k*_{y}"; fs = 13, centrar_v = false)
    texto!(F, Xk(6.0), Yk(7.6), "|**k**| = *k*"; fs = 12.5, anchor = "start", clase = "t-azul", centrar_v = false)
    texto!(F, Xk(9.159), by + 32, "*k*"; fs = 12.5, centrar_v = false)
    flecha!(F, (bx, by), (Xk(6.477), Yk(6.477)); clase = "azul", punta = "p-azul")
    linea!(F, (Xk(6.477), by), (Xk(6.477), Yk(6.477)); clase = "azul disc")
    flecha!(F, (bx, by), (Xk(-1.377), Yk(9.055)); clase = "verde", punta = "p-verde")
    linea!(F, (Xk(-1.377), by), (Xk(-1.377), Yk(9.055)); clase = "verde disc")
    texto!(F, Xk(6.477) + 6, Yk(3.2), "*k*_{y0}"; fs = 12.5, anchor = "start", clase = "t-azul")
    texto!(F, Xk(-1.377) - 6, Yk(4.5), "*k*_{y,−1}"; fs = 12.5, anchor = "end", clase = "t-verde")
    for (kx, m) in ((-17.085, -3), (-9.231, -2), (-1.377, -1), (6.477, 0), (14.330, 1), (22.184, 2))
        circulo!(F, Xk(kx), by, 5; clase = m in (-1, 0) ? "punto" : "hueco")
        texto!(F, Xk(kx), by + 20, "*m* = $(m < 0 ? "−" : "")$(abs(m))"; fs = 12.5, centrar_v = false)
    end
    cota!(F, (Xk(6.477), by + 44), (Xk(14.330), by + 44), "2π/*L*"; lado = :abajo)
    texto!(F, Xk(17.5), Yk(3.6), "evanescentes:\n*k*_{ym} = −i√(*k*_{xm}² − *k*²)"; fs = 12.5)
    texto!(F, Xk(-14.5), Yk(3.6), "evanescentes"; fs = 12.5)
    texto!(F, bx, by + 92, "(b) construcción en el plano (*k*_{x}, *k*_{y})"; fs = 14, peso = "700")
    F.h = by + 108
    F
end
