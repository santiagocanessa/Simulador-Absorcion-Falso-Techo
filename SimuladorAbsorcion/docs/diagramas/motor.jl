# motor.jl: primitivas SVG de los diagramas de la web (cajas, flechas, cotas, texto con subíndices).
# Lo incluye diagramas.jl. El color y la fuente salen de clases CSS con variables (estilo.css), así siguen el tema de la página.

const FS = 14.0          # tamaño de letra de las cajas [px]
const LH = 1.34          # interlineado (en FS)
const PAD = 9.0          # margen vertical de una caja [px]

mutable struct Fig
    nombre::String
    w::Float64
    h::Float64
    partes::Vector{String}
    defs::Vector{String}
end
Fig(nombre, w, h) = Fig(nombre, w, h, String[], String[])

struct Caja
    x::Float64      # centro
    y::Float64
    w::Float64
    h::Float64
end
arriba(b) = (b.x, b.y - b.h / 2)
abajo(b) = (b.x, b.y + b.h / 2)
der(b) = (b.x + b.w / 2, b.y)
izq(b) = (b.x - b.w / 2, b.y)
bajo(b, sep = 24) = b.y + b.h / 2 + sep          # borde superior de la caja siguiente

num(x) = string(round(x; digits = 1))
esc(s) = replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")
add!(F, s) = (push!(F.partes, s); F)

# ---------------------------------------------------------------- texto
# Marcado: `código`, **negrita**, *cursiva*, _{subíndice}, ^{superíndice}.
struct Trozo
    txt::String
    code::Bool
    bold::Bool
    ital::Bool
    pos::Symbol      # :normal, :sub, :sup
end

function trozos(s::AbstractString)
    out = Trozo[]
    code = bold = ital = false
    buf = IOBuffer()
    cerrar(pos = :normal) = (t = String(take!(buf)); isempty(t) || push!(out, Trozo(t, code, bold, ital, pos)))
    c = collect(s); i = 1
    while i <= length(c)
        ch = c[i]
        if ch == '`'
            cerrar(); code = !code; i += 1
        elseif code
            print(buf, ch); i += 1
        elseif ch == '*' && i < length(c) && c[i+1] == '*'
            cerrar(); bold = !bold; i += 2
        elseif ch == '*'
            cerrar(); ital = !ital; i += 1
        elseif (ch == '_' || ch == '^') && i < length(c) && c[i+1] == '{'
            cerrar()
            j = findnext(==('}'), c, i + 2)
            push!(out, Trozo(String(c[i+2:j-1]), false, bold, ital, ch == '_' ? :sub : :sup))
            i = j + 1
        else
            print(buf, ch); i += 1
        end
    end
    cerrar()
    out
end

# Anchura aproximada (Lato ~0,53 em, mono 0,60 em) para avisar si un texto no cabe
anchura(s, fs = FS) = sum((t.code ? 0.60 : 0.53) * fs * (t.pos == :normal ? 1 : 0.72) * length(t.txt)
                          for t in trozos(s); init = 0.0)

function tspans(s, fs)
    io = IOBuffer(); vuelta = 0.0
    for t in trozos(s)
        at = String[]
        t.code && push!(at, "class=\"mono\"")
        t.bold && push!(at, "font-weight=\"700\"")
        t.ital && push!(at, "font-style=\"italic\"")
        dy = vuelta
        if t.pos == :sub
            dy += 0.26fs; vuelta = -0.26fs; push!(at, "font-size=\"$(num(0.72fs))\"")
        elseif t.pos == :sup
            dy -= 0.36fs; vuelta = 0.36fs; push!(at, "font-size=\"$(num(0.72fs))\"")
        else
            vuelta = 0.0
        end
        dy != 0 && push!(at, "dy=\"$(num(dy))\"")
        print(io, "<tspan", isempty(at) ? "" : " " * join(at, " "), ">", esc(t.txt), "</tspan>")
    end
    String(take!(io))
end

# Texto suelto; lineas separadas por \n, (x, y) = centro del bloque si centrar_v, si no la primera línea base
function texto!(F, x, y, s; fs = FS - 1, anchor = "middle", clase = "", halo = false, centrar_v = true, peso = "")
    lineas = split(s, '\n')
    lh = LH * fs
    y0 = centrar_v ? y - (length(lineas) - 1) * lh / 2 + 0.34fs : y
    cl = strip(join(filter(!isempty, [clase, halo ? "halo" : ""]), " "))
    for (k, l) in enumerate(lineas)
        add!(F, "<text x=\"$(num(x))\" y=\"$(num(y0 + (k - 1) * lh))\" font-size=\"$(num(fs))\" text-anchor=\"$anchor\"" *
                (isempty(cl) ? "" : " class=\"$cl\"") * (isempty(peso) ? "" : " font-weight=\"$peso\"") *
                ">" * tspans(l, fs) * "</text>")
    end
end

# ---------------------------------------------------------------- cajas
alto(s; fs = FS) = length(split(s, '\n')) * LH * fs + 2PAD

# tipo: :proc, :datos (entrada/salida), :arch (fichero), :dec (decisión), :ext (proceso aparte), :fin
function caja!(F, x, ytop, w, s; tipo = :proc, h = nothing, fs = FS)
    tipo == :arch && (s = join(("`" * l * "`" for l in split(s, '\n')), "\n"))
    fs2 = tipo == :arch ? fs - 1 : fs
    h === nothing && (h = alto(s; fs = fs2) + (tipo == :dec ? 22 : 0))
    x0, y0 = x - w / 2, ytop
    if tipo == :dec
        add!(F, "<polygon class=\"dec\" points=\"$(num(x)),$(num(y0)) $(num(x0 + w)),$(num(y0 + h / 2)) $(num(x)),$(num(y0 + h)) $(num(x0)),$(num(y0 + h / 2))\"/>")
    elseif tipo == :arch
        d = 11
        add!(F, "<path class=\"arch\" d=\"M$(num(x0)),$(num(y0)) H$(num(x0 + w - d)) L$(num(x0 + w)),$(num(y0 + d)) V$(num(y0 + h)) H$(num(x0)) Z\"/>")
        add!(F, "<path class=\"arch-pliegue\" d=\"M$(num(x0 + w - d)),$(num(y0)) V$(num(y0 + d)) H$(num(x0 + w))\"/>")
    else
        rx = tipo in (:datos, :fin) ? min(h / 2, 20) : 7
        add!(F, "<rect class=\"$(tipo)\" x=\"$(num(x0))\" y=\"$(num(y0))\" width=\"$(num(w))\" height=\"$(num(h))\" rx=\"$(num(rx))\"/>")
    end
    lim = tipo == :dec ? 0.62w : w - 18
    for l in split(s, '\n')
        a = anchura(l, fs2)
        a > lim && @warn "Diagrama $(F.nombre): texto ancho ($(round(Int, a)) > $(round(Int, lim)) px)" l
    end
    texto!(F, x, y0 + h / 2, s; fs = fs2)
    Caja(x, y0 + h / 2, w, h)
end

# ---------------------------------------------------------------- flechas
# Polilínea con esquinas redondeadas y punta en el último punto
function trazo(pts; r = 8.0)
    io = IOBuffer()
    print(io, "M$(num(pts[1][1])),$(num(pts[1][2]))")
    for k in 2:length(pts)-1
        p0, p1, p2 = pts[k-1], pts[k], pts[k+1]
        l1 = hypot(p1[1] - p0[1], p1[2] - p0[2]); l2 = hypot(p2[1] - p1[1], p2[2] - p1[2])
        rr = min(r, l1 / 2, l2 / 2)
        a = (p1[1] - (p1[1] - p0[1]) / l1 * rr, p1[2] - (p1[2] - p0[2]) / l1 * rr)
        b = (p1[1] + (p2[1] - p1[1]) / l2 * rr, p1[2] + (p2[2] - p1[2]) / l2 * rr)
        print(io, " L$(num(a[1])),$(num(a[2])) Q$(num(p1[1])),$(num(p1[2])) $(num(b[1])),$(num(b[2]))")
    end
    print(io, " L$(num(pts[end][1])),$(num(pts[end][2]))")
    String(take!(io))
end

function punta!(F, p, q; clase = "punta", largo = 9.0, ancho = 4.6)
    dx, dy = q[1] - p[1], q[2] - p[2]; l = hypot(dx, dy); ux, uy = dx / l, dy / l
    b = (q[1] - ux * largo, q[2] - uy * largo)
    add!(F, "<polygon class=\"$clase\" points=\"$(num(q[1])),$(num(q[2])) $(num(b[1] - uy * ancho)),$(num(b[2] + ux * ancho)) $(num(b[1] + uy * ancho)),$(num(b[2] - ux * ancho))\"/>")
end

# etq: texto junto al tramo `tramo` (1 = el primero); lado :arriba, :abajo, :izq, :der
function flecha!(F, pts...; disc = false, etq = nothing, tramo = 1, lado = :arriba, frac = 0.5,
                 clase = "linea", punta = "punta", doble = false)
    pts = [(Float64(p[1]), Float64(p[2])) for p in pts]
    fin = pts[end]; prev = pts[end-1]
    l = hypot(fin[1] - prev[1], fin[2] - prev[2])
    corte(p, q) = (q[1] - (q[1] - p[1]) / hypot(q[1] - p[1], q[2] - p[2]) * 7, q[2] - (q[2] - p[2]) / hypot(q[1] - p[1], q[2] - p[2]) * 7)
    pts2 = copy(pts); pts2[end] = corte(prev, fin)
    doble && (pts2[1] = corte(pts[2], pts[1]))
    add!(F, "<path class=\"$clase$(disc ? " disc" : "")\" d=\"$(trazo(pts2))\"/>")
    punta!(F, prev, fin; clase = punta)
    doble && punta!(F, pts[2], pts[1]; clase = punta)
    if etq !== nothing
        p, q = pts[tramo], pts[tramo+1]
        m = (p[1] + (q[1] - p[1]) * frac, p[2] + (q[2] - p[2]) * frac)
        dx, dy, anchor = lado == :arriba ? (0, -7, "middle") : lado == :abajo ? (0, 15, "middle") :
                         lado == :izq ? (-7, 4, "end") : (7, 4, "start")
        texto!(F, m[1] + dx, m[2] + dy, etq; fs = 12, anchor, clase = "suave", halo = true, centrar_v = false)
    end
end

# Cota con flechas en los dos extremos y texto
function cota!(F, p, q, s; lado = :arriba, fs = 12.5, clase = "cota")
    add!(F, "<path class=\"$clase\" d=\"M$(num(p[1])),$(num(p[2])) L$(num(q[1])),$(num(q[2]))\"/>")
    punta!(F, q, p; clase = "punta-cota", largo = 7, ancho = 3.4)
    punta!(F, p, q; clase = "punta-cota", largo = 7, ancho = 3.4)
    m = ((p[1] + q[1]) / 2, (p[2] + q[2]) / 2)
    dx, dy, anchor = lado == :arriba ? (0, -6, "middle") : lado == :abajo ? (0, 15, "middle") :
                     lado == :izq ? (-6, 4, "end") : (6, 4, "start")
    texto!(F, m[1] + dx, m[2] + dy, s; fs, anchor, centrar_v = false)
end

# ---------------------------------------------------------------- formas libres
rect!(F, x, y, w, h; clase = "", rx = 0, extra = "") =
    add!(F, "<rect class=\"$clase\" x=\"$(num(x))\" y=\"$(num(y))\" width=\"$(num(w))\" height=\"$(num(h))\"" *
            (rx > 0 ? " rx=\"$(num(rx))\"" : "") * (isempty(extra) ? "" : " " * extra) * "/>")
poli!(F, pts; clase = "") = add!(F, "<polygon class=\"$clase\" points=\"" * join(("$(num(p[1])),$(num(p[2]))" for p in pts), " ") * "\"/>")
linea!(F, pts...; clase = "linea") = add!(F, "<path class=\"$clase\" d=\"" * trazo(collect(pts); r = 0) * "\"/>")
camino!(F, d; clase = "linea") = add!(F, "<path class=\"$clase\" d=\"$d\"/>")
circulo!(F, x, y, r; clase = "") = add!(F, "<circle class=\"$clase\" cx=\"$(num(x))\" cy=\"$(num(y))\" r=\"$(num(r))\"/>")

# Rayado (material poroso); id único por figura
function rayado(F, clase = "rayado")
    id = "ray-" * F.nombre
    push!(F.defs, "<pattern id=\"$id\" width=\"7\" height=\"7\" patternUnits=\"userSpaceOnUse\" patternTransform=\"rotate(45)\">" *
                  "<rect width=\"7\" height=\"7\" class=\"losa\"/><line x1=\"0\" y1=\"0\" x2=\"0\" y2=\"7\" class=\"$clase\"/></pattern>")
    "url(#$id)"
end

# ---------------------------------------------------------------- salida
const ESTILO = """
.dg{font-family:Lato,"Helvetica Neue",Arial,sans-serif}
.dg text{fill:var(--d-texto,#2e3440)}
.dg .mono{font-family:JuliaMono,Consolas,"DejaVu Sans Mono",monospace;font-size:0.93em}
.dg text.suave,.dg .suave{fill:var(--d-suave,#5a6270)}
.dg .halo{paint-order:stroke;stroke:var(--d-fondo,#fff);stroke-width:4px;stroke-linejoin:round}
.dg .proc{fill:var(--d-proc-f,#edf3fb);stroke:var(--d-proc-b,#4f80bd);stroke-width:1.3}
.dg .datos{fill:var(--d-datos-f,#e9f5ec);stroke:var(--d-datos-b,#3c8d5a);stroke-width:1.3}
.dg .dec{fill:var(--d-dec-f,#fdf1e3);stroke:var(--d-dec-b,#c0782a);stroke-width:1.3}
.dg .arch{fill:var(--d-arch-f,#f3f4f6);stroke:var(--d-arch-b,#9aa1ab);stroke-width:1.3}
.dg .arch-pliegue{fill:none;stroke:var(--d-arch-b,#9aa1ab);stroke-width:1.3}
.dg .ext{fill:var(--d-ext-f,#f5eef8);stroke:var(--d-ext-b,#8e5ba8);stroke-width:1.3;stroke-dasharray:5 3}
.dg .fin{fill:var(--d-fondo,#fff);stroke:var(--d-suave,#5a6270);stroke-width:1.3}
.dg .linea{fill:none;stroke:var(--d-linea,#6b7380);stroke-width:1.5}
.dg .disc{stroke-dasharray:6 4}
.dg .punta{fill:var(--d-linea,#6b7380)}
.dg .cota{fill:none;stroke:var(--d-suave,#5a6270);stroke-width:1}
.dg .punta-cota{fill:var(--d-suave,#5a6270)}
.dg .guia{fill:none;stroke:var(--d-suave,#5a6270);stroke-width:1;stroke-dasharray:2 3}
.dg .borde{fill:none;stroke:var(--d-texto,#2e3440);stroke-width:1.2}
.dg .aula{fill:var(--d-aula,#f1f5fb)}
.dg .plenum{fill:var(--d-plenum,#e4eefa)}
.dg .forjado{fill:var(--d-forjado,#c3c8cf)}
.dg .forjado2{fill:var(--d-forjado2,#a7adb6)}
.dg .forjado3{fill:var(--d-forjado3,#d9dde2)}
.dg .losa{fill:var(--d-losa,#f4e6d2)}
.dg .rayado{stroke:var(--d-losa-b,#c99a62);stroke-width:1.3}
.dg .piel{fill:var(--d-piel,#aeb4bc)}
.dg .rendija{fill:var(--d-rendija,#d4e6f7)}
.dg .azul{fill:none;stroke:var(--d-azul,#1f5fa8);stroke-width:2}
.dg .verde{fill:none;stroke:var(--d-verde,#2e8b57);stroke-width:2}
.dg .rojo{fill:none;stroke:var(--d-rojo,#c0392b);stroke-width:2}
.dg .gris{fill:none;stroke:var(--d-linea,#6b7380);stroke-width:2}
.dg .p-azul{fill:var(--d-azul,#1f5fa8)}
.dg .p-verde{fill:var(--d-verde,#2e8b57)}
.dg .p-rojo{fill:var(--d-rojo,#c0392b)}
.dg .p-gris{fill:var(--d-linea,#6b7380)}
.dg text.t-azul{fill:var(--d-azul,#1f5fa8)}
.dg text.t-verde{fill:var(--d-verde,#2e8b57)}
.dg text.t-rojo{fill:var(--d-rojo,#c0392b)}
.dg .rojo-disc{fill:none;stroke:var(--d-rojo,#c0392b);stroke-width:1.6;stroke-dasharray:7 4}
.dg .tabique{fill:none;stroke:var(--d-linea,#6b7380);stroke-width:2}
.dg .evan{fill:var(--d-evan,#fbe3c4)}
.dg .punto{fill:var(--d-texto,#2e3440)}
.dg .hueco{fill:var(--d-fondo,#fff);stroke:var(--d-texto,#2e3440);stroke-width:1.3}
"""

function svg(F)
    io = IOBuffer()
    print(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" class=\"dg\" viewBox=\"0 0 $(num(F.w)) $(num(F.h))\" ",
          "width=\"$(num(F.w))\" height=\"$(num(F.h))\" role=\"img\">\n<style>", ESTILO, "</style>\n")
    isempty(F.defs) || print(io, "<defs>", join(F.defs), "</defs>\n")
    foreach(p -> println(io, p), F.partes)
    print(io, "</svg>\n")
    String(take!(io))
end
