# fem_visual.jl: gráficos del FEM: malla, amplitud de p y |v| (PNG) y animación de presión y velocidad (mp4/gif).
# Los usa fem.jl; las figuras se guardan en la carpeta de salida del FEM.

module FemVisual

using CairoMakie
using Printf
using Statistics: quantile

# Aristas unicas de la malla de triangulos
function _edges(tris::Matrix{Int})
    seen = Set{Tuple{Int,Int}}()
    segs = Tuple{Int,Int}[]
    for r in 1:size(tris, 1), (a, b) in ((1, 2), (2, 3), (3, 1))
        i, j = tris[r, a], tris[r, b]
        key = i < j ? (i, j) : (j, i)
        if !(key in seen)
            push!(seen, key)
            push!(segs, key)
        end
    end
    return segs
end

# Malla en PNG
function plot_mesh(x, y, tris, panel, Lp, h, path)
    segs = _edges(tris)
    pts = Vector{Point2f}(undef, 2 * length(segs))
    for (k, (i, j)) in enumerate(segs)
        pts[2k-1] = Point2f(x[i], y[i])
        pts[2k] = Point2f(x[j], y[j])
    end
    fig = Figure(size = (1200, 1000))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "x [m]", ylabel = "y [m]",
        title = @sprintf("Malla: %d nodos P1, %d triangulos (h = %.4g m)",
                         length(x), size(tris, 1), h))
    linesegments!(ax, pts; color = (:black, 0.55), linewidth = 0.4)
    xa, xb = panel
    lines!(ax, [xa, xb], [0.0, 0.0]; color = :red, linewidth = 4, label = "panel (losa)")
    if xa > 1e-9
        lines!(ax, [0.0, xa], [0.0, 0.0]; color = :orange, linewidth = 4, label = "boca libre")
    end
    if xb < Lp - 1e-9
        lines!(ax, [xb, Lp], [0.0, 0.0]; color = :orange, linewidth = 4)
    end
    axislegend(ax; position = :rb)
    save(path, fig; px_per_unit = 2)
    return path
end

# Campos en los vértices. Convención exp(+i w t): i w rho0 v = -grad p, así que v = i grad(p) / (w rho0)
function _fields(dof, p, gx, gy, f, rho0)
    w = 2pi * f
    pv = p[dof]
    vx = (im / (w * rho0)) .* gx[dof]
    vy = (im / (w * rho0)) .* gy[dof]
    return pv, vx, vy
end

# Un vértice por celda de lado cell (para no saturar el dibujo de vectores)
function _sample(x, y, cell)
    seen = Dict{Tuple{Int,Int},Int}()
    for i in eachindex(x)
        k = (floor(Int, x[i] / cell), floor(Int, y[i] / cell))
        haskey(seen, k) || (seen[k] = i)
    end
    return sort(collect(values(seen)))
end

# Amplitud (PNG) y animacion (mp4/gif) de p y v
function animate_fields(x, y, tris, dof, p, gx, gy, f, theta, rho0, panel,
                        animpath, pngpath, nframes)
    pv, vx, vy = _fields(dof, p, gx, gy, f, rho0)
    verts = Point2f.(x, y)
    xa, xb = panel

    # robusto frente a picos sueltos (esquinas)
    pmax = quantile(abs.(pv), 0.995)
    vamp = sqrt.(abs2.(vx) .+ abs2.(vy))
    vmax = quantile(vamp, 0.995)
    pmax = pmax > 0 ? pmax : 1.0
    vmax = vmax > 0 ? vmax : 1.0

    # PNG de amplitud
    figA = Figure(size = (1500, 700))
    axp = Axis(figA[1, 1]; aspect = DataAspect(), xlabel = "x [m]", ylabel = "y [m]",
        title = @sprintf("|p| [Pa]   f = %.0f Hz, θ = %.0f°", f, theta))
    mp = mesh!(axp, verts, tris; color = Float32.(abs.(pv)), colormap = :viridis,
        colorrange = (0, pmax), shading = NoShading)
    Colorbar(figA[1, 2], mp)
    axv = Axis(figA[1, 3]; aspect = DataAspect(), xlabel = "x [m]",
        title = @sprintf("|v| [m/s]   f = %.0f Hz, θ = %.0f°", f, theta))
    mv = mesh!(axv, verts, tris; color = Float32.(vamp), colormap = :magma,
        colorrange = (0, vmax), shading = NoShading)
    Colorbar(figA[1, 4], mv)
    for ax in (axp, axv)
        lines!(ax, [xa, xb], [0.0, 0.0]; color = :red, linewidth = 3)
    end
    save(pngpath, figA; px_per_unit = 2)

    # Animación
    cell = 0.04
    idx = _sample(x, y, cell)
    sc = 0.9 * cell / vmax                      # vmax: casi una celda
    ns = length(idx)

    ph(k) = cis(2pi * (k - 1) / nframes)
    function frame_values(k)
        e = ph(k)
        pr = Float32.(real.(pv .* e))
        ux = real.(vx .* e)
        uy = real.(vy .* e)
        sp = Float32.(sqrt.(ux .^ 2 .+ uy .^ 2))
        segs = Vector{Point2f}(undef, 2 * ns)
        for (m, i) in enumerate(idx)
            dx, dy = 0.5 * sc * ux[i], 0.5 * sc * uy[i]
            segs[2m-1] = Point2f(x[i] - dx, y[i] - dy)
            segs[2m] = Point2f(x[i] + dx, y[i] + dy)
        end
        return pr, sp, segs
    end

    pr0, sp0, seg0 = frame_values(1)
    cp = Observable(pr0)
    cv = Observable(sp0)
    sg = Observable(seg0)
    tp = Observable("")
    tv = Observable("")

    fig = Figure(size = (1500, 700))
    ax1 = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "x [m]", ylabel = "y [m]", title = tp)
    m1 = mesh!(ax1, verts, tris; color = cp, colormap = :balance,
        colorrange = (-pmax, pmax), shading = NoShading)
    Colorbar(fig[1, 2], m1; label = "p [Pa]")
    ax2 = Axis(fig[1, 3]; aspect = DataAspect(), xlabel = "x [m]", title = tv)
    m2 = mesh!(ax2, verts, tris; color = cv, colormap = :viridis,
        colorrange = (0, vmax), shading = NoShading)
    linesegments!(ax2, sg; color = (:black, 0.85), linewidth = 1.2)
    Colorbar(fig[1, 4], m2; label = "|v| [m/s]  (segmentos: direccion)")
    for ax in (ax1, ax2)
        lines!(ax, [xa, xb], [0.0, 0.0]; color = :red, linewidth = 3)
    end

    record(fig, animpath, 1:nframes; framerate = 24) do k
        pr, sp, segs = frame_values(k)
        cp[] = pr
        cv[] = sp
        sg[] = segs
        wt = 360.0 * (k - 1) / nframes
        tp[] = @sprintf("p(x,y,t)   f = %.0f Hz, θ = %.0f°, ωt = %3.0f°", f, theta, wt)
        tv[] = @sprintf("v(x,y,t)   ωt = %3.0f°", wt)
    end
    return animpath
end

end
