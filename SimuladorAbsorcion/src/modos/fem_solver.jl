# fem_solver.jl: núcleo del FEM: modos de la placa, malla Gmsh, ensamblado y resolución en frecuencia.
# Lo incluye fem.jl. Convención exp(+i w t).

function beam_modes(a::Float64, nm::Int, bcL::Symbol, bcR::Symbol, xl::Vector{Float64};
                    ne::Int=max(240, 8 * nm))
    le = a / ne
    nd = 2 * (ne + 1)
    Kg = zeros(nd, nd)
    Mg = zeros(nd, nd)
    ke = (1 / le^3) .* [12 6le -12 6le;
                        6le 4le^2 -6le 2le^2;
                        -12 -6le 12 -6le;
                        6le 2le^2 -6le 4le^2]
    me = (le / 420) .* [156 22le 54 -13le;
                        22le 4le^2 13le -3le^2;
                        54 13le 156 -22le;
                        -13le -3le^2 -22le 4le^2]
    for e in 1:ne
        r = (2*(e-1)+1):(2*(e-1)+4)
        Kg[r, r] .+= ke
        Mg[r, r] .+= me
    end

    fixed = Int[]
    bcL === :clamped && append!(fixed, (1, 2))
    bcL === :ss && push!(fixed, 1)
    bcR === :clamped && append!(fixed, (nd - 1, nd))
    bcR === :ss && push!(fixed, nd - 1)
    free = setdiff(1:nd, fixed)

    Kr = Kg[free, free]
    Mr = Mg[free, free]
    Lc = cholesky(Symmetric(Mr)).L
    Cm = Symmetric(Lc \ (Kr / Lc'))
    ev = eigen(Cm)
    nm = min(nm, length(ev.values))
    X = Lc' \ ev.vectors[:, 1:nm]          # M1-ortonormales
    lam = max.(ev.values[1:nm], 0.0)

    Phi = zeros(length(xl), nm)
    full = zeros(nd)
    for k in 1:nm
        fill!(full, 0.0)
        full[free] .= X[:, k]
        for (i, x) in enumerate(xl)
            (x < -1e-9 || x > a + 1e-9) && continue
            xc = clamp(x, 0.0, a)
            e = min(floor(Int, xc / le) + 1, ne)
            xi = (xc - (e - 1) * le) / le
            j = 2 * (e - 1)
            N1 = 1 - 3xi^2 + 2xi^3
            N2 = le * (xi - 2xi^2 + xi^3)
            N3 = 3xi^2 - 2xi^3
            N4 = le * (-xi^2 + xi^3)
            Phi[i, k] = N1 * full[j+1] + N2 * full[j+2] + N3 * full[j+3] + N4 * full[j+4]
        end
    end
    return lam, Phi
end

bc_symbol(s::String) = s == "ss" ? :ss : s == "clamped" ? :clamped : :free

# Malla Gmsh

fmt(x::Real) = @sprintf("%.12g", x)

function curve_depth(cfg::FemConfig, s::Real)
    d2 = min(cfg.d2, cfg.dA)
    g = cfg.curve_form == "fit" ? 1 - (1 - s)^cfg.curvep : s^cfg.curvep
    return d2 + (cfg.dA - d2) * g
end

# Perfil del fondo (x, y) de izquierda a derecha sin puntos repetidos (admite fv = 0 y f2 = 0); con mirror se añade su imagen respecto a x = Lp

function bottom_profile(cfg::FemConfig)
    Lv = cfg.fv * cfg.Lp
    Lc = cfg.f2 * cfg.Lp
    d2 = min(cfg.d2, cfg.dA)
    dA = cfg.dA

    pts = Tuple{Float64,Float64}[]
    function add!(x, y)
        if isempty(pts) || hypot(x - pts[end][1], y - pts[end][2]) > 1e-9
            push!(pts, (Float64(x), Float64(y)))
        end
    end

    add!(0.0, -d2)
    add!(Lv, -d2)
    for j in 1:cfg.n_curve-1
        s = j / cfg.n_curve
        add!(Lv + s * Lc, -curve_depth(cfg, s))
    end
    add!(Lv + Lc, -dA)
    add!(cfg.Lp, -dA)

    if cfg.mirror
        half = copy(pts)
        for (x, y) in reverse(half)[2:end]
            add!(2cfg.Lp - x, y)
        end
    end

    length(pts) >= 2 || error("Perfil del fondo degenerado")
    return pts
end

function build_mesh(cfg::FemConfig)
    mkpath(cfg.outdir)
    geo = joinpath(cfg.outdir, "plenum.geo")
    msh = joinpath(cfg.outdir, "plenum.msh")

    Lw = Lcell(cfg)
    Lv = cfg.fv * cfg.Lp
    Lc = cfg.f2 * cfg.Lp
    LA = cfg.Lp - Lv - Lc
    LA > 0 || error("Es necesario fv + f2 < 1")

    prof = bottom_profile(cfg)
    xa, xb = panel_extent(cfg)

    # Techo partido en segmentos: [libre] [panel] [libre]
    xs = [0.0]
    xa > 1e-9 && push!(xs, xa)
    xb < Lw - 1e-9 && push!(xs, xb)
    push!(xs, Lw)
    nseg = length(xs) - 1

    open(geo, "w") do io
        println(io, "// Celda 2D del plenum generada por fem.jl")
        println(io, "SetFactory(\"Built-in\");")
        println(io, "h = ", fmt(cfg.mesh_h), ";")

        println(io, "Point(1) = {0, 0, 0, h};")
        println(io, "Point(2) = {", fmt(Lw), ", 0, 0, h};")

        top_ids = Int[1]
        pid = 3
        for xv in xs[2:end-1]
            println(io, "Point($pid) = {", fmt(xv), ", 0, 0, h};")
            push!(top_ids, pid)
            pid += 1
        end
        push!(top_ids, 2)

        ids = Int[]
        for (x, y) in prof
            println(io, "Point($pid) = {", fmt(x), ", ", fmt(y), ", 0, h};")
            push!(ids, pid)
            pid += 1
        end

        panel_lines = Int[]
        libre_lines = Int[]
        for i in 1:nseg
            lid = 100 + i - 1
            println(io, "Line($lid) = {$(top_ids[i]), $(top_ids[i+1])};")
            xm = 0.5 * (xs[i] + xs[i+1])
            (xa <= xm <= xb) ? push!(panel_lines, lid) : push!(libre_lines, lid)
        end

        rid = 100 + nseg
        println(io, "Line($rid) = {2, $(ids[end])};")

        prev = ids[end]
        lid = rid + 1
        for j in length(ids)-1:-1:1
            println(io, "Line($lid) = {$prev, $(ids[j])};")
            prev = ids[j]
            lid += 1
        end

        println(io, "Line($lid) = {$(ids[1]), 1};")
        left_line = lid

        println(io, "Curve Loop(1) = {", join(100:lid, ", "), "};")
        println(io, "Plane Surface(1) = {1};")

        if cfg.mirror
            # Las dos paredes miden d2 y tienen las mismas divisiones, así los nodos coinciden en y (lo comprueba assemble_plenum para Bloch)
            nw = max(2, ceil(Int, min(cfg.d2, cfg.dA) / cfg.mesh_h) + 1)
            println(io, "Transfinite Curve{$rid, $left_line} = $nw Using Progression 1;")
        end

        println(io, "Physical Curve(\"panel\", 1) = {", join(panel_lines, ", "), "};")
        isempty(libre_lines) ||
            println(io, "Physical Curve(\"libre\", 5) = {", join(libre_lines, ", "), "};")
        println(io, "Physical Curve(\"rigido\", 2) = {", join(rid:(lid-1), ", "), "};")
        println(io, "Physical Curve(\"simetria\", 3) = {$left_line};")
        println(io, "Physical Surface(\"aire\", 4) = {1};")

        println(io, "Mesh.MeshSizeMax = ", fmt(cfg.mesh_h), ";")
        println(io, "Mesh.MeshSizeMin = ", fmt(cfg.mesh_h / 4), ";")
        println(io, "Mesh.Algorithm = 6;")
    end

    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(geo)
        gmsh.model.mesh.generate(2)
        gmsh.write(msh)
    finally
        gmsh.finalize()
    end

    return msh
end

# Ensamblado FEM y operadores de superficie

struct Surface
    idx::Vector{Int}
    x::Vector{Float64}
    Bp::Matrix{Float64}
    Bf::Matrix{Float64}
    Phi::Matrix{Float64}
    lam::Vector{Float64}
    C::Matrix{Float64}
    F0::Matrix{ComplexF64}
    mvec::Vector{Int}
    inpanel::BitVector
end

struct PlenumFEM
    K::SparseMatrixCSC{Float64,Int}
    M::SparseMatrixCSC{Float64,Int}
    surf::Surface
    ndof::Int
    bl_m::Vector{Int}     # dofs maestros de Bloch (pared x = 0)
    bl_s::Vector{Int}     # dofs esclavos de Bloch (pared x = 2Lp)
end
PlenumFEM(K, M, s, n) = PlenumFEM(K, M, s, n, Int[], Int[])

function assemble_plenum(cfg::FemConfig, msh::String)
    model = GmshDiscreteModel(msh)

    Omega = Triangulation(model)
    Gp = BoundaryTriangulation(model, tags="panel")
    local_free = cfg.outside == "local" && has_libre(cfg)
    Gf = local_free ? BoundaryTriangulation(model, tags="libre") : nothing

    order = cfg.order
    reffe = ReferenceFE(lagrangian, Float64, order)
    V = TestFESpace(Omega, reffe; conformity=:H1)
    U = TrialFESpace(V)

    dOmega = Measure(Omega, 2 * order)
    dGp = Measure(Gp, 2 * order)

    assem = SparseMatrixAssembler(U, V)

    K = assemble_matrix((p, q) -> Integrand(dot(gradient(q), gradient(p))) * dOmega, assem, U, V)
    M = assemble_matrix((p, q) -> Integrand(q * p) * dOmega, assem, U, V)
    Bp = assemble_matrix((p, q) -> Integrand(q * p) * dGp, assem, U, V)
    n = size(K, 1)
    if local_free
        dGf = Measure(Gf, 2 * order)
        Bf = assemble_matrix((p, q) -> Integrand(q * p) * dGf, assem, U, V)
    else
        Bf = spzeros(Float64, n, n)
    end

    xdof = Vector{Float64}(get_free_dof_values(interpolate(x -> x[1], U)))

    # Bloch: emparejar dofs de la pared izquierda (x = 0) con la derecha (x = 2Lp)
    bl_m = Int[]
    bl_s = Int[]
    if cfg.mirror
        ydof = Vector{Float64}(get_free_dof_values(interpolate(x -> x[2], U)))
        Lw = Lcell(cfg)
        L = findall(abs.(xdof) .< 1e-8)
        R = findall(abs.(xdof .- Lw) .< 1e-8)
        length(L) == length(R) ||
            error("Bloch: $(length(L)) dofs a la izquierda y $(length(R)) a la derecha")
        L = L[sortperm(ydof[L])]
        R = R[sortperm(ydof[R])]
        maximum(abs.(ydof[L] .- ydof[R])) < 1e-6 ||
            error("Bloch: los nodos de las paredes laterales no coinciden (revisa plenum.geo)")
        bl_m, bl_s = L, R
    end

    dBp = Vector(diag(Bp))
    dBf = Vector(diag(Bf))
    idx = findall(i -> dBp[i] > 0 || dBf[i] > 0, 1:n)
    x = xdof[idx]
    nG = length(idx)

    Bpd = Matrix(Bp[idx, idx])
    Bfd = Matrix(Bf[idx, idx])

    xa, xb = panel_extent(cfg)
    inpanel = BitVector((x .>= xa - 1e-9) .& (x .<= xb + 1e-9))

    if cfg.plate_on
        lam, Phi = beam_modes(xb - xa, cfg.n_modes, bc_symbol(cfg.bc_left),
                              bc_symbol(cfg.bc_right), x .- xa)
        if length(lam) < cfg.n_modes
            @warn "Menos modos de los pedidos" length(lam) cfg.n_modes
        end
    else
        lam, Phi = Float64[], zeros(nG, 0)
    end
    C = Bpd * Phi

    mvec = collect(-cfg.n_harm:cfg.n_harm)
    F0 = exp.((-im * 2pi / Lcell(cfg)) .* (x * transpose(mvec)))

    surf = Surface(idx, x, Bpd, Bfd, Phi, lam, C, F0, mvec, inpanel)
    return PlenumFEM(SparseMatrixCSC{Float64,Int}(K), SparseMatrixCSC{Float64,Int}(M),
                     surf, n, bl_m, bl_s)
end

# Reduccion de Bloch: p = Tb * q, con p[esclavo] = fase * p[maestro]
function bloch_T(fem::PlenumFEM, phase::ComplexF64)
    isempty(fem.bl_s) && return nothing
    n = fem.ndof
    keep = setdiff(1:n, fem.bl_s)
    newid = zeros(Int, n)
    newid[keep] .= 1:length(keep)
    I = vcat(keep, fem.bl_s)
    J = vcat(newid[keep], newid[fem.bl_m])
    Vv = vcat(ones(ComplexF64, length(keep)), fill(phase, length(fem.bl_s)))
    return sparse(I, J, Vv, n, length(keep))
end

# Operador de la losa: w_carga = T Delta, con Delta = P - p en los nodos. Capa local: T = Bp / Zs (+ Bf / Zs si outside = local); placa: T = i w C Lambda^-1 C^T

function plate_lambda(S::Surface, cfg::FemConfig, f::Float64, Zs::ComplexF64)
    w = 2pi * f
    D = plate_D(cfg)
    rhoh = cfg.rho_plate * cfg.h_plate
    return (D * (1 + im * cfg.eta)) .* S.lam .- w^2 * rhoh .+ im * w * Zs
end

function surface_T(S::Surface, cfg::FemConfig, f::Float64, Zs::ComplexF64)
    w = 2pi * f
    nG = length(S.idx)
    T = zeros(ComplexF64, nG, nG)
    if cfg.plate_on
        Lam = plate_lambda(S, cfg, f, Zs)
        T .= (im * w) .* ((S.C ./ transpose(Lam)) * transpose(S.C))
    else
        T .= S.Bp ./ Zs
    end
    cfg.outside == "local" && (T .+= S.Bf ./ Zs)
    return T
end

function nodal_velocity(S::Surface, cfg::FemConfig, f::Float64, Zs::ComplexF64,
                        Delta::Vector{ComplexF64})
    w = 2pi * f
    v = zeros(ComplexF64, length(Delta))
    a = ComplexF64[]
    if cfg.plate_on
        Lam = plate_lambda(S, cfg, f, Zs)
        a = (S.C' * Delta) ./ Lam
        v .+= (im * w) .* (S.Phi * a)
    else
        v[S.inpanel] .= Delta[S.inpanel] ./ Zs
    end
    if cfg.outside == "local"
        out = .!S.inpanel
        v[out] .= Delta[out] ./ Zs
    end
    return v, a
end

# Radiación de Floquet (semiespacio del aula), periodo Lcell: P(x) = Pb(x) - Gp w_carga, Gp = D (F0 Z F0^H / L) D^H, D = diag(e^(-i kx x))

function radiation_op(S::Surface, cfg::FemConfig, f::Float64, theta::Float64)
    w = 2pi * f
    k = w / cfg.c0
    kx = k * sin(theta)
    Lw = Lcell(cfg)
    kxm = kx .+ (2pi / Lw) .* S.mvec
    arg = k^2 .- kxm .^ 2
    tiny = 1e-9 * k^2
    kym = [a > tiny ? complex(sqrt(a)) :
           (a < -tiny ? complex(0.0, -sqrt(-a)) : complex(0.0, -sqrt(tiny))) for a in arg]
    prop = arg .> tiny
    Z = (w * cfg.rho0) ./ kym
    d = exp.((-im * kx) .* S.x)
    core = (S.F0 .* transpose(Z)) * S.F0'
    Gp = core .* (d * d') ./ Lw
    return (; Gp, kym, prop, Z, d)
end

# Resolucion en frecuencia (todos los angulos)

struct PointResult
    alpha::Float64
    alphaR::Float64
    Zin::ComplexF64
    P0::ComplexF64
    V0::ComplexF64
    phat::Vector{ComplexF64}
    delta::Vector{ComplexF64}
    vhat::Vector{ComplexF64}
    a::Vector{ComplexF64}
    pfull::Vector{ComplexF64}     # p en todos los dofs (solo si full=true)
end
PointResult(a, b, c, d, e, f, g, h, i) =
    PointResult(a, b, c, d, e, f, g, h, i, ComplexF64[])

function add_block(Asp::SparseMatrixCSC, idx::Vector{Int}, Sblk::Matrix{ComplexF64}, n::Int)
    nG = length(idx)
    I = repeat(idx, outer=nG)
    J = repeat(idx, inner=nG)
    return Asp + sparse(I, J, vec(Sblk), n, n)
end

function solve_frequency(fem::PlenumFEM, f::Float64, Zs::ComplexF64, cfg::FemConfig;
                         thetas_deg::Vector{Float64}=cfg.thetas, fields::Bool=false,
                         full::Bool=false, capa=nothing)
    capa === nothing || return solve_frequency_capa(fem, f, capa, cfg; thetas_deg, fields, full)
    S = fem.surf
    n = fem.ndof
    nG = length(S.idx)
    nth = length(thetas_deg)
    w = 2pi * f
    k = w / cfg.c0
    Z0 = cfg.rho0 * cfg.c0
    floq = cfg.rad == "floquet"
    Lw = Lcell(cfg)
    Pamp = floq ? 2.0 : 1.0
    i0 = cfg.n_harm + 1

    cfg.mirror && !floq && error("--mirror requiere --rad floquet")

    T = surface_T(S, cfg, f, Zs)
    Asp = plenum_matrix(fem, k, cfg)
    thr = deg2rad.(thetas_deg)

    Pb = [Pamp .* exp.((-im * k * sin(th)) .* S.x) for th in thr]

    local fac_shared
    Psol = Vector{Vector{ComplexF64}}(undef, nth)
    rad = Vector{Any}(undef, nth)
    luM = Vector{Any}(undef, nth)

    if !floq
        Sblk = (im * w * cfg.rho0) .* T
        fac_shared = lu(add_block(Asp, S.idx, Sblk, n))
        RHS = zeros(ComplexF64, n, nth)
        for j in 1:nth
            RHS[S.idx, j] .= Sblk * Pb[j]
        end
        X = fac_shared \ RHS
        for j in 1:nth
            Psol[j] = X[:, j]
        end
    else
        for j in 1:nth
            ro = radiation_op(S, cfg, f, thr[j])
            Mfl = ro.Gp * T + I
            Teff = T / Mfl
            Sblk = (im * w * cfg.rho0) .* Teff
            Asys = add_block(Asp, S.idx, Sblk, n)
            rhs = zeros(ComplexF64, n)
            rhs[S.idx] .= Sblk * Pb[j]
            Tb = bloch_T(fem, exp(-im * k * sin(thr[j]) * Lw))
            if Tb === nothing
                Psol[j] = lu(Asys) \ rhs
            else
                Psol[j] = Tb * (lu(Tb' * Asys * Tb) \ (Tb' * rhs))
            end
            rad[j] = ro
            luM[j] = lu(Mfl)
        end
    end

    # postproceso
    out = Vector{PointResult}(undef, nth)
    for j in 1:nth
        th = thr[j]
        phat = Psol[j][S.idx]
        Delta = floq ? (luM[j] \ (Pb[j] - phat)) : (Pb[j] - phat)
        wl = T * Delta
        Phat = phat + Delta
        d = exp.((-im * k * sin(th)) .* S.x)
        V = (S.F0' * (conj.(d) .* wl)) ./ Lw
        V0 = V[i0]

        if floq
            ro = rad[j]
            alpha = Z0 / cos(th) * real(sum(Phat .* conj.(wl))) / Lw
            Pm = -ro.Z .* V
            Pm[i0] += Pamp
            R = copy(Pm)
            R[i0] -= 1.0
            ky0 = k * cos(th)
            alphaR = 1 - sum(abs2.(R[ro.prop]) .* real.(ro.kym[ro.prop])) / ky0
            P0 = Pm[i0]
        else
            alpha = NaN
            alphaR = NaN
            P0 = ComplexF64(1.0)
        end

        Zin = abs(V0) > 0 ? P0 / V0 : complex(Inf, 0.0)
        if !floq
            zeta = Zin * cos(th)
            alpha = isfinite(abs(zeta)) ?
                    4 * real(zeta) * Z0 / abs2(zeta + Z0) : 0.0
        end

        if fields
            vhat, a = nodal_velocity(S, cfg, f, Zs, Delta)
            pf = full ? Psol[j] : ComplexF64[]
            out[j] = PointResult(alpha, alphaR, Zin, P0, V0, phat, Delta, vhat, a, pf)
        else
            e = ComplexF64[]
            out[j] = PointResult(alpha, alphaR, Zin, P0, V0, e, e, e, e)
        end
    end

    return out
end

# Helmholtz del plenum; con pérdidas del aire k -> k(1 - i dloss) (mismo convenio que CavAc.ky)
plenum_matrix(fem::PlenumFEM, k::Float64, cfg::FemConfig) =
    cfg.dloss > 0 ? fem.K - (k * (1 - im * cfg.dloss))^2 .* fem.M : fem.K - k^2 .* fem.M

# Se puede usar la capa exacta si hay Floquet, no hay placa y la losa ocupa toda la celda
capa_exacta_posible(cfg::FemConfig) =
    cfg.rad == "floquet" && !cfg.plate_on && !has_libre(cfg)

# Losa = capa exacta (rho, K, h) + película Zf en la cara del aula, armónico a armónico, igual que CavAc.alpha_ft(::Layer).
# Armónico m: kxm = kx0 + 2 pi m / Lcell, base e^(-i kxm x).
#   cara del aula:   p_r = A p_c + B v_c,  v_r = C p_c + A v_c
#     A = cos(kz h), B = i w rho sin(kz h) / kz, C = i kz sin(kz h) / (w rho), kz = sqrt(kc^2 - kxm^2)
#   película + aula: P_m = p_r + Zf v_r = Pamp d_m0 - Zr_m v_r,  Zr_m = w rho0 / ky_m
#   velocidad hacia el plenum: v_c,m = a_m Pamp d_m0 - b_m pc_m
#     a_m = 1 / (B + Zt A),  b_m = (A + Zt C) / (B + Zt A),  Zt = Zf + Zr_m
# pc_m = (1/L) int p e^(+i kxm x) se proyecta con la matriz de masa de la frontera (Bp).
# alfa por reflexión en los armónicos propagantes del aula (alphaR).
function solve_frequency_capa(fem::PlenumFEM, f::Float64, capa, cfg::FemConfig;
                              thetas_deg::Vector{Float64}=cfg.thetas, fields::Bool=false,
                              full::Bool=false)
    capa_exacta_posible(cfg) ||
        error("capa exacta: requiere --rad floquet, sin --plate y la losa en toda la celda")
    S = fem.surf
    n = fem.ndof
    nth = length(thetas_deg)
    w = 2pi * f
    k = w / cfg.c0
    Lw = Lcell(cfg)
    Pamp = 2.0
    i0 = cfg.n_harm + 1
    Asp = plenum_matrix(fem, k, cfg)
    rho, K, h, Zf = capa.rho, capa.K, capa.h, capa.Zf
    kc = w * sqrt(rho / K)
    Bd = S.Bp

    out = Vector{PointResult}(undef, nth)
    for j in 1:nth
        th = deg2rad(thetas_deg[j])
        ro = radiation_op(S, cfg, f, th)
        kxm = k * sin(th) .+ (2pi / Lw) .* S.mvec
        kz = [sqrt(kc^2 - kx^2) for kx in kxm]
        ssz = [abs(z) < 1e-12 ? complex(h) : sin(z * h) / z for z in kz]
        A = cos.(kz .* h)
        B = (im * w * rho) .* ssz
        C = im .* kz .^ 2 .* ssz ./ (w * rho)
        Zt = Zf .+ ro.Z
        den = B .+ Zt .* A
        am = 1 ./ den
        bm = (A .+ Zt .* C) ./ den
        G = ro.d .* S.F0                                   # e^(-i kxm x) en los nodos
        BG = Bd * G
        Tdtn = (BG .* transpose(bm)) * BG' ./ Lw
        Sblk = (im * w * cfg.rho0) .* Tdtn
        Asys = add_block(Asp, S.idx, Sblk, n)
        rhs = zeros(ComplexF64, n)
        rhs[S.idx] .= (im * w * cfg.rho0 * am[i0] * Pamp) .* BG[:, i0]
        Tb = bloch_T(fem, exp(-im * k * sin(th) * Lw))
        psol = Tb === nothing ? lu(Asys) \ rhs : Tb * (lu(Tb' * Asys * Tb) \ (Tb' * rhs))

        phat = psol[S.idx]
        Pc = (BG' * phat) ./ Lw                            # pc por armónico
        Vc = -bm .* Pc
        Vc[i0] += am[i0] * Pamp
        Vr = C .* Pc .+ A .* Vc
        Pm = -ro.Z .* Vr
        Pm[i0] += Pamp
        R = copy(Pm)
        R[i0] -= 1.0
        ky0 = k * cos(th)
        alphaR = 1 - sum(abs2.(R[ro.prop]) .* real.(ro.kym[ro.prop])) / ky0
        P0, V0 = Pm[i0], Vr[i0]
        Zin = abs(V0) > 0 ? P0 / V0 : complex(Inf, 0.0)
        if fields
            vhat = G * Vc
            Delta = G * Pm .- phat                         # p(aula, cara) - p(plenum)
            pf = full ? psol : ComplexF64[]
            out[j] = PointResult(alphaR, alphaR, Zin, P0, V0, phat, Delta, vhat, ComplexF64[], pf)
        else
            e = ComplexF64[]
            out[j] = PointResult(alphaR, alphaR, Zin, P0, V0, e, e, e, e)
        end
    end
    return out
end

# Campos en toda la malla para fem_visual.jl: vértices P1, triángulos (N x 3), mapa vértice -> dof, p en los dofs y su gradiente (proyección L2)
function solve_fields(fem::PlenumFEM, msh::String, cfg::FemConfig, f::Float64,
                      Zs::ComplexF64, theta_deg::Float64; capa = nothing)
    r = solve_frequency(fem, f, Zs, cfg; thetas_deg=[theta_deg], fields=true, full=true, capa=capa)[1]
    p = r.pfull

    model = GmshDiscreteModel(msh)
    Omega = Triangulation(model)
    reffe = ReferenceFE(lagrangian, Float64, cfg.order)
    V = TestFESpace(Omega, reffe; conformity=:H1)
    U = TrialFESpace(V)
    dOmega = Measure(Omega, 2 * cfg.order)

    pre = FEFunction(U, real.(p))
    pim = FEFunction(U, imag.(p))
    ex = VectorValue(1.0, 0.0)
    ey = VectorValue(0.0, 1.0)
    rhs(u, e) = assemble_vector(q -> Integrand(q * dot(gradient(u), e)) * dOmega, V)
    Mf = cholesky(Symmetric(fem.M))
    gx = (Mf \ rhs(pre, ex)) .+ im .* (Mf \ rhs(pim, ex))
    gy = (Mf \ rhs(pre, ey)) .+ im .* (Mf \ rhs(pim, ey))

    grid = get_grid(model)
    nodes = get_node_coordinates(grid)
    cn = get_cell_node_ids(grid)
    nt = length(cn)
    length(cn[1]) == 3 || error("La malla no es de triangulos P1")
    raw = zeros(Int, nt, 3)
    for c in 1:nt, k in 1:3
        raw[c, k] = cn[c][k]
    end
    used = sort(unique(vec(raw)))
    newid = zeros(Int, length(nodes))
    newid[used] .= 1:length(used)
    tris = newid[raw]
    x = Float64[nodes[i][1] for i in used]
    y = Float64[nodes[i][2] for i in used]

    xdof = Vector{Float64}(get_free_dof_values(interpolate(q -> q[1], U)))
    ydof = Vector{Float64}(get_free_dof_values(interpolate(q -> q[2], U)))
    key(a, b) = (round(Int, a * 1e8), round(Int, b * 1e8))
    lut = Dict{Tuple{Int,Int},Int}()
    for j in eachindex(xdof)
        lut[key(xdof[j], ydof[j])] = j
    end
    dof = [get(lut, key(x[m], y[m]), 0) for m in eachindex(x)]
    any(==(0), dof) && error("Hay vertices de la malla sin dof asociado")

    return (; x, y, tris, dof, p, gx, gy)
end
