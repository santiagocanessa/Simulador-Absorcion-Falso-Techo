# cavidad_acoplada.jl: módulo CavAc, cavidad 2D del plenum con acoplamiento lateral (modos por rebanada y armónicos de Floquet).
# Lo incluye AbsorcionCore.jl y lo usan el optimizador y el MC del modelo. Convención exp(+i w t), y hacia abajo (hacia la cavidad).
# Las cachés de Y(f, theta) se guardan en un pool LRU con clave (geometría, frecuencias, ángulos, opciones).

module CavAc

using LinearAlgebra
using Base.Threads

export Geom, CCache, Layer, build_cache, get_cache, clear_cache_pool!, alpha_ft, theta_nodes,
       paris_rule, paris_nodes, paris_nodes_for, weighted_rule, weighted_nodes,
       gauss_legendre01, alpha_weighted_f, alpha_normal_f, alpha_paris_f, alpha_theta, FrameLayer, biot_twoport, Ext

struct Geom
    Lp::Float64
    dA::Float64
    d2::Float64
    fv::Float64
    f2::Float64
    curvep::Float64
    form::Symbol          # :fit  d2 + (dA-d2)(1-(1-s)^p)   |   :power  d2 + (dA-d2) s^p
end
Geom(; Lp = 1.0, dA, d2, fv, f2, curvep = 2.0, form = :fit) =
    Geom(Lp, dA, d2, fv, f2, curvep, form)

# Hipótesis físicas extra (todo a 0 = modelo anterior)
#   Nervio compartido: Zc = Rc + i w mc [Rayl, kg/m^2]; wn = anchura efectiva [m] (0 = L - w[1])
#   Borde: Ze = Re + i w me [Pa s/m^2, kg/m^3]; PA = P_e/A_c [1/m]; Y_eq = PA/Ze
struct Ext
    Rc::Float64; mc::Float64; wn::Float64
    PA::Float64; Re::Float64; me::Float64
end
Ext(; Rc = 0.0, mc = 0.0, wn = 0.0, PA = 0.0, Re = 0.0, me = 0.0) = Ext(Rc, mc, wn, PA, Re, me)

struct CCache
    L::Float64
    dtop::Float64                    # espesor de la capa superior (celda completa)
    w::Vector{Float64}               # anchos de las rebanadas del bolsillo (de arriba abajo)
    h::Vector{Float64}               # espesores
    C::Vector{Matrix{Float64}}       # acoplos estrecha(j+1) x ancha(j)
    M::Int                           # tope de armónicos de Floquet
    N::Int                           # tope de modos por rebanada
    Mf::Vector{Int}                  # armónicos usados en cada frecuencia (m = -Mf:Mf)
    Nf::Vector{Int}                  # modos usados en cada frecuencia (n = 0:Nf-1)
    freqs::Vector{Float64}
    thetas::Vector{Float64}          # nodos [grados], ordenados
    Ystacks::Vector{Matrix{ComplexF64}}      # Ystacks[if]: admitancia de la pila (Nf x Nf), no depende de theta
    Ys::Vector{Vector{Matrix{ComplexF64}}}   # Ys[itheta][if] (vacía si store_Y = false)
    store_Y::Bool
    rho0::Float64
    c0::Float64
	delta::Float64                   # pérdidas del aire de la cavidad: k -> k(1 - i dloss)
	ext::Ext                         # acoplamiento por nervio y borde
end
CCache(a::Vararg{Any,16}) = CCache(a..., 0.0, Ext())
CCache(a::Vararg{Any,17}) = CCache(a..., Ext())
# Capa de fluido equivalente (la losa) sobre la cavidad, exacta armónico a armónico (propagación oblicua y rama en paralelo).
# rho y K efectivos como en jcal_rhoK (incluyen 1/phi): kc^2 = w^2 rho/K, Zc^2 = rho K
struct Layer
    rho::ComplexF64     # densidad efectiva de la capa
    K::ComplexF64       # módulo de compresibilidad efectivo
    h::Float64          # espesor
    Zf::ComplexF64      # Rf + i w ms, en serie en la cara del aula
end

# Losa de Biot con marco libre en las dos caras, como cuadripolo (p, v_total), un juego de escalares por frecuencia (kx = 0).
# El kx de cada armónico entra en biot_twoport. Equivale al sistema 4x4 de alpha_at_angle (comprobado a kx = 0).
struct FrameLayer
    d1::ComplexF64; d2::ComplexF64      # d1, d2: números de onda de Biot (kx = 0)
    zf1::ComplexF64; zf2::ComplexF64    # Z1f mu1, Z2f mu2 (p por amplitud de velocidad)
    c1::ComplexF64; c2::ComplexF64      # phi mu + 1 - phi (v_total por amplitud)
    g1::ComplexF64; g2::ComplexF64      # Zs - (1 - phi) Zf mu (condición de marco libre)
    h::Float64
    Zf::ComplexF64                      # Rf + i w ms en serie
end

# Devuelve (Tpp, Tpv, Tvp, Tvv) para un kx.
#   detrás (A,B): S = A+B, D = A-B; delante: s = S cos + i D sin, d = D cos + i S sin
#   v = suma c s, p = suma zf d, marco libre: suma g d = 0 en las dos caras.
#   Con kx distinto de 0 las impedancias se escalan por d/kz (exacto para el fluido, aproximado para el marco).
function biot_twoport(Ly::FrameLayer, kx)
    k1 = sqrt(Ly.d1^2 - kx^2); k2 = sqrt(Ly.d2^2 - kx^2)
    s1 = Ly.d1 / k1;           s2 = Ly.d2 / k2
    zf1, zf2 = Ly.zf1 * s1, Ly.zf2 * s2
    g1,  g2  = Ly.g1  * s1, Ly.g2  * s2
    co1, si1 = cos(k1 * Ly.h), sin(k1 * Ly.h)
    co2, si2 = cos(k2 * Ly.h), sin(k2 * Ly.h)
    K = ComplexF64[ 0          0          g1       g2;
                    im*g1*si1  im*g2*si2  g1*co1   g2*co2;
                    0          0          zf1      zf2;
                    Ly.c1      Ly.c2      0        0 ]
    X = K \ ComplexF64[0 0; 0 0; 1 0; 0 1]     # col 1: (p_b,v_b) = (1,0);  col 2: (0,1)
    function front(j)
        S1, S2, D1, D2 = X[1, j], X[2, j], X[3, j], X[4, j]
        pf = zf1 * (D1 * co1 + im * S1 * si1) + zf2 * (D2 * co2 + im * S2 * si2)
        vf = Ly.c1 * (S1 * co1 + im * D1 * si1) + Ly.c2 * (S2 * co2 + im * D2 * si2)
        return pf, vf
    end
    Tpp, Tvp = front(1)
    Tpv, Tvv = front(2)
    return Tpp, Tpv, Tvp, Tvv
end

# utilidades
# número de onda vertical con la rama que decae en +y para exp(+i w t)
# En el corte exacto la admitancia modal se anula y Yc es singular: se evita con un suelo relativo de 1e-12 k^2 (sin efecto físico)
@inline function ky(k::Float64, kx::Float64)
    a = k^2 - kx^2
    abs(a) < 1e-12 * k^2 && (a = 1e-12 * k^2)
    return a >= 0 ? complex(sqrt(a)) : complex(0.0, -sqrt(-a))
end

@inline function ky(k::Float64, kx::Float64, dl::Float64)
    dl == 0.0 && return ky(k, kx)
    kyv = sqrt((k * (1 - im * dl))^2 - kx^2)
    imag(kyv) > 0 && (kyv = -kyv)              # rama que decae hacia +y
    return ComplexF64(kyv)
end

# integral de 0 a w de cos(g x + c) dx
@inline function intcos(gamma, chi, w)
    abs(gamma) < 1e-9 && return w * cos(chi) - 0.5 * gamma * w^2 * sin(chi)
    return (sin(gamma * w + chi) - sin(chi)) / gamma
end

# integral de 0 a w de e^(-i g x) dx
@inline function Fexp(gamma, w)
    abs(gamma) < 1e-9 && return complex(w, -0.5 * gamma * w^2)
    return (1 - exp(-im * gamma * w)) / (im * gamma)
end

@inline amp(n, w) = n == 0 ? 1 / sqrt(w) : sqrt(2 / w)

# Cuadraturas
# Gauss-Legendre de n puntos en [0,1] (Golub-Welsch); pesos que suman 1
const _GL = Dict{Int, Tuple{Vector{Float64}, Vector{Float64}}}()
const _GL_LOCK = ReentrantLock()
function gauss_legendre01(n::Int)
    lock(_GL_LOCK) do
        get!(_GL, n) do
            n >= 1 || error("orden de Gauss-Legendre debe ser >= 1")
            n == 1 && return ([0.5], [1.0])
            bgl  = [k / sqrt(4k^2 - 1) for k in 1:n-1]
            ev = eigen(SymTridiagonal(zeros(n), bgl))
            ((ev.values .+ 1) ./ 2, ev.vectors[1, :] .^ 2)
        end
    end
end

# Gauss-Legendre compuesto en [a,b]: (nodos, pesos que suman b-a)
function composite_gl(a, b; npan::Int = 2, order::Int = 4)
    x, w = gauss_legendre01(order)
    nodes = Float64[]; wts = Float64[]
    for p in 0:npan-1, k in 1:order
        push!(nodes, a + (b - a) * (p + x[k]) / npan)
        push!(wts,   (b - a) * w[k] / npan)
    end
    return nodes, wts
end

# Paris: int sin(theta) cos(theta) alpha dtheta = 1/2 int alpha du con u = sin^2(theta), media uniforme en u de 0 a sin^2(thetamax).
# Devuelve los nodos theta [grados] y pesos que suman 1.
function paris_rule(thmax; npan::Int = 3, order::Int = 4)
    umax = sind(thmax)^2
    u, w = composite_gl(0.0, umax; npan, order)
    return asind.(sqrt.(u)), w ./ umax
end
paris_nodes(thmax; npan::Int = 3, order::Int = 4) = first(paris_rule(thmax; npan, order))

# Ponderada: Gauss-Legendre compuesto en theta de thmin a thmax (pesos que suman thmax - thmin)
weighted_rule(thmin, thmax; npan::Int = 2, order::Int = 4) = composite_gl(thmin, thmax; npan, order)

theta_nodes(thmin, thmax; dth = 2.0) =
    sort(unique(vcat(collect(Float64, thmin:dth:thmax), Float64(thmax))))

# Nodos que debe contener la caché según la regla elegida
weighted_nodes(thmin, thmax; dth = 2.0, rule::Symbol = :trapecio, npan::Int = 2, order::Int = 4) =
    rule == :gauss ? first(weighted_rule(thmin, thmax; npan, order)) : theta_nodes(thmin, thmax; dth)
paris_nodes_for(thmax; dth = 3.0, rule::Symbol = :trapecio,
                npan::Int = 3, order::Int = 4) =
    rule == :gauss ? paris_nodes(thmax; npan, order) :
                     theta_nodes(0.0, thmax; dth)

# Rebanadas
function build_slices(g::Geom; nc::Int = 24)
    L    = 2 * g.Lp
    dtop = min(g.d2, g.dA)
    Delta_D   = g.dA - g.d2
    (Delta_D <= 1e-6 || g.fv >= 1 - 1e-9) && return L, dtop, Float64[], Float64[]
    if g.f2 < 1e-4
        return L, dtop, [2 * g.Lp * (1 - g.fv)], [Delta_D]
    end
    gf(s) = g.form == :fit ? 1 - (1 - s)^g.curvep : s^g.curvep
    w = zeros(nc); h = zeros(nc)
    for k in 1:nc
        s0, s1 = (k - 1) / nc, k / nc
        sm = (s0 + s1) / 2
        w[k] = 2 * g.Lp * (1 - g.fv - g.f2 * sm)
        h[k] = Delta_D * (gf(s1) - gf(s0))
    end
    return L, dtop, w, h
end

# C[m,n] = int(phi_m(estrecha) phi_n(ancha)) dx (las dos centradas)
function coupling(wn, ww, N)
    delta = (ww - wn) / 2
    C = zeros(N, N)
    for n in 0:N-1, m in 0:N-1
        alpha = m * pi / wn
        beta = n * pi / ww
        psi = beta * delta
        I1 = 0.5 * (intcos(alpha - beta, -psi, wn) + intcos(alpha + beta, psi, wn))
        C[m+1, n+1] = amp(m, wn) * amp(n, ww) * I1
    end
    return C
end

# Propagación de la admitancia a través de una rebanada (formulación estable en R)
function propagate_Y(Yb::Matrix{ComplexF64}, kappa::Vector{ComplexF64}, rhoOmega, h)
    yc = kappa ./ rhoOmega
    Yc = Diagonal(yc)
    Rb = (Yc + Yb) \ (Yc - Yb)
    E  = Diagonal(exp.(-im .* kappa .* h))
    Rt = E * Rb * E
    return Matrix{ComplexF64}(Yc * ((I - Rt) / (I + Rt)))
end

# Admitancia de toda la pila de rebanadas (fondo rígido -> cara superior del bolsillo) en la base modal de la primera rebanada; no depende del ángulo
function slice_stack(w, h, C, Nf, k, rhoOmega, dl = 0.0)
    Y = zeros(ComplexF64, Nf, Nf)
    for j in length(w):-1:1
        kyv = ComplexF64[ky(k, n * pi / w[j], dl) for n in 0:Nf-1]
        Y = propagate_Y(Y, kyv, rhoOmega, h[j])
        if j > 1
            Cj = @view C[j-1][1:Nf, 1:Nf]               # truncar C es usar menos modos
            Y = Matrix{ComplexF64}(transpose(Cj) * Y * Cj)
        end
    end
    return Y
end

# D[n,m] = int(phi_n(estrecha) phi_m) dx, con phi_m = e^(-i kxm x)/sqrt(L)
function matD(w1, L, kxm, N)
    x1 = L / 2 - w1 / 2
    nm = length(kxm)
    D = zeros(ComplexF64, N, nm)
    for m in 1:nm
        ph = exp(-im * kxm[m] * x1) / sqrt(L)
        for n in 0:N-1
            alpha = n * pi / w1
            D[n+1, m] = amp(n, w1) * ph * 0.5 * (Fexp(kxm[m] - alpha, w1) + Fexp(kxm[m] + alpha, w1))
        end
    end
    return D
end

# Admitancias de borde y de nervio (ver Ext)
@inline edge_Y(e::Ext, omega) = (e.PA > 0 && (e.Re > 0 || e.me > 0)) ? e.PA / complex(e.Re, omega * e.me) : 0.0im
@inline rib_Y(e::Ext, omega)  = (e.Rc > 0 || e.mc > 0) ? 1 / complex(e.Rc, omega * e.mc) : 0.0im

# <phi_m| 1_nervio |phi_n> en la base de Floquet. Nervio de semianchura b centrado en x = 0 (las rebanadas están centradas en L/2).
# Toeplitz: (2/L) sin(Delta b)/Delta, con Delta = 2 pi (m - n)/L.
function rib_T(L, b, Mf)
    nm = 2Mf + 1
    T = zeros(ComplexF64, nm, nm)
    for n in 1:nm, m in 1:nm
        Delta = 2pi * (m - n) / L
        T[m, n] = (m == n ? 2b : 2 * sin(Delta * b) / Delta) / L
    end
    return T
end

# Admitancia de la cavidad en el plano de la losa, base de Floquet (2Mf+1). Solo esto depende de theta
function cavity_Y(L, dtop, w, Ystack, Nf, Mf, k, kx0, rhoOmega, dl = 0.0, ext = Ext(), omega = 0.0)
    nm  = 2Mf + 1
    kxm = [kx0 + 2pi * m / L for m in -Mf:Mf]
    kym = [ky(k, kx, dl) for kx in kxm]

    Yc  = Diagonal(kym ./ rhoOmega)
    Yb  = zeros(ComplexF64, nm, nm)
    if !isempty(w)
        D  = matD(w[1], L, kxm, Nf)
        Yb = D' * Ystack * D
    end
    # borde: admitancia uniforme equivalente (diagonal en Floquet)
    Ye = edge_Y(ext, omega)
    if Ye != 0
        for i in 1:nm; Yb[i, i] += Ye; end
    end
    # nervio compartido: Y_eff = Yc (2 - 2cos(kx0 L)) en la franja del nervio
    Yc0 = rib_Y(ext, omega)
    if Yc0 != 0
        b = ext.wn > 0 ? ext.wn / 2 : (isempty(w) ? 0.0 : (L - w[1]) / 2)
        b = min(b, L / 2)
        b > 0 && (Yb .+= (Yc0 * (2 - 2cos(kx0 * L))) .* rib_T(L, b, Mf))
    end
    Rb = (Yc + Yb) \ (Yc - Yb)
    E  = Diagonal(exp.(-im .* kym .* dtop))
    Rt = E * Rb * E
    return Matrix{ComplexF64}(Yc * ((I - Rt) / (I + Rt)))
end

# Caché de la admitancia Y(f, theta)
const EMPTYM = Matrix{ComplexF64}(undef, 0, 0)

# Tamaños modales por frecuencia, acotados por los topes M y N.
#   Nf: modos propagantes de la rebanada más ancha (2 f w/c) + extraN evanescentes
#   Mf: armónicos propagantes (|kx0 + 2 pi m/L| < k), los que excita la rebanada superior (n L/(2 w1)) + extraM
function modal_sizes(w, L, f, c0, thabs, N, M; adaptive, extraN, extraM)
    isempty(w) && return 1, 0                       # cavidad plana: armónicos desacoplados
    adaptive || return N, M
    k   = 2pi * f / c0
    Nf  = clamp(ceil(Int, 2 * maximum(w) * f / c0) + extraN, 2, N)
    Mpr = ceil(Int, k * L * (1 + sind(thabs)) / (2pi))
    Mcp = ceil(Int, Nf * L / (2 * w[1]))
    Mf  = clamp(max(Mpr, Mcp) + extraM, 1, M)
    return Nf, Mf
end

function _compute_Y(cc::CCache, i::Int, j::Int)
    f = cc.freqs[j]
    k = 2pi * f / cc.c0
      return cavity_Y(cc.L, cc.dtop, cc.w, cc.Ystacks[j], cc.Nf[j], cc.Mf[j],
                    k, k * sind(cc.thetas[i]), 2pi * f * cc.rho0, cc.delta, cc.ext, 2pi * f)
end

@inline function getY(cc::CCache, i::Int, j::Int)
    Y = cc.Ys[i][j]
    return isempty(Y) ? _compute_Y(cc, i, j) : Y
end

# Construye la caché de Y(f,theta) para una geometría. M, N: topes (fijos con adaptive = false).
# store_Y = false: no guarda Y (memoria proporcional a nodos x frecuencias x nm^2) y se calcula al evaluar.
function build_cache(g::Geom, freqs, thetas; rho0, c0, M = 10, N = 10, nc = 16,
                     adaptive::Bool = true, extraN::Int = 6, extraM::Int = 3,
                     store_Y::Bool = true, delta::Float64 = 0.0, ext::Ext = Ext())
    L, dtop, w, h = build_slices(g; nc = nc)
    C  = Matrix{Float64}[coupling(w[j+1], w[j], N) for j in 1:length(w)-1]
    th = sort(unique(Float64.(thetas)))
    fr = Float64.(freqs)
    nf = length(fr)
    thabs = isempty(th) ? 0.0 : maximum(abs, th)

    Nfv = Vector{Int}(undef, nf); Mfv = Vector{Int}(undef, nf)
    for j in 1:nf
        Nfv[j], Mfv[j] = modal_sizes(w, L, fr[j], c0, thabs, N, M; adaptive, extraN, extraM)
    end

    Ystacks = Vector{Matrix{ComplexF64}}(undef, nf)
    @threads :dynamic for j in 1:nf
        Ystacks[j] = isempty(w) ? EMPTYM :
            slice_stack(w, h, C, Nfv[j], 2pi * fr[j] / c0, 2pi * fr[j] * rho0, delta)
    end

    Ys = [fill(EMPTYM, nf) for _ in th]
    cc = CCache(L, dtop, w, h, C, M, N, Mfv, Nfv, fr, th, Ystacks, Ys, store_Y, rho0, c0, delta, ext)
    if store_Y
        jobs = [(i, j) for i in eachindex(th) for j in 1:nf]
        @threads :dynamic for q in eachindex(jobs)
            i, j = jobs[q]
            Ys[i][j] = _compute_Y(cc, i, j)
        end
    end
    return cc
end

# Pool de cachés (clave hash, LRU). Cada caché con store_Y = true pesa decenas de MB: POOL_MAX pequeño
const POOL       = Dict{Any, CCache}()
const POOL_ORDER = Any[]                    # del más antiguo al más reciente
const POOL_LOCK  = ReentrantLock()
const POOL_MAX   = Ref(4)

function clear_cache_pool!()
    lock(POOL_LOCK) do
        empty!(POOL); empty!(POOL_ORDER)
    end
    return nothing
end

function get_cache(g::Geom, freqs, thetas; kw...)
    kws = Tuple(sort!(collect(pairs(kw)); by = first))
    th  = sort(unique(Float64.(thetas)))
    fr  = Float64.(freqs)
    key = (g, length(fr), hash(fr), length(th), hash(th), kws)
    hit = lock(POOL_LOCK) do
        c = get(POOL, key, nothing)
        if c !== nothing
            filter!(!=(key), POOL_ORDER); push!(POOL_ORDER, key)
        end
        c
    end
    hit === nothing || return hit
    cc = build_cache(g, fr, th; kw...)              # fuera del lock (es lo caro)
    lock(POOL_LOCK) do
        POOL[key] = cc
        filter!(!=(key), POOL_ORDER); push!(POOL_ORDER, key)
        while length(POOL_ORDER) > POOL_MAX[]
            delete!(POOL, popfirst!(POOL_ORDER))
        end
    end
    return cc
end

# Alfa
@inline _kym(cc::CCache, k, kx0, M) = ComplexF64[ky(k, kx0 + 2pi * m / cc.L) for m in -M:M]

# alpha dada la admitancia Y (en el plano de la losa) y una impedancia de losa Zs en serie
function alpha_Y(cc::CCache, iTheta::Int, jf::Int, Y::Matrix{ComplexF64}, Zs::ComplexF64)
    f   = cc.freqs[jf]
    k   = 2pi * f / cc.c0
    kx0 = k * sind(cc.thetas[iTheta])
    nm  = size(Y, 1)
    M   = (nm - 1) >> 1
    rhoOmega = 2pi * f * cc.rho0
    kym = _kym(cc, k, kx0, M)
    yc  = kym ./ rhoOmega
    A   = Y * Diagonal(yc)
    A .*= Zs
    for i in 1:nm
        A[i, i] += yc[i]
    end
    # A = (I + Zs Y) Yc; R = (A + Y)^-1 (A - Y) e0
    rhs = A[:, M+1] - Y[:, M+1]
    R   = (A + Y) \ rhs
    refl = 0.0
    for i in 1:nm
        refl += real(kym[i]) * abs2(R[i])
    end
    return 1 - refl / real(kym[M+1])
end

# losa como impedancia en serie (reacción local, incidencia normal)
alpha_ft(cc::CCache, iTheta::Int, jf::Int, Zs::ComplexF64) =
    alpha_Y(cc, iTheta, jf, getY(cc, iTheta, jf), Zs)

# losa como capa de fluido equivalente exacta (armónico a armónico)
#   Y1 = Nm Dm^-1; Yair = Nm Dd^-1 con Dd = Dm + Zf Nm (Rf + i w ms en serie)
#   R = (Yc + Yair)^-1 (Yc - Yair) e0; con s = Dd^-1 R: (Yc Dd + Nm) s = Yc e0 - Nm w, w = Dd^-1 e0, R = Dd s
function alpha_ft(cc::CCache, iTheta::Int, jf::Int, Ly::Layer)
    f   = cc.freqs[jf]
    omega   = 2pi * f
    k   = omega / cc.c0
    kx0 = k * sind(cc.thetas[iTheta])
    Y   = getY(cc, iTheta, jf)
    nm  = size(Y, 1)
    M   = (nm - 1) >> 1
    kxm = [kx0 + 2pi * m / cc.L for m in -M:M]
    kc  = omega * sqrt(Ly.rho / Ly.K)
    kz  = [sqrt(kc^2 - kx^2) for kx in kxm]
    ssz = [abs(z) < 1e-12 ? Ly.h : sin(z * Ly.h) / z for z in kz]     # sin(kz h)/kz
    a   = cos.(kz .* Ly.h)                                            # A  (diagonal)
    b   = im * omega * Ly.rho .* ssz                                      # B = i Zz sin(kz h)
    cm  = im .* kz .^ 2 .* ssz ./ (omega * Ly.rho)                        # Cm = i sin(kz h)/Zz
    Nm  = a .* Y                                                      # Cm + A Y
    Dd  = b .* Y                                                      # A + B Y + Zf Nm
    Dd .+= Ly.Zf .* Nm
    for i in 1:nm
        Nm[i, i] += cm[i]
        Dd[i, i] += a[i] + Ly.Zf * cm[i]
    end
    kym = _kym(cc, k, kx0, M)
    yc  = kym ./ (omega * cc.rho0)
    e0  = zeros(ComplexF64, nm); e0[M+1] = 1
    wv  = Dd \ e0
    G   = yc .* Dd .+ Nm                                              # Yc Dd + Nm
    rhs = -(Nm * wv); rhs[M+1] += yc[M+1]
    s   = G \ rhs
    R   = Dd * s
    refl = 0.0
    for i in 1:nm
        refl += real(kym[i]) * abs2(R[i])
    end
    return 1 - refl / real(kym[M+1])
end

# losa de Biot con marco elástico libre (cuadripolo por armónico): p_f = Tpp p_b + Tpv v_b, v_f = Tvp p_b + Tvv v_b, v_b = Y p_b
function alpha_ft(cc::CCache, iTheta::Int, jf::Int, Ly::FrameLayer)
    f   = cc.freqs[jf]
    omega   = 2pi * f
    k   = omega / cc.c0
    kx0 = k * sind(cc.thetas[iTheta])
    Y   = getY(cc, iTheta, jf)
    nm  = size(Y, 1)
    M   = (nm - 1) >> 1
    kxm = [kx0 + 2pi * m / cc.L for m in -M:M]
    Tpp = Vector{ComplexF64}(undef, nm); Tpv = similar(Tpp)
    Tvp = similar(Tpp);                  Tvv = similar(Tpp)
    for i in 1:nm
        Tpp[i], Tpv[i], Tvp[i], Tvv[i] = biot_twoport(Ly, kxm[i])
    end
    Nm = Tvv .* Y                       # Tvp + Tvv Y
    Dd = Tpv .* Y                       # Tpp + Tpv Y + Zf Nm
    Dd .+= Ly.Zf .* Nm
    for i in 1:nm
        Nm[i, i] += Tvp[i]
        Dd[i, i] += Tpp[i] + Ly.Zf * Tvp[i]
    end
    kym = _kym(cc, k, kx0, M)
    yc  = kym ./ (omega * cc.rho0)
    e0  = zeros(ComplexF64, nm); e0[M+1] = 1
    wv  = Dd \ e0
    G   = yc .* Dd .+ Nm
    rhs = -(Nm * wv); rhs[M+1] += yc[M+1]
    s   = G \ rhs
    R   = Dd * s
    refl = 0.0
    for i in 1:nm
        refl += real(kym[i]) * abs2(R[i])
    end
    return 1 - refl / real(kym[M+1])
end

@inline _asz(x) = (x isa Layer || x isa FrameLayer) ? x : ComplexF64(x)

function find_theta(cc::CCache, th::Real)
    i = searchsortedfirst(cc.thetas, th - 1e-9)            # nodos ordenados: búsqueda binaria
    (i <= length(cc.thetas) && abs(cc.thetas[i] - th) < 1e-9) ||
        error("θ = $th no está en la caché (", length(cc.thetas), " nodos, ",
              first(cc.thetas), "…", last(cc.thetas), ")")
    return i
end

function alpha_theta(cc::CCache, th::Float64, zs)
    iTheta = find_theta(cc, th)
    zv  = zs isa Function ? zs(th) : zs
    nf  = length(cc.freqs)
    out = Vector{Float64}(undef, nf)
    if cc.store_Y
        for j in 1:nf
            out[j] = alpha_ft(cc, iTheta, j, _asz(zv[j]))
        end
    else                                                  # Y bajo demanda: paralelo en f
        @threads :dynamic for j in 1:nf
            out[j] = alpha_ft(cc, iTheta, j, _asz(zv[j]))
        end
    end
    return out
end

# suma de pesos[i] alfa(nodos[i]) / suma de pesos (cada nodo se evalúa una vez)
function _quad(cc::CCache, zs, nodes, wts)
    num = zeros(length(cc.freqs))
    for (t, wq) in zip(nodes, wts)
        num .+= wq .* alpha_theta(cc, Float64(t), zs)
    end
    return num ./ sum(wts)
end

function _trapecio(cc::CCache, zs, nodes, wfun)
    num = zeros(length(cc.freqs)); den = 0.0
    wv  = [wfun(t) for t in nodes]
    av  = [alpha_theta(cc, t, zs) for t in nodes]      # cada nodo una sola vez
    for i in 1:length(nodes)-1
        dT = nodes[i+1] - nodes[i]
        num .+= 0.5 * dT .* (wv[i] .* av[i] .+ wv[i+1] .* av[i+1])
        den  += 0.5 * dT * (wv[i] + wv[i+1])
    end
    return num ./ den
end

# rule = :trapecio (como antes, paso dth)  |  :gauss (Gauss-Legendre compuesto, npan paneles)
# Los nodos de la caché deben generarse con weighted_nodes(...) con los mismos argumentos.
function alpha_weighted_f(cc::CCache, zs, thmin, thmax, th0, sth; sin2t = false, dth = 2.0,
                          rule::Symbol = :trapecio, npan::Int = 2, order::Int = 4)
    gw = t -> exp(-(t - th0)^2 / (2 * sth^2)) * (sin2t ? sind(2t) : 1.0)
    if rule == :gauss
        nodes, wq = weighted_rule(thmin, thmax; npan, order)
        return _quad(cc, zs, nodes, wq .* gw.(nodes))
    end
    return _trapecio(cc, zs, theta_nodes(thmin, thmax; dth), gw)
end

alpha_normal_f(cc::CCache, zs) = alpha_theta(cc, 0.0, zs)

# Paris: rule = :trapecio (peso sin cos, paso dth) | :gauss (uniforme en u = sin^2(theta))
function alpha_paris_f(cc::CCache, zs; thmax = 78.0, dth = 3.0,
                       rule::Symbol = :trapecio, npan::Int = 3, order::Int = 4)
    if rule == :gauss
        nodes, wq = paris_rule(thmax; npan, order)
        return _quad(cc, zs, nodes, wq)
    end
    return _trapecio(cc, zs, theta_nodes(0.0, thmax; dth),
                 t -> sind(t) * cosd(t))
end

end
