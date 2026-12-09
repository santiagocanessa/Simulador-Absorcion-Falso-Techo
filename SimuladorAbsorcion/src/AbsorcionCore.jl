# AbsorcionCore.jl: modelo de absorción del falso techo (Biot-JCAL, cara pintada, plenum y promedios angulares), sin gráficos.
# Incluye double_porosity.jl y cavidad_acoplada.jl. Los parámetros son un NamedTuple (default_params) y compute_alpha da alfa(f) y bandas.
# Basado en el original MATLAB de luc.jaouen@matelys.com (Copyleft 2012).

module AbsorcionCore

using Statistics
using StaticArrays
include(joinpath(@__DIR__, "double_porosity.jl"))
include(joinpath(@__DIR__, "cavidad_acoplada.jl"))

export air_properties, biot_bulk_waves, alpha_at_angle, alpha_weighted,
       alpha_diffuse, depth_profile, third_octave, make_freq,
       default_params, compute_alpha, titulo, slab_layers, gl_rule,
       film_impedance, FILM_MODES, film_de_params, CaraAreas, cara_areas, cara_impedance,
       cara_equivalente, rendija_impedance

const FC_THIRD = [25, 31.5, 40, 50, 63, 80, 100, 125, 160, 200, 250, 315, 400,
                  500, 630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000]

# Aire
function air_properties(T0::Real, P0::Real)
    T = 273.16 + T0                                   # [K]
    R = 287.031                                        # [J.kg-1.K-1]
    Cp = 4168.8 * (0.249679 - 7.55179e-5*T + 1.69194e-7*T^2 - 6.46128e-11*T^3)
    Cv = Cp - R
    eta = 7.72488e-8*T - 5.95238e-11*T^2 + 2.71368e-14*T^3   # [N.s.m-2]
    gamma = Cp / Cv
    rho0 = P0 / (R*T)                                  # [kg.m-3]
    c0   = sqrt(gamma*R*T)                             # [m.s-1]
    kappa = 2.624e-2 * ((T/300)^1.5 * (300 + 245.4*exp(-27.6/300)) /
                         (T + 245.4*exp(-27.6/T)))      # [W.m-1.K-1]
    Pr = eta * Cp / kappa                              # número de Prandtl real (0,71 aprox.)
    return (; T, R, Cp, Cv, eta, gamma, rho0, c0, kappa, Pr, P0)
end

# Magnitudes de Biot (independientes del ángulo)
function biot_bulk_waves(f, sigma, phi, alpha_infty, lambda, lambda_prime,
                          k0_prime, rho1, young, poisson, eta_s, air; dp=nothing)
    omega = 2pi .* f
    # phi pasa a ser la porosidad que usa Biot (phi_db si hay doble porosidad)
    rho_eq, K_e, phi = jcal_equivalent_fluid_dp(omega, sigma, phi, alpha_infty,
                          lambda, lambda_prime, k0_prime, air; dp)

    rho0 = air.rho0

    rho_22_tilde = rho_eq .* phi^2
    rho_11_tilde = rho_eq .* phi^2 .- phi*rho0 .+ rho1
    rho_12_tilde = phi*rho0 .- rho_eq .* phi^2

    N  = young * (1 + 1im*eta_s) / (2*(1+poisson))
    KB = (2/3) * N * (1+poisson) / (1-2*poisson)

    P_tilde = ((1-phi)^2/phi) .* K_e .+ KB .+ (4/3)*N
    Q_tilde = (1-phi) .* K_e
    R_tilde = phi .* K_e

    delta = (P_tilde.*rho_22_tilde .+ R_tilde.*rho_11_tilde .-
             2 .* Q_tilde .* rho_12_tilde).^2 .-
            4 .* (P_tilde.*R_tilde .- Q_tilde.^2) .*
                 (rho_11_tilde.*rho_22_tilde .- rho_12_tilde.^2)

    sdelta = sqrt.(delta)
    neg = real.(sdelta) .< 0
    sdelta[neg] .*= -1

    delta_1 = sqrt.((omega.^2 ./ (2 .* (P_tilde.*R_tilde .- Q_tilde.^2))) .*
              (P_tilde.*rho_22_tilde .+ R_tilde.*rho_11_tilde .-
               2 .* Q_tilde .* rho_12_tilde .+ sdelta))

    delta_2 = sqrt.((omega.^2 ./ (2 .* (P_tilde.*R_tilde .- Q_tilde.^2))) .*
              (P_tilde.*rho_22_tilde .+ R_tilde.*rho_11_tilde .-
               2 .* Q_tilde .* rho_12_tilde .- sdelta))

    mu_1 = (P_tilde.*delta_1.^2 .- rho_11_tilde.*omega.^2) ./
           (rho_12_tilde.*omega.^2 .- Q_tilde.*delta_1.^2)
    mu_2 = (P_tilde.*delta_2.^2 .- rho_11_tilde.*omega.^2) ./
           (rho_12_tilde.*omega.^2 .- Q_tilde.*delta_2.^2)

    Z1f = (R_tilde .+ Q_tilde./mu_1) .* delta_1 ./ (phi .* omega)
    Z2f = (R_tilde .+ Q_tilde./mu_2) .* delta_2 ./ (phi .* omega)
    Z1s = (P_tilde .+ Q_tilde.*mu_1) .* delta_1 ./ omega
    Z2s = (P_tilde .+ Q_tilde.*mu_2) .* delta_2 ./ omega

    return (; omega, delta_1, delta_2, mu_1, mu_2, Z1f, Z2f, Z1s, Z2s,
              rho_eq, K_e, phi_b = phi)
end

# Reacción por defecto del plenum
const DEFAULT_REACTION = :cavity_local
const REACTION = Ref(DEFAULT_REACTION)      # obsoleto: nada en este módulo lo lee

# tan(z) estable: con Im z grande sin y cos desbordan; con E = e^(2iz) y Im z > 0, |E| < 1
@inline function tan_stable(z)
    s  = imag(z) < 0 ? -1 : 1
    E  = exp(2im * (s * z))
    return s * (-1im) * (E - 1) / (E + 1)
end

# Cuadratura
# Gauss-Legendre compuesto en [a,b] (grados): (nodos, pesos que suman b-a)
gl_rule(a, b; npan::Int = 1, order::Int = 4) = CavAc.composite_gl(a, b; npan, order)

# Número de paneles de Gauss-Legendre: con reacción extendida alfa(theta) oscila con la fase k d cos(theta) del plenum; se pide menos de pi rad por panel
function auto_panels(bulk, d_air, th_lo, th_hi, c0, react; minpan = 1, per = pi)
    (react == :extended && d_air > 0) || return minpan
    fmax = maximum(bulk.omega) / (2pi)
    Delta_phi   = 2pi * fmax * d_air / c0 * abs(cosd(th_lo) - cosd(th_hi))
    return max(minpan, ceil(Int, Delta_phi / per))
end

# Película de la cara del aula (pintura)
const FILM_MODES = (:serie, :paralelo)
struct CaraAreas
    tau::Float64       # fracción abierta de la cara [-]
    b::Float64         # anchura de las rendijas [m]
    t::Float64         # profundidad de las rendijas = espesor de la piel [m]
    m::Float64         # masa superficial de la piel pintada [kg/m^2]
    rho0::Float64      # aire
    eta::Float64
end
cara_areas(tau, b, t, m, air) = CaraAreas(tau, b, t, m, air.rho0, air.eta)

# 1 - tanh(s)/s sin cancelación para |s| pequeño
_uno_menos_tanh(s) = abs(s) < 0.1 ? s^2 / 3 - 2s^4 / 15 + 17s^6 / 315 : 1 - tanh(s) / s

function rendija_impedance(c::CaraAreas, om)
    s  = (c.b / 2) * sqrt(1im * om * c.rho0 / c.eta)
    rho_r = c.rho0 / _uno_menos_tanh(s)
    dlt  = c.tau < 1 ? (2c.b / pi) * log(1 / sin(pi * c.tau / 2)) : 0.0
    return 1im * om * (rho_r * c.t + c.rho0 * dlt)
end

function cara_impedance(c::CaraAreas, om)
    c.m <= 0 && return zero(ComplexF64)
    zm = 1im * om * c.m
    c.tau <= 0 && return ComplexF64(zm)
    Y = c.tau / rendija_impedance(c, om) + (1 - c.tau) / zm
    return ComplexF64(1 / Y)
end

# Equivalentes de baja frecuencia (para informes): Rf = 12 eta t / (b^2 tau), ms = m / (1 - tau)
cara_equivalente(c::CaraAreas) = (Rf = c.tau > 0 ? 12c.eta * c.t / (c.b^2 * c.tau) : Inf,
                                  ms = c.m / (1 - c.tau))

# film es la topología (:serie o :paralelo, con Rf y ms) o una CaraAreas (Rf y ms se ignoran)
film_impedance(Rf, ms, om, film::CaraAreas) = cara_impedance(film, om)
film_impedance(Rf, ms, om; film = :serie) = film_impedance(Rf, ms, om, film)

function film_impedance(Rf, ms, om, film::Symbol)
    zm = 1im * om * ms
    film == :serie && return ComplexF64(Rf + zm)
    film == :paralelo || error("película debe ser :serie o :paralelo (recibido: $film)")
    (Rf == 0 || ms == 0) && return zero(ComplexF64)
    return ComplexF64(Rf * zm / (Rf + zm))
end

# Impedancia superficial y absorción
# dloss: pérdidas del aire del plenum (0 = cavidad ideal)
function alpha_at_angle(theta_deg, bulk, phi, h_sample, air;
                        d_air=0.0, Rf=0.0, ms=0.0, react=DEFAULT_REACTION, dloss=0.0,
                        ret=:alpha, Zc_over=nothing, film=:serie)
    (; omega, delta_1, delta_2, mu_1, mu_2, Z1f, Z2f, Z1s, Z2s) = bulk
    rho0, c0 = air.rho0, air.c0

    theta = deg2rad(theta_deg)
    kx = react == :local ? zero(omega) : (omega ./ c0) .* sin(theta)

    kz_1 = sqrt.(delta_1.^2 .- kx.^2)
    kz_2 = sqrt.(delta_2.^2 .- kx.^2)
    if d_air <= 0
        t2 = tan_stable.(kz_2 .* h_sample)
        t1 = tan_stable.(kz_1 .* h_sample)
        D = (1-phi .+ phi.*mu_2) .* (Z1s .- (1-phi).*Z1f.*mu_1) .* t2 .+
            (1-phi .+ phi.*mu_1) .* (Z2f.*mu_2.*(1-phi) .- Z2s) .* t1
        Zs = -1im .* (Z1s.*Z2f.*mu_2 .- Z2s.*Z1f.*mu_1) ./ D
    else
        Zs = Vector{ComplexF64}(undef, length(omega))
        k0 = omega ./ c0
        for n in eachindex(omega)
            kc  = k0[n] * (1 - 1im*dloss)
            Z0c = rho0*c0 * (1 - 1im*dloss)
            if react == :extended
                kzc = sqrt(kc^2 - (k0[n]*sin(theta))^2)
                Zc  = -1im * kc*Z0c/kzc * cot(kzc*d_air)
            else
                Zc  = -1im * Z0c * cot(kc*d_air)
            end
            Zc_over === nothing || (Zc = ComplexF64(Zc_over))
            E1 = exp(1im*kz_1[n]*h_sample)
            E2 = exp(1im*kz_2[n]*h_sample)
            c1 = phi*mu_1[n] + 1 - phi
            c2 = phi*mu_2[n] + 1 - phi
            g1 = Z1s[n] - (1-phi)*Z1f[n]*mu_1[n]
            g2 = Z2s[n] - (1-phi)*Z2f[n]*mu_2[n]

            # sistema 4x4 estático: sin reservar memoria
            Mx = @SMatrix [
                Z1s[n]            -Z1s[n]            Z2s[n]            -Z2s[n];
                Z1f[n]*mu_1[n]    -Z1f[n]*mu_1[n]    Z2f[n]*mu_2[n]    -Z2f[n]*mu_2[n];
                c1                 c1                c2                 c2;
                g1*E1             -g1/E1             g2*E2             -g2/E2
            ]
            rhs = SVector{4, ComplexF64}((1-phi)*Zc, Zc, 1, 0)
            sol = Mx \ rhs
            A1, B1, A2, B2 = sol[1], sol[2], sol[3], sol[4]

            a1, b1 = A1*E1, B1/E1
            a2, b2 = A2*E2, B2/E2
            p0 = Z1f[n]*mu_1[n]*(a1-b1) + Z2f[n]*mu_2[n]*(a2-b2)
            v0 = c1*(a1+b1) + c2*(a2+b2)
            Zs[n] = p0 / v0
        end
    end

    Zs = Zs .+ film_impedance.(Rf, ms, omega; film)
    ret == :Z && return Zs
    R = (Zs .* cos(theta) .- rho0*c0) ./ (Zs .* cos(theta) .+ rho0*c0)
    return 1 .- abs.(R).^2
end

# Promedio angular de alpha con peso w(theta) en radianes; dtheta_deg = x usa trapecio de paso x (antiguo)
function alpha_weighted(bulk, phi, h_sample, air, wfun;
                        theta_min_deg=0.0, theta_max_deg=85.0,
                        dtheta_deg=nothing, npan=nothing, order=4,
                        d_air=0.0, Rf=0.0, ms=0.0, dloss=0.0,
                        react=DEFAULT_REACTION, film=:serie)
    n_omega = length(bulk.omega)
    aat(t) = real.(alpha_at_angle(t, bulk, phi, h_sample, air;
                                  d_air, Rf, ms, dloss, react, film))

    if dtheta_deg === nothing
        theta_max_deg - theta_min_deg < 1e-12 && return aat(theta_min_deg)
        np = npan === nothing ?
             auto_panels(bulk, d_air, theta_min_deg, theta_max_deg, air.c0, react;
                         minpan = max(1, ceil(Int, (theta_max_deg - theta_min_deg) / 20))) : npan
        ths, wq = gl_rule(theta_min_deg, theta_max_deg; npan = np, order)
        num = zeros(Float64, n_omega); den = 0.0
        for k in eachindex(ths)
            wk = wq[k] * wfun(deg2rad(ths[k]))
            num .+= wk .* aat(ths[k])
            den  += wk
        end
        return num ./ den
    end

        # trapecio (antiguo)
    ths = CavAc.theta_nodes(theta_min_deg, theta_max_deg;
                            dth = dtheta_deg)

    w = [wfun(deg2rad(t)) for t in ths]

    wmax = maximum(w)
    active = w .> 1e-4 * wmax

    alphas = [active[k] ? aat(ths[k]) : zeros(n_omega)
              for k in eachindex(ths)]

    num = zeros(Float64, n_omega)
    den = 0.0

    for k in 1:length(ths)-1
        d_theta = deg2rad(ths[k+1] - ths[k])

        num .+= 0.5 .* (
            alphas[k] .* w[k] .+
            alphas[k+1] .* w[k+1]
        ) .* d_theta

        den += 0.5 * (w[k] + w[k+1]) * d_theta
    end

    return num ./ den
end

# Paris
function alpha_diffuse(bulk, phi, h, air; theta_max_deg=78, dtheta_deg=nothing,
                       npan=nothing, order=4, d_air=0.0, Rf=0.0, ms=0.0, dloss=0.0,
                       react=DEFAULT_REACTION, film=:serie)
    if dtheta_deg !== nothing
        return alpha_weighted(bulk, phi, h, air, th -> sin(2th);
                              theta_max_deg, dtheta_deg, d_air, Rf, ms, dloss, react, film)
    end
    np = npan === nothing ?
         auto_panels(bulk, d_air, 0.0, theta_max_deg, air.c0, react; minpan = 3) : npan
    ths, wu = CavAc.paris_rule(theta_max_deg; npan = np, order)
    num = zeros(Float64, length(bulk.omega))
    for k in eachindex(ths)
        num .+= wu[k] .* real.(alpha_at_angle(ths[k], bulk, phi, h, air;
                                              d_air, Rf, ms, dloss, react, film))
    end
    return num
end

# Perfil de profundidades del plenum
const GL_T = (0.5 - 0.5 * 0.8611363116, 0.5 - 0.5 * 0.3399810436,
              0.5 + 0.5 * 0.3399810436, 0.5 + 0.5 * 0.8611363116)
const GL_W = (0.5 * 0.3478548451, 0.5 * 0.6521451549,
              0.5 * 0.6521451549, 0.5 * 0.3478548451)

# Devuelve [(profundidad, peso de área)]:
#   fv           a d2 (bajo el nervio)
# f2           curva d2 + (dA - d2)(1 - (1-t)^p)
#   1 - fv - f2  a dA (bajo la clave)
function depth_profile(dA, f2, d2, fv; p = 2.0)
    f2 <= 1e-4 && fv <= 1e-4 && return [(dA, 1.0)]
    d2e = min(d2, dA)
    wA  = max(0.0, 1 - f2 - fv)
    tot = wA + f2 + fv
    prof = Tuple{Float64, Float64}[]
    wA > 1e-4 && push!(prof, (dA, wA / tot))
    fv > 1e-4 && push!(prof, (d2e, fv / tot))
    if f2 > 1e-4
        for (t, w) in zip(GL_T, GL_W)
            s = 1 - (1 - t)^p
            push!(prof, (d2e + s * (dA - d2e), (f2 / tot) * w))
        end
    end
    return prof
end

# Medias por bandas
function cell_weights(f)
    n  = length(f)
    lf = log.(f)
    [ ((i == n ? lf[n] : (lf[i] + lf[i+1])/2) -
       (i == 1 ? lf[1] : (lf[i-1] + lf[i])/2)) for i in 1:n ]
end

# f ascendente: cada banda [lo,hi) se localiza con búsqueda binaria y se suma con sumas acumuladas
function band_means(f, alpha, fcs, half_ratio)
    if !issorted(f)
        p = sortperm(f); f = f[p]; alpha = alpha[p]
    end
    w   = cell_weights(f)
    cw  = cumsum(w)
    caw = cumsum(alpha .* w)
    fc_out = Float64[]; a_out = Float64[]
    for fc in fcs
        lo, hi = fc / half_ratio, fc * half_ratio
        i0 = searchsortedfirst(f, lo)            # primer f >= lo
        i1 = searchsortedfirst(f, hi) - 1        # último f < hi
        i1 < i0 && continue
        sw  = cw[i1]  - (i0 > 1 ? cw[i0-1]  : 0.0)
        saw = caw[i1] - (i0 > 1 ? caw[i0-1] : 0.0)
        push!(fc_out, fc)
        push!(a_out, saw / sw)
    end
    return fc_out, a_out
end

third_octave(f, alpha; fcs = FC_THIRD) = band_means(f, alpha, fcs, 2^(1/6))

function make_freq(mode::AbstractString, fmin, fmax, df, nper)
    f_lin = collect(fmin:df:fmax)

    npts  = ceil(Int, nper * 3 * log2(fmax/fmin))
    f_log = fmin .* 2.0 .^ ((0:npts) ./ (3*nper))
    f_log = f_log[f_log .<= fmax]

    mode == "Lineal"       && return f_lin
    mode == "Logaritmica"  && return f_log
    return sort!(unique!(vcat(f_lin, f_log)))     # opción "Ambos"
end

# Parámetros
# (clave, etiqueta, valor por defecto); la GUI las usa para dibujar las cajas
const MATERIAL_FIELDS = [
    (:h,        "Espesor h (mm)",            "15"),
    (:sigma,    "Resistividad σ (N·s·m⁻⁴)",  "12516"),
    (:phi,      "Porosidad φ",               "0.913"),
    (:alpha,    "Tortuosidad α∞",            "1.48"),
    (:lambda,   "Λ viscosa (µm)",            "94"),
    (:lamp,     "Λ' térmica (µm)",           "373"),
    (:k0p,      "k0' (×1e-10 m²)",           "53.3"),
]
const SKELETON_FIELDS = [
    (:young,    "Young E (kPa)",                "20000"),
    (:eta_s,    "Pérdidas η_s",                 "0.05"),
    (:theta,    "Ángulo θ oblicua (°)",         "0"),
    (:d_air,    "Profundidad máx. d_A (mm)",    "846"),
    (:rho1,     "Densidad esqueleto (kg/m³)",   "250"),
    (:poisson,  "Coeficiente de Poisson",       "0.15"),
    (:Rf,       "Rf resist. flujo (N·s·m⁻³)",   "0"),
    (:ms,       "ms masa superficial (g·m⁻²)",  "90"),
    (:film_par, "Película Rf‖ms en paralelo (1/0)", "0"),
    (:dloss,    "Pérdidas plenum δ",            "0"),
]

# Película desde los parámetros de la interfaz (los JSON antiguos no tienen film_par: serie)
film_de_params(p) = get(p, :film_par, 0.0) != 0 ? :paralelo : :serie
const ANGLE_FIELDS = [
    (:th0,      "Ángulo central θ₀ (°)",         "45"),
    (:sig_th,   "Anchura σ (°)",                 "16"),
    (:th_min,   "θ mín (°)",                     "30"),
    (:th_max,   "θ máx (°)",                     "53"),
    (:paris_on, "Multiplicar por sin2θ (1/0)",   "0"),
]
const MIX_FIELDS = [
    (:fv,      "fv: fracción bajo el nervio (a d₂)",  "0.20"),
    (:f2,      "f₂: fracción en zona curva (d₂→d_A)", "0.30"),
    (:d2,      "Plenum común d₂ (mm)",                "497"),
    (:curve_p, "Exponente de la curva p",             "2"),
]
# N y M son topes: a baja frecuencia se usan menos modos y armónicos
const COUPLED_FIELDS = [
    (:cav_on,        "Cavidad acoplada (1/0)",                 "0"),
    (:cav_Lp,        "Semianchura de celda Lp (mm)",           "100"),
    (:cav_form,      "Forma curva (0 = fit, 1 = power)",       "0"),
    (:cav_M,         "Tope de armónicos de Floquet M",         "26"),
    (:cav_N,         "Tope de modos por rebanada N",           "26"),
    (:cav_nc,        "Nº de rebanadas del bolsillo",           "24"),
    (:cav_dth,       "Paso θ ponderada (°)",                   "2"),
    (:cav_dth_paris, "Paso θ difusa/Paris (°)",                "3"),
    (:cav_thmax_paris, "θ máx difusa/Paris (°)",               "78"),
    (:cav_rule,      "Cuadratura acoplada (0 = trapecio, 1 = Gauss)", "0"),
    (:cav_npan,      "Paneles Gauss (si cuadratura = 1)",      "8"),
    (:cav_frame,     "Marco elástico de Biot (1/0)",           "0"),
    (:cav_Rc,        "Nervio: resistencia de acoplo Rc (Rayl)",        "0"),
    (:cav_mc,        "Nervio: masa de acoplo mc (kg/m²)",              "0"),
    (:cav_wn,        "Nervio: anchura efectiva wn (mm, 0 = auto)",     "0"),
    (:cav_PA,        "Borde: P_e/A_c (1/m)",                           "0"),
    (:cav_Re,        "Borde: resistencia Re (Pa·s/m²)",                "0"),
    (:cav_me,        "Borde: masa me (kg/m³)",                         "0"),
]
const SIMULATION_FIELDS = [
    (:pasoFrecuencia, "Paso de frecuencia (Hz)", "5"),
    (:fmin, "Frecuencia mínima (Hz)", "10"),
    (:fmax, "Frecuencia máxima (Hz)", "4000"),
    (:nPun, "Puntos por 1/3 de octava", "24"),
]
const SIM_MODES = ["Lineal", "Logaritmica", "Ambos"]

const DP_KEYS = [:phi_m, :sigma_m, :alpha_m, :lambda_m, :lamp_m,
                 :k0p_m, :size, :D0, :Md]     # mismo orden que DP_FIELD_DEFS
const DP_FIELDS = [(DP_KEYS[i], DP_FIELD_DEFS[i][1], DP_FIELD_DEFS[i][2])
                   for i in eachindex(DP_KEYS)]

const ALL_FIELD_GROUPS = (MATERIAL_FIELDS, SKELETON_FIELDS, ANGLE_FIELDS,
                          MIX_FIELDS, COUPLED_FIELDS, SIMULATION_FIELDS, DP_FIELDS)

function default_params()
    d = Dict{Symbol, Any}()
    for grp in ALL_FIELD_GROUPS, (k, _, def) in grp
        d[k] = parse(Float64, def)
    end
    extra = (incidence = :ponderada, react = :cavity_local, sim_mode = "Ambos",
             dp_mode = DP_MODES[1], dp_geom = DP_GEOMS[1])
    return merge(NamedTuple(d), extra)
end

function titulo(p, dp = nothing)
    sub = p.incidence == :oblicua   ? "θ = $(round(Int, p.theta))°" :
          p.incidence == :difusa    ? "promedio 0°–$(round(Int, get(p, :cav_thmax_paris, 78.0)))° (Paris)" :
          p.incidence == :ponderada ? "θ₀=$(round(Int, p.th0))°, σ=$(round(Int, p.sig_th))°" :
                                      "θ = 0°"
    dp_txt = dp === nothing ? "" :
        " — doble porosidad ($(dp.mode == :high ? "contraste alto, $(dp.geom)" : "contraste bajo"))"
    mix_txt = (p.fv > 0 || p.f2 > 0) ?
        ", fv=$(p.fv), f₂=$(p.f2), d₂=$(round(Int, p.d2)) mm, d_A=$(round(Int, p.d_air)) mm" : ""
    loss_txt = (p.dloss > 0 ? ", δ=$(p.dloss)" : "") *
               (film_de_params(p) == :paralelo ? ", película Rf‖ms" : "")
    cav_txt = get(p, :cav_on, 0.0) != 0 ?
        ", cavidad acoplada (2Lp=$(round(Int, 2p.cav_Lp)) mm, M≤$(round(Int, p.cav_M)), N≤$(round(Int, p.cav_N)))" : ""
    return sub * dp_txt * mix_txt * loss_txt * cav_txt
end

# Capa exacta de fluido equivalente (marco rígido) para CavAc, una por frecuencia.
function slab_layers(bulk, h, Rf, ms; frame = :rigido, film = :serie)
    rho, K, om, phib = bulk.rho_eq, bulk.K_e, bulk.omega, bulk.phi_b
    if frame == :biot
        # Losa de Biot con marco libre: el marco se mueve y actúa E (cuadripolo por armónico)
        return [begin
                    mu1, mu2 = bulk.mu_1[n], bulk.mu_2[n]
                    zf1, zf2 = bulk.Z1f[n] * mu1, bulk.Z2f[n] * mu2
                    CavAc.FrameLayer(bulk.delta_1[n], bulk.delta_2[n], zf1, zf2,
                                     phib * mu1 + 1 - phib, phib * mu2 + 1 - phib,
                                     bulk.Z1s[n] - (1 - phib) * zf1, bulk.Z2s[n] - (1 - phib) * zf2,
                                     h, film_impedance(Rf, ms, om[n]; film))
                end for n in eachindex(om)]
    end
    frame == :rigido || error("frame debe ser :rigido o :biot")
    return [CavAc.Layer(ComplexF64(rho[n]), ComplexF64(K[n] / phib), h,
                        film_impedance(Rf, ms, om[n]; film)) for n in eachindex(om)]
end

function alpha_coupled(p, f, bulk, h, air; d_air, Rf, ms, dloss = 0.0)
    film = film_de_params(p)
    d_air > 0 || error("La cavidad acoplada necesita d_A > 0")
    g = CavAc.Geom(; Lp = p.cav_Lp * 1e-3, dA = d_air, d2 = p.d2 * 1e-3,
                   fv = clamp(p.fv, 0.0, 1.0), f2 = clamp(p.f2, 0.0, 1.0),
                   curvep = max(p.curve_p, 0.1),
                   form = p.cav_form != 0 ? :power : :fit)
    dth  = max(p.cav_dth, 0.1)
    dthp = max(p.cav_dth_paris, 0.1)
    thmx = get(p, :cav_thmax_paris, 78.0)
    rule = get(p, :cav_rule, 0.0) != 0 ? :gauss : :trapecio
    npan = max(1, round(Int, get(p, :cav_npan, 8.0)))
    thetas = p.incidence == :normal    ? [0.0] :
             p.incidence == :oblicua   ? [Float64(p.theta)] :
             p.incidence == :ponderada ? CavAc.weighted_nodes(p.th_min, p.th_max; dth, rule, npan = max(1, div(npan, 2))) :
                                         CavAc.paris_nodes_for(thmx; dth = dthp, rule, npan)
    # Hipótesis de nervio compartido y de borde (todo 0 = modelo anterior)
    ext = CavAc.Ext(Rc = max(get(p, :cav_Rc, 0.0), 0.0), mc = max(get(p, :cav_mc, 0.0), 0.0),
                    wn = max(get(p, :cav_wn, 0.0), 0.0) * 1e-3,
                    PA = max(get(p, :cav_PA, 0.0), 0.0), Re = max(get(p, :cav_Re, 0.0), 0.0),
                    me = max(get(p, :cav_me, 0.0), 0.0))
    # store_Y = false: no se guarda Y(theta,f); se calcula en paralelo
    cc = CavAc.build_cache(g, f, thetas; rho0 = air.rho0, c0 = air.c0,
                           M = max(0, round(Int, p.cav_M)),
                           N = max(1, round(Int, p.cav_N)),
                           nc = max(2, round(Int, p.cav_nc)),
                           store_Y = false, delta = Float64(dloss), ext = ext)
    lay = slab_layers(bulk, h, Rf, ms; frame = get(p, :cav_frame, 0.0) != 0 ? :biot : :rigido, film)
    if p.incidence == :normal
        return CavAc.alpha_normal_f(cc, lay)
    elseif p.incidence == :oblicua
        return CavAc.alpha_theta(cc, Float64(p.theta), lay)
    elseif p.incidence == :ponderada
        return CavAc.alpha_weighted_f(cc, lay, p.th_min, p.th_max, p.th0, p.sig_th;
                                      sin2t = p.paris_on != 0, dth,
                                      rule, npan = max(1, div(npan, 2)))
    else
        return CavAc.alpha_paris_f(cc, lay; thmax = thmx, dth = dthp, rule, npan)
    end
end

# Calcula alpha(f) y las bandas de tercio de octava para los parámetros p
function compute_alpha(p; air = air_properties(20.0, 101325.0), verbose = false)
    (p.fmin > 0 && p.fmax > p.fmin && p.pasoFrecuencia > 0) ||
        error("Rango de frecuencias no válido")
    react = p.react

    h_sample     = p.h * 1e-3
    lambda       = p.lambda * 1e-6
    lambda_prime = p.lamp * 1e-6
    k0_prime     = p.k0p * 1e-10
    young        = p.young * 1e3
    d_air        = p.d_air * 1e-3
    ms           = p.ms * 1e-3
    dloss        = max(p.dloss, 0.0)
    Rf           = p.Rf
    film         = film_de_params(p)
    nPun         = max(1, round(Int, p.nPun))
    f = make_freq(p.sim_mode, p.fmin, p.fmax, p.pasoFrecuencia, nPun)

    dp = dp_from_ui(p.dp_mode, p.dp_geom, [p[k] for k in DP_KEYS])
    verbose && dp_report(dp, air)
    phi_b = biot_porosity(p.phi, dp)

    bulk = biot_bulk_waves(f, p.sigma, p.phi, p.alpha, lambda, lambda_prime,
                           k0_prime, p.rho1, young, p.poisson, p.eta_s, air; dp)

    theta0 = deg2rad(p.th0); sig = deg2rad(p.sig_th)
    usep = p.paris_on != 0
    wfun = th -> exp(-(th-theta0)^2 / (2sig^2)) * (usep ? sin(2th) : 1.0)

    fv = clamp(p.fv, 0.0, 1.0)
    f2 = clamp(p.f2, 0.0, 1.0)
    d2 = p.d2 * 1e-3
    pc = max(p.curve_p, 0.1)
    thmx = get(p, :cav_thmax_paris, 78.0)

    function alpha_d(d)
        if p.incidence == :normal
            real.(alpha_at_angle(0.0, bulk, phi_b, h_sample, air; d_air = d, Rf, ms, dloss, react, film))
        elseif p.incidence == :oblicua
            real.(alpha_at_angle(p.theta, bulk, phi_b, h_sample, air; d_air = d, Rf, ms, dloss, react, film))
        elseif p.incidence == :ponderada
            alpha_weighted(bulk, phi_b, h_sample, air, wfun;
                           theta_min_deg = p.th_min, theta_max_deg = p.th_max,
                           d_air = d, Rf, ms, dloss, react, film)
        else
            alpha_diffuse(bulk, phi_b, h_sample, air; theta_max_deg = thmx,
                          d_air = d, Rf, ms, dloss, react, film)
        end
    end

    if get(p, :cav_on, 0.0) != 0
        alpha = alpha_coupled(p, f, bulk, h_sample, air; d_air, Rf, ms, dloss)
    else
        prof  = depth_profile(d_air, f2, d2, fv; p = pc)
        alpha = zeros(Float64, length(f))
        for (dd, w) in prof
            alpha .+= w .* alpha_d(dd)
        end
    end

    fb, ab = third_octave(f, alpha)
    return (; f, alpha, fb, ab, title = titulo(p, dp), p)
end

end
