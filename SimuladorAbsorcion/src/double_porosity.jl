# double_porosity.jl: modelo de doble porosidad (Olny y Boutin, JASA 114(1), 2003) para el núcleo.
# Lo incluye AbsorcionCore.jl. Las ecuaciones citadas son las del artículo.

using SpecialFunctions

# Bloque JCAL
function jcal_rho(omega, sigma, phi, alpha_infty, lambda, air)
    (; rho0, eta) = air
    Gj = sqrt.(1 .+ (4im .* alpha_infty^2 .* eta .* rho0 .* omega) ./
                     (sigma^2 * lambda^2 * phi^2))
    return (1/phi) .* alpha_infty .* rho0 .*
           (1 .+ (sigma*phi .* Gj) ./ (1im .* omega .* rho0 .* alpha_infty))
end

# Módulo K_eq
function jcal_K(omega, phi, k0_prime, lambda_prime, air)
    (; rho0, gamma, Cp, kappa, P0) = air
    return (1/phi) .* gamma .* P0 ./
           (gamma .- (gamma - 1) ./
             (1 .- (1im .* phi .* kappa ./ (k0_prime .* Cp .* omega .* rho0)) .*
                    sqrt.(1 .+ (1im .* 4 .* rho0 .* omega .* Cp .* k0_prime^2) ./
                               (kappa * lambda_prime^2 * phi^2))))
end

# Funciones de difusión de presión F(x) (Re x > 0)
_coth(x) = real(x) > 20 ? one(x) : coth(x)      # evita desbordamiento
_tanh(x) = real(x) > 20 ? one(x) : tanh(x)

function F_shape(geom::Symbol, x::Number)
    if abs(x) < 1e-3                              # series para x -> 0
        geom === :sphere   && return 1 - x^2/15
    end
    if geom === :sphere
        return 3*(x*_coth(x) - 1)/x^2
    else
        error("Geometría desconocida: $geom")
    end
end

# Modelo semifenomenológico (Ec. 96): F = 1 - j(w/wd) D(w)/D(0)
function F_johnson(w, wd, Md)
    s = 1im .* w ./ wd
    return 1 .- s ./ (s .+ sqrt.(1 .+ (Md/2) .* s))
end
# Sustituye a jcal_equivalent_fluid; devuelve (rho_eq, K_e, phi_biot)
function jcal_equivalent_fluid_dp(omega, sigma, phi, alpha_infty, lambda,
                                   lambda_prime, k0_prime, air; dp=nothing)
    (; eta, P0) = air

    rho_p = jcal_rho(omega, sigma, phi, alpha_infty, lambda, air)
    K_p   = jcal_K(omega, phi, k0_prime, lambda_prime, air)

    if dp === nothing                              # modelo original
        return rho_p, K_p .* phi, phi
    end

    phi_m  = dp.phi_m
    rho_m  = jcal_rho(omega, dp.sigma_m, phi_m, dp.alpha_m, dp.lambda_m, air)
    K_m    = jcal_K(omega, phi_m, dp.k0p_m, dp.lamp_m, air)
    phi_db = phi + (1 - phi)*phi_m                 # Ec. 14

    if dp.mode === :low
        K_db   = 1 ./ (1 ./ K_p .+ (1 - phi) ./ K_m)           # Ec. 80
        rho_db = 1 ./ ((1 - phi) ./ rho_m .+ 1 ./ rho_p)        # Ec. 85
        # Acoplo total: los microporos también participan en el flujo
        return rho_db, K_db .* phi_db, phi_db
    end

    # :high: el flujo va por los mesoporos y los microporos solo absorben presión;
    # por eso Biot usa la phi de los mesoporos y K_e = phi K_db.
    k_m = eta / dp.sigma_m                      # permeabilidad estática de los microporos
    w_e = omega .* P0 ./ (phi_m .* K_m)         # frecuencia efectiva (Ec. 103)
    if dp.geom === :johnson
        wd = (1 - phi)*P0*k_m / (phi_m*eta*dp.D0)            # Ec. 97
        F  = F_johnson(w_e, wd, dp.Md)
    else
        D  = P0*k_m / (eta*phi_m)
        x  = dp.size .* sqrt.(1im .* w_e ./ D)
        F  = F_shape.(dp.geom, x)
    end
    K_db = 1 ./ (1 ./ K_p .+ (1 - phi) .* F ./ K_m)             # Ec. 103
    return rho_p, K_db .* phi, phi
end

# Porosidad que se usa en Biot y en alpha_at_angle
biot_porosity(phi, dp) =
    (dp === nothing || dp.mode !== :low) ? phi : phi + (1 - phi)*dp.phi_m
# Campos de la interfaz y constructor de dp a partir de ellos
const DP_FIELD_DEFS = [
    ("DP: φ_m (micro)",            "0.1"),
    ("DP: σ_m (N·s·m⁻⁴)",          "200000"),
    ("DP: α∞_m",                   "2.5"),
    ("DP: Λ_m viscosa (µm)",       "20"),
    ("DP: Λ'_m térmica (µm)",      "40"),
    ("DP: k0'_m (×1e-10 m²)",      "5"),
    ("DP: r o b (mm)",             "3"),
    ("DP: D(0) (×1e-5 m²)",        "2.2"),
    ("DP: M_d",                    "1"),
]

const DP_MODES = ["Desactivada", "Contraste alto (difusión)", "Contraste bajo (acoplo total)"]
const DP_GEOMS = ["Esfera", "Semifenomenológico"]

# vals = 9 números en el mismo orden que DP_FIELD_DEFS
function dp_from_ui(mode_str::AbstractString, geom_str::AbstractString,
                    vals::AbstractVector{<:Real})
    mode_str == DP_MODES[1] && return nothing
    geom = Dict("Esfera"=>:sphere, "Semifenomenológico"=>:johnson)[geom_str]
    return (; mode = mode_str == DP_MODES[2] ? :high : :low,
              geom,
              phi_m    = vals[1],
              sigma_m  = vals[2],
              alpha_m  = vals[3],
              lambda_m = vals[4]*1e-6,
              lamp_m   = vals[5]*1e-6,
              k0p_m    = vals[6]*1e-10,
              size     = vals[7]*1e-3,
              D0       = vals[8]*1e-5,
              Md       = vals[9])
end

# Frecuencias características (Hz), para comprobar que el modo :high es válido
function dp_report(dp, air)
    dp === nothing && return
    (; eta, P0, rho0) = air
    k_m   = eta/dp.sigma_m
    f_nu  = dp.sigma_m*dp.phi_m/(rho0*dp.alpha_m) / (2pi)          # w_vm
    if dp.geom === :johnson
        f_d = P0*k_m/(dp.phi_m*eta*dp.D0) / (2pi)                  # orden de magnitud de w_d
    else
        f_d = P0*k_m/(dp.phi_m*eta*dp.size^2) / (2pi)
    end
    println("Doble porosidad [$(dp.mode), $(dp.geom)]: f_d ≈ $(round(f_d, digits=1)) Hz, ",
            "f_νm ≈ $(round(f_nu, digits=1)) Hz")
    dp.mode === :high && f_d > 0.3*f_nu &&
        println("f_d no es << f_νm: el modo de contraste alto pierde validez.")
end
