# Riemann solver for a shock tube of thermal gas and cosmic rays (CRs) with a pre-existing CR
# population and optional CR acceleration at the shock, following Pfrommer et al. 2017,
# MNRAS 465, 4500, Appendix C. CRs are an adiabatic fluid with index γ_cr that is advected with
# the gas and compressed adiabatically across the shock; injected CRs share the same γ_cr.

using QuadGK
using Roots

"""
    SodCRParameters_withCRs

Parameters of a shock tube with pre-existing CRs. Construct with the keyword constructor
`SodCRParameters_withCRs(; kwargs...)` or via [`RiemannParameters`](@ref).
"""
struct SodCRParameters_withCRs
    rhol::Float64          # density left
    rhor::Float64          # density right
    Pl::Float64            # thermal pressure left
    Pr::Float64            # thermal pressure right
    Ul::Float64            # specific thermal energy left
    Ur::Float64            # specific thermal energy right
    P_cr_l::Float64        # CR pressure left
    P_cr_r::Float64        # CR pressure right
    E_cr_l::Float64        # specific CR energy left
    E_cr_r::Float64        # specific CR energy right
    cl::Float64            # sound speed of gas + CRs left
    cr::Float64            # sound speed of gas + CRs right
    M::Float64             # Mach number at which the acceleration efficiency is evaluated
    t::Float64             # time of the solution
    x_contact::Float64     # initial position of the contact discontinuity
    Pe_ratio::Float64      # fraction of the CR pressure carried by electrons
    γ_th::Float64          # adiabatic index of the gas
    γ_cr::Float64          # adiabatic index of the CRs
    A_th::Float64          # thermal adiabat of the left state, P_th = A_th ρ^γ_th
    A_cr::Float64          # CR adiabat of the left state, P_cr = A_cr ρ^γ_cr
    ζ::Float64             # fraction of the dissipated energy injected into CRs
    ξ::Float64             # ζ / (1 - ζ)
end

"""
    SodCRParameters_withCRs(; rhol=1.0, rhor=0.125, Pl=0.0, Pr=0.0, Ul=0.0, Ur=0.0,
                              P_cr_l=0.0, P_cr_r=0.0, E_cr_l=0.0, E_cr_r=0.0,
                              Mach=0.0, t, x_contact=70.0, Pe_ratio=0.01,
                              thetaB=0.0, theta_crit=π/4, dsa_model=-1,
                              γ_th=5/3, γ_cr=4/3)

Set up a shock tube with pre-existing CRs. Thermal states are given by pressure `P` or specific
energy `U`, CR states by pressure `P_cr` or specific energy `E_cr`, on either side.

`dsa_model = -1` gives a two-fluid shock without CR acceleration. Otherwise `dsa_model` selects
the acceleration efficiency (an `AbstractShockAccelerationEfficiency` or 0: Kang07, 1: KR13,
2: Ryu19, 3: CS14, 4: P16). The injected fraction of the dissipated energy is
`ζ = η_B(thetaB) η(Mach, P_cr_r/Pr)`, evaluated at the supplied `Mach` and the upstream
CR-to-thermal pressure ratio; `thetaB` is in degrees and `theta_crit` in radians.
"""
function SodCRParameters_withCRs(; rhol::Float64=1.0, rhor::Float64=0.125,
                                   Pl::Float64=0.0, Pr::Float64=0.0,
                                   Ul::Float64=0.0, Ur::Float64=0.0,
                                   P_cr_l::Float64=0.0, P_cr_r::Float64=0.0,
                                   E_cr_l::Float64=0.0, E_cr_r::Float64=0.0,
                                   Mach::Float64=0.0, t::Float64,
                                   x_contact::Float64=70.0,
                                   Pe_ratio::Float64=0.01,
                                   thetaB::Float64=0.0,
                                   theta_crit::Float64=0.25π,
                                   dsa_model::Union{Int64,<:AbstractShockAccelerationEfficiency}=-1,
                                   γ_th::Float64=5.0 / 3.0,
                                   γ_cr::Float64=4.0 / 3.0)

    Pl, Ul = pressure_and_energy(Pl, Ul, rhol, γ_th, "Pl", "Ul")
    Pr, Ur = pressure_and_energy(Pr, Ur, rhor, γ_th, "Pr", "Ur")
    P_cr_l, E_cr_l = pressure_and_energy(P_cr_l, E_cr_l, rhol, γ_cr)
    P_cr_r, E_cr_r = pressure_and_energy(P_cr_r, E_cr_r, rhor, γ_cr)

    if Pl + P_cr_l <= Pr + P_cr_r
        error("Total pressure left ($(Pl + P_cr_l)) must exceed total pressure right ($(Pr + P_cr_r)).")
    end

    if dsa_model == -1
        ζ = 0.0
    else
        acc_model = select_dsa_model(dsa_model)
        # magnetic obliquity dependent efficiency following Pais+ 2018, MNRAS, 478, 5278
        delta_theta = π / 18.0
        etaB = 0.5 * (tanh((theta_crit - thetaB * π / 180.0) / delta_theta) + 1.0)
        ζ = etaB * η_Ms(acc_model, Mach, P_cr_r / Pr)
    end
    ξ = ζ / (1.0 - ζ)

    cl = √((γ_th * Pl + γ_cr * P_cr_l) / rhol)
    cr = √((γ_th * Pr + γ_cr * P_cr_r) / rhor)

    A_th = Pl * rhol^(-γ_th)
    A_cr = P_cr_l * rhol^(-γ_cr)

    return SodCRParameters_withCRs(rhol, rhor, Pl, Pr, Ul, Ur,
                                   P_cr_l, P_cr_r, E_cr_l, E_cr_r,
                                   cl, cr, Mach, t, x_contact, Pe_ratio,
                                   γ_th, γ_cr, A_th, A_cr, ζ, ξ)
end

"""
    pressure_and_energy(P, U, ρ, γ, P_name="", U_name="")

Complete a (pressure, specific energy) pair from whichever of the two is given. If names are
supplied, both being zero is an error; otherwise a zero pair is returned.
"""
function pressure_and_energy(P::Float64, U::Float64, ρ::Float64, γ::Float64,
                             P_name::String="", U_name::String="")
    if P == 0.0 && U == 0.0
        isempty(P_name) || error("Both $U_name and $P_name are zero! Supply one of them.")
        return 0.0, 0.0
    elseif P == 0.0
        return (γ - 1.0) * ρ * U, U
    elseif U == 0.0
        return P, P / ((γ - 1.0) * ρ)
    end
    return P, U
end

"""
    select_dsa_model(dsa_model)

Map the integer DSA model selection to an efficiency model; models are passed through.
"""
function select_dsa_model(dsa_model::Union{Int64,<:AbstractShockAccelerationEfficiency})
    dsa_model isa AbstractShockAccelerationEfficiency && return dsa_model
    dsa_model == 0 && return Kang07()
    dsa_model == 1 && return KR13()
    dsa_model == 2 && return Ryu19()
    dsa_model == 3 && return CS14()
    dsa_model == 4 && return P16()
    error("Invalid DSA model selection: $dsa_model. Use 0-4, an AbstractShockAccelerationEfficiency, or -1 for no acceleration.")
end


# Shock jump conditions

"""
    post_shock_pressures(xs, par::SodCRParameters_withCRs)

Total, thermal and CR pressure behind the shock for the compression ratio `xs`.
Upstream CRs are compressed adiabatically, the injected CR energy density is
`ε_inj = ξ (ε_th2 - ε_th1 xs^γ_th)` and the energy jump condition
`(P₂ + P₁)(xs - 1) + 2 (xs ε₁ - ε₂) = 0` closes the system (Pfrommer+17, Eqs. 96, 97, 100, 102, 103, 110).
The returned CR pressure contains the pre-existing and the injected CRs.
The thermal pressure follows from these relations with the prefactor `1/(1 + ξ (γ_cr-1)/(γ_th-1))`;
the printed Eq. 109 has `1/(1 + ζ)`, which agrees only for ζ = 0 or ζ = 1/2 at γ_th = 5/3, γ_cr = 4/3.
"""
function post_shock_pressures(xs::Float64, par::SodCRParameters_withCRs)
    P1 = par.Pr + par.P_cr_r
    ε1 = par.Pr / (par.γ_th - 1.0) + par.P_cr_r / (par.γ_cr - 1.0)

    ε_th_ad = par.Pr * xs^par.γ_th / (par.γ_th - 1.0)
    P_cr_ad = par.P_cr_r * xs^par.γ_cr

    # P₂ and ε₂ are linear in ε_th2: P₂ = g ε_th2 + P_rest, ε₂ = (1 + ξ) ε_th2 + ε_rest
    g      = (par.γ_th - 1.0) + (par.γ_cr - 1.0) * par.ξ
    P_rest = P_cr_ad - (par.γ_cr - 1.0) * par.ξ * ε_th_ad
    ε_rest = P_cr_ad / (par.γ_cr - 1.0) - par.ξ * ε_th_ad

    ε_th2 = (xs * ε1 - ε_rest + 0.5 * (xs - 1.0) * (P1 + P_rest)) /
            ((1.0 + par.ξ) - 0.5 * (xs - 1.0) * g)

    P_th2 = (par.γ_th - 1.0) * ε_th2
    P_inj = (par.γ_cr - 1.0) * par.ξ * (ε_th2 - ε_th_ad)

    return P_th2 + P_cr_ad + P_inj, P_th2, P_cr_ad + P_inj
end

"""
    max_compression(par::SodCRParameters_withCRs)

Compression ratio of an infinitely strong shock, where the energy jump condition diverges.
"""
max_compression(par::SodCRParameters_withCRs) =
    1.0 + 2.0 * (1.0 + par.ξ) / ((par.γ_th - 1.0) + (par.γ_cr - 1.0) * par.ξ)

"""
    post_shock_velocity(xs, P2, par::SodCRParameters_withCRs)

Gas velocity behind the shock from mass and momentum conservation (Pfrommer+17, Eq. 104).
"""
post_shock_velocity(xs::Float64, P2::Float64, par::SodCRParameters_withCRs) =
    √((P2 - (par.Pr + par.P_cr_r)) * (xs - 1.0) / (par.rhor * xs))


# Rarefaction wave

"""
    sound_speed_left(ρ, par::SodCRParameters_withCRs)

Sound speed of gas + CRs on the adiabat of the left state at density `ρ`.
"""
@inline sound_speed_left(ρ::Float64, par::SodCRParameters_withCRs) =
    √(par.γ_th * par.A_th * ρ^(par.γ_th - 1.0) + par.γ_cr * par.A_cr * ρ^(par.γ_cr - 1.0))

"""
    rarefaction_velocity(ρ, par::SodCRParameters_withCRs)

Gas velocity at density `ρ` inside or behind the left rarefaction, from the Riemann invariant
`v + I(ρ) = I(ρ_l)` with `I(ρ) = ∫ c_s/ρ dρ` (Pfrommer+17, Eq. 98), evaluated by quadrature.
"""
rarefaction_velocity(ρ::Float64, par::SodCRParameters_withCRs) =
    quadgk(r -> sound_speed_left(r, par) / r, ρ, par.rhol, rtol=1.e-12)[1]

"""
    rarefaction_density(P, par::SodCRParameters_withCRs)

Density on the adiabat of the left state with total pressure `P` (Pfrommer+17, Eq. 101).
Pressures at or above the left pressure return the left density.
"""
function rarefaction_density(P::Float64, par::SodCRParameters_withCRs)
    P >= par.Pl + par.P_cr_l && return par.rhol
    return find_zero(ρ -> par.A_th * ρ^par.γ_th + par.A_cr * ρ^par.γ_cr - P, (0.0, par.rhol), Roots.Brent())
end

"""
    rarefaction_fan_density(x, par::SodCRParameters_withCRs, sol::SodCRSolution)

Density in the rarefaction fan at position `x` relative to the contact, from the C₋ characteristic
`x/t = v(ρ) - c_s(ρ)` (Pfrommer+17, Eq. 108).
"""
function rarefaction_fan_density(x::Float64, par::SodCRParameters_withCRs, sol::SodCRSolution)
    f(ρ) = rarefaction_velocity(ρ, par) - sound_speed_left(ρ, par) - x / par.t
    return find_zero(f, (sol.rho3, par.rhol), Roots.Brent())
end


# Compression ratio

"""
    solve_compression(par::SodCRParameters_withCRs)

Shock compression ratio at which the post-shock velocity from the jump conditions equals the
velocity behind the rarefaction at the same total pressure (Pfrommer+17, Eq. 100).
The root is bracketed between `xs = 1` and the compression at which the post-shock pressure
reaches the left pressure.
"""
function solve_compression(par::SodCRParameters_withCRs)
    P_left = par.Pl + par.P_cr_l
    xs_hi  = find_zero(xs -> post_shock_pressures(xs, par)[1] - P_left,
                       (1.0, prevfloat(max_compression(par))), Bisection())

    function velocity_mismatch(xs)
        P2 = post_shock_pressures(xs, par)[1]
        return post_shock_velocity(xs, P2, par) - rarefaction_velocity(rarefaction_density(P2, par), par)
    end

    return find_zero(velocity_mismatch, (1.0, xs_hi), Bisection())
end


"""
    solve_state(x, par::SodCRParameters_withCRs, sol::SodCRSolution)

Density, velocity, thermal and CR pressure at position `x` relative to the contact.
"""
function solve_state(x::Float64, par::SodCRParameters_withCRs, sol::SodCRSolution)
    t = par.t
    if x <= -par.cl * t
        # undisturbed left state
        return par.rhol, 0.0, par.Pl, par.P_cr_l
    elseif x <= -sol.vt * t
        # rarefaction fan
        ρ = rarefaction_fan_density(x, par, sol)
        return ρ, x / t + sound_speed_left(ρ, par), par.A_th * ρ^par.γ_th, par.A_cr * ρ^par.γ_cr
    elseif x <= sol.v34 * t
        # between rarefaction tail and contact
        return sol.rho3, sol.v34, sol.P3_th, sol.P3_cr
    elseif x <= sol.vs * t
        # between contact and shock
        return sol.rho4, sol.v34, sol.P4_th, sol.P4_cr
    else
        # undisturbed right state
        return par.rhor, 0.0, par.Pr, par.P_cr_r
    end
end


# Main function for solver

"""
    solveSodShockCR_withPrepopulation(x::Vector{Float64}; par::SodCRParameters_withCRs)

Solve the shock tube with pre-existing CRs at positions `x`. `U_tot` follows the convention of the
solver without pre-existing CRs, `P_tot / ((γ_th - 1) ρ)`; `Mach` is the shock speed over the
upstream sound speed of gas + CRs.
"""
function solveSodShockCR_withPrepopulation(x::Vector{Float64}; par::SodCRParameters_withCRs)

    sol = SodCRSolution(x)

    # transform into rest-frame of contact discontinuity
    x_in = sol.x .- par.x_contact

    # post-shock state
    sol.xs   = solve_compression(par)
    sol.rho4 = sol.xs * par.rhor
    sol.P34_tot, sol.P4_th, sol.P4_cr = post_shock_pressures(sol.xs, par)

    # state between rarefaction and contact
    sol.rho3  = rarefaction_density(sol.P34_tot, par)
    sol.xr    = sol.rho3 / par.rhol
    sol.P3_th = par.A_th * sol.rho3^par.γ_th
    sol.P3_cr = par.A_cr * sol.rho3^par.γ_cr

    # wave speeds: contact, shock and rarefaction tail (Pfrommer+17, Eqs. 104, 105, 107)
    sol.v34 = post_shock_velocity(sol.xs, sol.P34_tot, par)
    sol.vs  = sol.v34 * sol.xs / (sol.xs - 1.0)
    sol.vt  = sound_speed_left(sol.rho3, par) - sol.v34

    for i in eachindex(x_in)
        sol.rho[i], sol.v[i], sol.P_th[i], sol.P_cr[i] = solve_state(x_in[i], par, sol)
    end

    sol.P_tot  = sol.P_th .+ sol.P_cr
    sol.P_cr_p = (1.0 - par.Pe_ratio) .* sol.P_cr
    sol.P_cr_e = par.Pe_ratio .* sol.P_cr

    sol.U_tot  = sol.P_tot ./ ((par.γ_th - 1.0) .* sol.rho)
    sol.U_th   = sol.P_th ./ ((par.γ_th - 1.0) .* sol.rho)
    sol.E_cr   = sol.P_cr ./ ((par.γ_cr - 1.0) .* sol.rho)
    sol.E_cr_p = sol.P_cr_p ./ ((par.γ_cr - 1.0) .* sol.rho)
    sol.E_cr_e = sol.P_cr_e ./ ((par.γ_cr - 1.0) .* sol.rho)

    sol.Mach = sol.vs / par.cr

    return sol
end
