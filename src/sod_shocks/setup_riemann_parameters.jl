include("sod_shock.jl")
#include("cr_sod_shock_main.jl")
include("cr_sod_shock_noprepopulation.jl")
include("cr_sod_shock_withprepopulation.jl")
include("mhd_shock_tube.jl")


"""
    RiemannParameters(;rhol::Float64=1.0, rhor::Float64=0.125,      # density left and right (L&R)
                       Pl::Float64=0.0,   Pr::Float64=0.0,          # pressure L&R
                       Ul::Float64=0.0,   Ur::Float64=0.0,          # internal energy L&R
                       P_cr_l::Float64=0.0, P_cr_r::Float64=0.0,    # CR pressure L&R
                       E_cr_l::Float64=0.0, E_cr_r::Float64=0.0,    # CR energy L&R
                       Bl::AbstractVector{<:Real} = zeros(3),        # B-field left
                       Br::AbstractVector{<:Real} = zeros(3),        # B-field right
                       vl::AbstractVector{<:Real} = zeros(3),        # velocity left
                       vr::AbstractVector{<:Real} = zeros(3),        # velocity right
                       gaussian_units::Bool=false,                  # magnetic pressure B²/(8π) instead of B²/2
                       Mach::Float64=0.0,                           # target Mach number
                       t::Float64,                                  # time of the solution
                       x_contact::Float64=70.0,                     # position of the contact discontinuity along the tube
                       γ_th::Float64=5.0/3.0,                       # adiabatic index of the gas
                       γ_cr::Float64=4.0/3.0,                       # adiabatic index of CRs
                       Pe_ratio::Float64=0.01,                      # ratio of proton to electron energy in acceleration
                       thetaB::Float64=0.0,                         # angle between magnetic field and shock normal
                       theta_crit::Float64=(π/4.0),                 # critical angle for B/Shock angle efficiency
                       dsa_model::Int64=-1,                         # diffuse shock acceleration model
                       xs_first_guess::Float64=4.7,                 # first guess of the resulting shock compression
                       verbose::Bool=true)

Wrapper function to set up parameter objects for different kinds of Riemann problems.
A non-zero magnetic field or velocity on either side selects the exact MHD solver
([`MHDRiemannParameters`](@ref)), which cannot be combined with CRs.
"""
function RiemannParameters(;rhol::Float64=1.0, rhor::Float64=0.125,      # density left and right (L&R)
                            Pl::Float64=0.0,   Pr::Float64=0.0,          # pressure L&R
                            Ul::Float64=0.0,   Ur::Float64=0.0,          # internal energy L&R
                            P_cr_l::Float64=0.0, P_cr_r::Float64=0.0,    # CR pressure L&R
                            E_cr_l::Float64=0.0, E_cr_r::Float64=0.0,    # CR energy L&R
                            Bl::AbstractVector{<:Real} = zeros(3),        # B-field left
                            Br::AbstractVector{<:Real} = zeros(3),        # B-field right
                            vl::AbstractVector{<:Real} = zeros(3),        # velocity left
                            vr::AbstractVector{<:Real} = zeros(3),        # velocity right
                            gaussian_units::Bool=false,                  # magnetic pressure B²/(8π) instead of B²/2
                            Mach::Float64=0.0,                           # target Mach number
                            t::Float64,                                  # time of the solution
                            x_contact::Float64=70.0,                     # position of the contact discontinuity along the tube
                            γ_th::Float64=5.0/3.0,                       # adiabatic index of the gas
                            γ_cr::Float64=4.0/3.0,                       # adiabatic index of CRs
                            Pe_ratio::Float64=0.01,                      # ratio of proton to electron energy in acceleration
                            thetaB::Float64=0.0,                         # angle between magnetic field and shock normal
                            theta_crit::Float64=(π/4.0),                 # critical angle for B/Shock angle efficiency
                            dsa_model::Union{Int64,<:AbstractShockAccelerationEfficiency}=-1,                         # diffuse shock acceleration model
                            xs_first_guess::Float64=4.7,                 # first guess of the resulting shock compression
                            verbose::Bool=false)


    seed_crs = (P_cr_l != 0.0 || P_cr_r != 0.0 || E_cr_l != 0.0 || E_cr_r != 0.0)

    # magnetic field or moving states -> exact MHD solver
    if any(!iszero, Bl) || any(!iszero, Br) || any(!iszero, vl) || any(!iszero, vr)
        (seed_crs || dsa_model != -1) && error("MHD shock tubes with CRs are not supported.")
        if verbose
            @info "Setting up parameters for MHD shock tube."
        end
        return MHDRiemannParameters(rhol=rhol, rhor=rhor, Pl=Pl, Pr=Pr, Ul=Ul, Ur=Ur,
                                    vl=vl, vr=vr, Bl=Bl, Br=Br, t=t, x_contact=x_contact,
                                    γ_th=γ_th, gaussian_units=gaussian_units)
    end

    # only the pure hydro solver can set up the left state from a Mach number
    if Pl == 0.0 && Ul == 0.0 && (Mach == 0.0 || dsa_model != -1 || seed_crs)
        error("Both Ul and Pl are zero! Please supply initial pressure values.")
    end

    # pure hydro case -> no pre-existing CRs and no DSA model selected
    if !seed_crs && dsa_model == -1

         if verbose
             @info "Setting up parameters for pure hydro Sod-shock."
         end

         return SodParameters(rhol=rhol, rhor=rhor, Pl=Pl, Pr=Pr,
                              Ul=Ul, Ur=Ur, Mach=Mach, t=t,
                              x_contact=x_contact, γ_th=γ_th)

    end

    if dsa_model != -1

        if verbose
            @info "Setting up parameters for Sod-shock with CR acceleration."
        end

        if !seed_crs

            if verbose
                @info "No seed CRs."
            end

            return SodCRParameters_noCRs(rhol=rhol, rhor=rhor,
                                         Pl=Pl, Pr=Pr, Ul=Ul, Ur=Ur,
                                         Mach=Mach, t=t, x_contact=x_contact,
                                         Pe_ratio=Pe_ratio, γ_th=γ_th, γ_cr=γ_cr,
                                         thetaB=thetaB, theta_crit=theta_crit,
                                         dsa_model=dsa_model,
                                         xs_first_guess=xs_first_guess)
        else
            if verbose
                @info "With seed CRs."
            end

            return SodCRParameters_withCRs(rhol=rhol, rhor=rhor,
                                           Pl=Pl, Pr=Pr, Ul=Ul, Ur=Ur,
                                           P_cr_l=P_cr_l, P_cr_r=P_cr_r,
                                           E_cr_l=E_cr_l, E_cr_r=E_cr_r,
                                           Mach=Mach, t=t, x_contact=x_contact,
                                           Pe_ratio=Pe_ratio, γ_th=γ_th, γ_cr=γ_cr,
                                           thetaB=thetaB, theta_crit=theta_crit,
                                           dsa_model=dsa_model)
        end #
    end # dsa_model != -1

    # pre-existing CRs without CR acceleration
    if verbose
        @info "Setting up parameters for multicomponent shock without CR acceleration."
    end

    return SodCRParameters_withCRs(rhol=rhol, rhor=rhor, Pl=Pl, Pr=Pr,
                                   Ul=Ul, Ur=Ur, P_cr_l=P_cr_l, P_cr_r=P_cr_r,
                                   E_cr_l=E_cr_l, E_cr_r=E_cr_r,
                                   Mach=Mach, t=t, x_contact=x_contact,
                                   Pe_ratio=Pe_ratio, γ_th=γ_th, γ_cr=γ_cr,
                                   dsa_model=-1)

end # RiemannParameters


"""
    find_xs_first_guess(Ul::Float64, Mach::Float64, CR_seed::Float64=0.0;
                        xs_start::Float64=3.8, delta_xs::Float64=1.e-4,
                        dsa_model::Int64=2, thetaB::Float64=0.0,
                        verbose::Bool=false)

Iterates to a first guess of the compression ratio `xs` that gives a solution.
"""
function find_xs_first_guess(Ul::Float64, Mach::Float64, CR_seed::Float64=0.0;
                             xs_start::Float64=3.8, delta_xs::Float64=1.e-4,
                             dsa_model::Union{Int64,<:AbstractShockAccelerationEfficiency}=2, 
                             thetaB::Float64=0.0, verbose::Bool=false)

    xs_first_guess = xs_start
    p = RiemannParameters(Ul=Ul, Mach=Mach,
                          t=1.5, verbose=verbose)

    while true
        if verbose
            println(xs_first_guess)
        end

        try
            P_cr_l = CR_seed * p.Pl
            P_cr_r = CR_seed * p.Pr

            par = RiemannParameters(Pl=p.Pl, Pr=p.Pr,
                                    P_cr_l=P_cr_l, P_cr_r=P_cr_r,
                                    thetaB = thetaB, Mach = Mach,
                                    xs_first_guess = xs_first_guess,
                                    t=1.5, dsa_model = dsa_model,
                                    verbose = verbose)

            solve([86.0], par)

            break
        catch
            xs_first_guess += delta_xs
            if xs_first_guess > 6.0
                error("no convergence found!")
            end
        end

    end
    return xs_first_guess
end


