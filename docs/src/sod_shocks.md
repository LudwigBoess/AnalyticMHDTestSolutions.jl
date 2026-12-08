```@meta
CurrentModule = AnalyticMHDTestSolutions
DocTestSetup = quote
    using AnalyticMHDTestSolutions
end
```

# Sod Shocks

A shock tube starts from a left (high-pressure) and a right (low-pressure) state at rest, separated at `x_contact`.
For ``t > 0`` a rarefaction wave runs into the left state and a shock into the right state, with a contact discontinuity in between.
Three variants are available:

| Set-up                                                          | Parameter type                      | Solution type       |
|:----------------------------------------------------------------|:------------------------------------|:--------------------|
| pure hydrodynamics                                              | [`SodParameters`](@ref)             | `SodHydroSolution`  |
| CR acceleration at the shock, no pre-existing CRs               | [`SodCRParameters_noCRs`](@ref)     | `SodCRSolution`     |
| pre-existing CRs on either side, with or without CR acceleration | [`SodCRParameters_withCRs`](@ref)   | `SodCRSolution`     |

Shock tubes with magnetic fields or moving states are solved by the exact MHD Riemann solver, see [MHD Shock Tubes](@ref).


## Setting up the initial conditions

The helper function [`RiemannParameters`](@ref) takes all parameters as keyword arguments and returns the parameter object of the matching solver:

```julia
RiemannParameters( ;rhol::Float64=1.0, rhor::Float64=0.125,      # density left and right (L&R)
                    Pl::Float64=0.0,   Pr::Float64=0.0,          # thermal pressure L&R
                    Ul::Float64=0.0,   Ur::Float64=0.0,          # specific thermal energy L&R
                    P_cr_l::Float64=0.0, P_cr_r::Float64=0.0,    # CR pressure L&R
                    E_cr_l::Float64=0.0, E_cr_r::Float64=0.0,    # specific CR energy L&R
                    Bl::AbstractVector{<:Real} = zeros(3),       # B-field left (MHD solver)
                    Br::AbstractVector{<:Real} = zeros(3),       # B-field right (MHD solver)
                    vl::AbstractVector{<:Real} = zeros(3),       # velocity left (MHD solver)
                    vr::AbstractVector{<:Real} = zeros(3),       # velocity right (MHD solver)
                    gaussian_units::Bool=false,                  # magnetic pressure B²/(8π) instead of B²/2
                    Mach::Float64=0.0,                           # target Mach number
                    t::Float64,                                  # time of the solution
                    x_contact::Float64=70.0,                     # initial position of the contact discontinuity
                    γ_th::Float64=5.0/3.0,                       # adiabatic index of the gas
                    γ_cr::Float64=4.0/3.0,                       # adiabatic index of CRs
                    Pe_ratio::Float64=0.01,                      # fraction of the CR pressure carried by electrons
                    thetaB::Float64=0.0,                         # angle between magnetic field and shock normal in degrees
                    theta_crit::Float64=(π/4.0),                 # critical angle for the obliquity dependent efficiency in radians
                    dsa_model::Union{Int64,<:AbstractShockAccelerationEfficiency}=-1,   # diffusive shock acceleration model
                    xs_first_guess::Float64=4.7,                 # first guess of the shock compression (no pre-existing CRs)
                    verbose::Bool=false)
```

Each thermal state is given by its pressure `P` or its specific energy ``U = P / [(\gamma_\mathrm{th} - 1) \rho]``,
each CR state by its pressure `P_cr` or its specific energy ``E_\mathrm{cr} = P_\mathrm{cr} / [(\gamma_\mathrm{cr} - 1) \rho]``.
A non-zero CR pressure or energy on either side selects the solver with pre-existing CRs.
A non-zero magnetic field or velocity on either side selects the MHD solver (see [MHD Shock Tubes](@ref)), which cannot be combined with CRs.


## Hydrodynamic Sod shocks

For a pure hydro shock supply the left and right states, or the left state and a target Mach number from which the right pressure is found.
For a shock with Mach 10 at time 1.5:

```julia
par = RiemannParameters(Ul=100.0, Mach=10.0, t=1.5)
```

This returns a parameter object for a pure hydro Sod shock, here with `Pl = 66.667` and `Pr = 0.104989`:

```julia
struct SodParameters

    rhol::Float64           # density left
    rhor::Float64           # density right
    Pl::Float64             # pressure left
    Pr::Float64             # pressure right
    Ul::Float64             # specific internal energy left
    Ur::Float64             # specific internal energy right
    cl::Float64             # sound speed left
    cr::Float64             # sound speed right
    M::Float64              # Mach number
    t::Float64              # time
    x_contact::Float64      # initial position of the contact discontinuity
    γ_th::Float64           # adiabatic index of the gas
    γ_exp::Float64          # helper variable
    η2::Float64             # helper variable

end
```


## Sod shocks with CR acceleration

The keyword argument `dsa_model` selects the acceleration efficiency ``\eta(\mathcal{M}, X_\mathrm{cr})`` from [DiffusiveShockAccelerationModels.jl](https://github.com/LudwigBoess/DiffusiveShockAccelerationModels.jl):

* `dsa_model=0`: [Kang et al. (2007)](http://arxiv.org/abs/0704.1521)
* `dsa_model=1`: [Kang & Ryu (2013)](https://arxiv.org/abs/1212.3246)
* `dsa_model=2`: [Ryu et al. (2019)](https://arxiv.org/abs/1905.04476), fitted for ``2.25 < \mathcal{M} \leq 5`` and extrapolated to all Mach numbers
* `dsa_model=3`: [Caprioli & Spitkovsky (2014)](https://doi.org/10.1088/0004-637X/783/2/91), taken as half of Kang & Ryu (2013) following [Vazza et al. (2016)](https://doi.org/10.1093/mnras/stw584)
* `dsa_model=4`: constant efficiency of [Pfrommer et al. (2017)](https://arxiv.org/abs/1604.07399)

Any `AbstractShockAccelerationEfficiency` can be passed instead of an integer, e.g. `dsa_model = Kang24_p()`, or `dsa_model = P16(0.05, 0.1)` for a constant efficiency of 0.1.
The model constructors need `using DiffusiveShockAccelerationModels`.

The fraction of the energy dissipated at the shock that goes into CRs is

```math
\zeta = \eta_B(\theta_B) \, \eta(\mathcal{M}, X_\mathrm{cr}) \,, \qquad
\eta_B = \frac{1}{2} \left[ \tanh\left( \frac{\theta_\mathrm{crit} - \theta_B}{\pi/18} \right) + 1 \right] \,,
```

with the magnetic obliquity dependence of Pais et al. (2018, MNRAS 478, 5278) and the upstream CR-to-thermal pressure ratio ``X_\mathrm{cr} = P_\mathrm{cr,r} / P_\mathrm{r}``.
The injected CR energy density is ``\varepsilon_\mathrm{inj} = \zeta \, \varepsilon_\mathrm{diss}``, where the dissipated energy is the thermal energy behind the shock in excess of adiabatic compression plus the injected energy,
``\varepsilon_\mathrm{diss} = \varepsilon_\mathrm{th,4} + \varepsilon_\mathrm{inj} - \varepsilon_\mathrm{th,r} x_s^{\gamma_\mathrm{th}}``.
Injected CRs have the adiabatic index `γ_cr`.

!!! note
    ``\eta`` is evaluated at the supplied `Mach`, not at the Mach number of the solution, which is lower because CR acceleration softens the shock.
    ``\eta_B`` is slightly below one even for `thetaB = 0` (0.99988 for the default `theta_crit`), so `dsa_model=4` gives ``\zeta = 0.49994``.

`Pe_ratio` splits the CR pressure into protons, `(1 - Pe_ratio) P_cr`, and electrons, `Pe_ratio P_cr`, in the output fields `P_cr_p`, `P_cr_e`, `E_cr_p` and `E_cr_e`.

### No pre-existing CRs in the shock tube

The shock tube with CR acceleration of [Pfrommer et al. (2017)](https://arxiv.org/abs/1604.07399) (Table 1, "th+inj"):

```julia
par = RiemannParameters(Pl=63.499, Pr=0.1, t=1.5, dsa_model=4)
```

returns a [`SodCRParameters_noCRs`](@ref) object (`cr_sod_shock_noprepopulation.jl`, Appendix B of the paper).
Its solution has the shock compression ratio ``x_s = 4.741`` and Mach number ``\mathcal{M} = 9.556`` (paper: 4.74 and 9.56).

This solver finds ``x_s`` by a secant iteration started at `xs_first_guess`.
If the guess is far from the solution, e.g. the default 4.7 for a weak efficiency that keeps ``x_s`` close to the hydrodynamic value, the iteration can leave the physical range and throw a `DomainError`.
Pass a closer guess,

```julia
par = RiemannParameters(Pl=63.499, Pr=0.1, Mach=10.0, t=1.5, dsa_model=Kang24_p(), xs_first_guess=3.9)
```

or let [`find_xs_first_guess`](@ref) scan for one (see [Utility](@ref)).

### Pre-existing CRs in the shock tube

With CRs on either side the gas is a composite of thermal gas and CRs with adiabatic indices `γ_th` and `γ_cr`, following Appendix C of [Pfrommer et al. (2017)](https://arxiv.org/abs/1604.07399):

* CRs are advected with the gas and compressed adiabatically, also across the shock: ``P_\mathrm{cr,4} = P_\mathrm{cr,r} \, x_s^{\gamma_\mathrm{cr}} + P_\mathrm{inj}``.
* In the rarefaction wave both components follow the adiabats of the left state. The velocity follows from the Riemann invariant ``v + \int c_s / \rho \, \mathrm{d}\rho`` with the sound speed of the composite, ``c_s^2 = (\gamma_\mathrm{th} P_\mathrm{th} + \gamma_\mathrm{cr} P_\mathrm{cr}) / \rho``.
* With a `dsa_model` a fraction ``\zeta`` of the dissipated energy is injected as CRs at the shock, as above. Without one (`dsa_model = -1`) there is no injection.

The shock tube of Pfrommer et al. (2017, Table 1, "CR+inj"), with ``P_\mathrm{cr} / P_\mathrm{th} = 2`` on the left and 1 on the right:

```julia
par = RiemannParameters(Pl=17.172, P_cr_l=34.344, Pr=0.05, P_cr_r=0.05,
                        Mach=10.0, t=0.35, x_contact=5.0, dsa_model=4)
sol = solve(collect(0.0:0.01:10.0), par)
```

returns a [`SodCRParameters_withCRs`](@ref) object.
The solution has ``x_s = 4.780`` and ``\mathcal{M} = 9.559`` (paper: 4.78 and 9.56); without `dsa_model` it has ``x_s = 3.900`` and ``\mathcal{M} = 10.000`` (paper: 3.90 and 10.00).

* `Mach` only sets the acceleration efficiency. The right state cannot be derived from a target Mach number when CRs are present: supply `Pr` or `Ur`.
* The total pressure on the left has to exceed the one on the right.
* `sol.Mach` is the shock speed over the upstream sound speed of gas and CRs (Pfrommer et al. 2017, Eq. 33).
* The compression ratio is bracketed between 1 and the compression at which the post-shock pressure reaches the left pressure, so no first guess is needed.

!!! note
    The thermal pressure behind the shock follows from the energy jump condition as
    ``P_\mathrm{th,4} = \left[ P_{34} - P_\mathrm{cr,r} x_s^{\gamma_\mathrm{cr}} + \xi k P_\mathrm{th,r} x_s^{\gamma_\mathrm{th}} \right] / (1 + \xi k)``
    with ``\xi = \zeta / (1 - \zeta)`` and ``k = (\gamma_\mathrm{cr} - 1) / (\gamma_\mathrm{th} - 1)``.
    The printed Eq. (109) of Pfrommer et al. (2017) has the prefactor ``1 / (1 + \zeta)`` instead, which agrees only for ``\zeta = 0`` and ``\zeta = 1/2`` at the default adiabatic indices.


## Solving the shock

To solve the shock with the given initial condition call

```julia
sol = solve(x, par)
```

with `par` being any of the above parameter objects; multiple dispatch picks the solver.

`x` is an array of sample positions along the tube, or your particle positions to make calculating errors easier.
You can also pass a single position if you are only interested in one part of the shock, e.g. `x = [86.0]` for the post-shock region.

Relative to `x_contact` the head of the rarefaction wave is at ``-c_l t``, its tail at ``-v_t t``, the contact at ``v_{34} t`` and the shock at ``v_s t``.
Region 3 lies between the rarefaction tail and the contact, region 4 between the contact and the shock.
For strong shocks ``v_t < 0``, i.e. the tail has moved to the right of `x_contact`.

For the pure hydro case the solution is:

```julia
mutable struct SodHydroSolution
    x::Array{Float64,1}         # array of given positions
    rho::Array{Float64,1}       # array of densities along the tube
    rho4::Float64               # density between contact and shock
    rho3::Float64               # density between rarefaction and contact
    P::Array{Float64,1}         # array of pressures along the tube
    P34::Float64                # pressure between rarefaction and shock
    U::Array{Float64,1}         # array of specific internal energies along the tube
    v::Array{Float64,1}         # array of velocities along the tube
    v34::Float64                # velocity between rarefaction and shock
    vt::Float64                 # speed of the rarefaction tail
    vs::Float64                 # shock speed
    Mach::Float64               # Mach number
end
```

For both CR solvers it is:

```julia
mutable struct SodCRSolution
    x::Array{Float64,1}         # array of given positions
    rho::Array{Float64,1}       # density
    rho3::Float64               # density between rarefaction and contact
    rho4::Float64               # density between contact and shock
    P_tot::Array{Float64,1}     # total pressure
    P_th::Array{Float64,1}      # thermal pressure
    P_cr::Array{Float64,1}      # CR pressure
    P_cr_p::Array{Float64,1}    # CR proton pressure
    P_cr_e::Array{Float64,1}    # CR electron pressure
    P34_tot::Float64            # total pressure between rarefaction and shock
    P3_th::Float64              # thermal pressure in region 3
    P3_cr::Float64              # CR pressure in region 3
    P4_th::Float64              # thermal pressure in region 4
    P4_cr::Float64              # CR pressure in region 4, pre-existing and injected
    U_tot::Array{Float64,1}     # P_tot / ((γ_th - 1) ρ)
    U_th::Array{Float64,1}      # specific thermal energy
    E_cr::Array{Float64,1}      # specific CR energy (only filled with pre-existing CRs)
    E_cr_p::Array{Float64,1}    # specific CR proton energy
    E_cr_e::Array{Float64,1}    # specific CR electron energy
    v::Array{Float64,1}         # velocity
    v34::Float64                # velocity between rarefaction and shock
    vt::Float64                 # speed of the rarefaction tail
    vs::Float64                 # shock speed
    xs::Float64                 # shock compression ratio rho4 / rhor
    xr::Float64                 # rarefaction compression ratio rho3 / rhol
    Mach::Float64               # shock Mach number
end
```


## Utility

```julia
find_xs_first_guess(Ul::Float64, Mach::Float64, CR_seed::Float64=0.0;
                    xs_start::Float64=3.8, delta_xs::Float64=1.e-4,
                    dsa_model=2, thetaB::Float64=0.0, verbose::Bool=false)
```

sets up the pure hydro shock for `Ul` and `Mach`, then increases the guess from `xs_start` in steps of `delta_xs` until the solver without pre-existing CRs succeeds, and returns that guess:

```julia
p     = RiemannParameters(Ul=100.0, Mach=10.0, t=1.5)
guess = find_xs_first_guess(100.0, 10.0, dsa_model=2)
par   = RiemannParameters(Pl=p.Pl, Pr=p.Pr, Mach=10.0, t=1.5, dsa_model=2, xs_first_guess=guess)
```

It is only needed for the solver without pre-existing CRs.
With `CR_seed > 0` the CR pressures are `CR_seed` times the thermal ones, the solver with pre-existing CRs is used, and `xs_start` is returned.
