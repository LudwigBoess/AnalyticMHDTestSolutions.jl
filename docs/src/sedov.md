```@meta
CurrentModule = AnalyticMHDTestSolutions
DocTestSetup = quote
    using AnalyticMHDTestSolutions
end
```

# Sedov-Taylor Blastwave

The self-similar solution for a point explosion of energy ``E`` in a uniform medium of density ``\rho``, for planar (`Ndim = 1`), cylindrical (`Ndim = 2`) and spherical (`Ndim = 3`) symmetry and any adiabatic index ``\gamma``.
The similarity profiles are the closed-form solution of Book (1991) in the formulation of Kamm & Timmes (2007, *On efficient generation of numerically robust Sedov solutions*, LA-UR-07-2849).

The shock radius grows as

```math
R_s(t) = \left( \frac{E \, t^2}{\alpha \, \rho} \right)^{1/(N_\mathrm{dim} + 2)} \,,
```

with the energy constant ``\alpha`` from the energy integral over the similarity profiles.
``E`` is the total energy for `Ndim = 3`, the energy per unit length for `Ndim = 2`, and the energy per unit area summed over both half-spaces for `Ndim = 1`.
Behind the shock the strong-shock jump conditions give

```math
\rho_s = \rho \, \frac{\gamma + 1}{\gamma - 1} \,, \qquad
v_s = \frac{2 \dot{R}_s}{\gamma + 1} \,, \qquad
P_s = \frac{2 \rho \dot{R}_s^2}{\gamma + 1} \,, \qquad
\dot{R}_s = \frac{2 R_s}{(N_\mathrm{dim} + 2) \, t} \,.
```

Outside the shock the gas is at rest with the background density and pressure.


## Setting up and solving

[`SedovParameters`](@ref) takes the time, the explosion energy, and the specific internal energy and density of the background:

```julia
SedovParameters(time, Etot=1.0, U_background=0.01, rho_background=1.0; Ndim=3, γ=5/3)
solve(r::Vector{<:Real}, par::SedovParameters)
```

The arguments before the semicolon are positional, with the defaults shown.
The background energy only sets the pressure outside the shock and the sound speed for the Mach number; the solution inside the shock is the strong-shock limit.
For a spherical blast wave at ``t = 0.05``:

```julia
par = SedovParameters(0.05, 1.0, 0.01, 1.0; Ndim=3)
r   = collect(range(0.0, 0.5, length=1001))
sol = solve(r, par)
```

gives ``R_s = 0.34747`` (`sol.r_shock`), the post-shock velocity ``v_s = 2.08481`` (`sol.v_shock`) and the shock Mach number ``\dot{R}_s / c_s = 26.37`` (`sol.mach`).
The solution is a [`SedovSolution`](@ref):

```julia
struct SedovSolution
    r::Vector{Float32}      # radii
    vr::Vector{Float64}     # radial velocity
    rho::Vector{Float64}    # density
    P::Vector{Float64}      # pressure
    U::Vector{Float64}      # specific internal energy
    r_shock::Float64        # shock radius
    v_shock::Float64        # gas velocity behind the shock
    xs::Float64             # shock compression ratio
    mach::Float64           # shock speed over the ambient sound speed
    alpha::Float64          # energy constant, E = α ρ R^(ndim+2) / t²
end
```

Values of the energy constant:

| `Ndim` | ``\gamma = 1.4`` | ``\gamma = 5/3`` |
|:------:|:----------------:|:----------------:|
| 1      | 1.077486         | 0.602935         |
| 2      | 0.984074         | 0.564283         |
| 3      | 0.851072         | 0.493590         |

The profiles are tabulated on 100 000 points and interpolated linearly.
For `Ndim` = 1 to 3 and ``1.1 \leq \gamma \leq 3``, ``\alpha`` agrees with a direct numerical integration of the similarity equations to better than ``2 \times 10^{-6}``.
The pressure and velocity profiles agree to ``\sim 2 \times 10^{-6}``, and the density profile, which is steep behind the shock, to ``\sim 4 \times 10^{-4}`` of its post-shock value.

!!! note
    Only a uniform background is supported. The singular case `Ndim = 3`, ``\gamma = 7`` does not work.


## Comparison with simulations

[`get_sedov_solution_from_gadget`](@ref) reads a snapshot and returns the simulation data together with the analytic solution at the same radii:

```julia
get_sedov_solution_from_gadget(filename, blast_center=[3.0, 3.0, 3.0];
                               CRs=false, Nbins=0, Ndim=3)   # returns (data, sol)
```

The snapshot is read by [`get_sedov_data_from_gadget`](@ref):

* It reads the gas blocks `POS`, `VEL`, `RHO`, `U`, `HSML`, and `MACH` if present, sorted by the distance from `blast_center`.
* Radii are measured in three dimensions, so for `Ndim < 3` set the unused coordinates of `blast_center` to those of the particles.
* `data.vr` is the speed ``|\mathbf{v}|`` of the particles.
* The particle mass is taken from the header mass table; a `MASS` block is not read.
* `Nbins > 0` averages the particles in `Nbins` radial bins of equal width out to the largest radius; empty bins are dropped.
* `CRs = true` also reads the CR pressure `CRpP` with ``\gamma_\mathrm{cr} = 4/3``, adds it to the pressure and energy, and treats the gas with the effective adiabatic index 7/5.

The analytic solution uses the snapshot time, the total kinetic, thermal and CR energy of the particles, and the ambient density and the median specific internal energy of the outermost 1% of the particles (or bins).
The snapshot must therefore extend into undisturbed gas.
For example:

```julia
data, sol = get_sedov_solution_from_gadget("snap_010", [3.0, 3.0, 3.0], Nbins=200)

data.r, data.rho    # simulation
sol.r, sol.rho      # analytic solution at the same radii
```
