```@meta
CurrentModule = AnalyticMHDTestSolutions
DocTestSetup = quote
    using AnalyticMHDTestSolutions
end
```

# MHD Shock Tubes

The exact solution of the Riemann problem of one-dimensional ideal MHD: two uniform states with arbitrary density, pressure, velocity and magnetic field, separated at `x_contact`.
The normal field ``B_x`` is the same on both sides and constant along the tube.
For ``t > 0`` up to seven waves emerge, from left to right

fast wave, rotational discontinuity, slow wave, contact, slow wave, rotational discontinuity, fast wave.

Fast and slow waves are shocks or rarefactions. They change the magnitude of the transverse field ``\boldsymbol{B}_t = (B_y, B_z)`` but not its direction.
Rotational (Alfvén) discontinuities turn ``\boldsymbol{B}_t`` at fixed magnitude and change only ``\boldsymbol{B}_t`` and the transverse velocity.
Across the contact only the density changes.

The solver returns the *regular* solution (Torrilhon 2003): every shock satisfies the Lax conditions of its family, and there are no intermediate shocks or compound waves.


## Setting up and solving

A non-zero magnetic field or velocity on either side of [`RiemannParameters`](@ref) selects the MHD solver:

```julia
RiemannParameters(; rhol=1.0, rhor=0.125,        # density left and right (L&R)
                    Pl=0.0, Pr=0.0,              # thermal pressure L&R
                    Ul=0.0, Ur=0.0,              # specific thermal energy L&R
                    vl=zeros(3), vr=zeros(3),    # velocity (vx, vy, vz) L&R
                    Bl=zeros(3), Br=zeros(3),    # magnetic field (Bx, By, Bz) L&R
                    gaussian_units=false,        # magnetic pressure B²/(8π) instead of B²/2
                    t,                           # time of the solution
                    x_contact=70.0,              # initial position of the discontinuity
                    γ_th=5.0/3.0)                # adiabatic index of the gas
```

This returns an [`MHDRiemannParameters`](@ref) object, which can also be constructed directly with the same keywords.
As for the hydrodynamic shock tubes, each thermal state is given by its pressure `P` or its specific energy ``U = P / [(\gamma_\mathrm{th} - 1) \rho]``.

* `Bl[1]` and `Br[1]` have to be equal.
* MHD shock tubes with CRs are not supported: CR pressures or energies, or a `dsa_model`, raise an error. `Mach` is not used.
* Fields are in units in which the magnetic pressure is ``B^2/2``, as in Ryu & Jones (1995) and Athena. With `gaussian_units = true` the input and output fields are Gaussian, with magnetic pressure ``B^2/(8\pi)``.

Test 2a of Ryu & Jones (1995) has all seven waves:

```julia
par = RiemannParameters(rhol=1.08, rhor=1.0, Pl=0.95, Pr=1.0, vl=[1.2, 0.01, 0.5],
                        Bl=[2.0, 3.6, 2.0] ./ sqrt(4π), Br=[2.0, 4.0, 2.0] ./ sqrt(4π),
                        t=0.2, x_contact=0.5)
x   = collect(range(0.0, 1.0, length=1001))
sol = solve(x, par)
```

`sol.waves` lists the waves with their positions in ``\xi = (x - x_\mathrm{contact}) / t``:

| `family`   | `kind`        | `speed_left` = `speed_right` |
|:-----------|:--------------|-----------------------------:|
| `:fast`    | `:shock`      | -0.957840                    |
| `:alfven`  | `:rotational` |  0.143728                    |
| `:slow`    | `:shock`      |  0.259691                    |
| `:contact` | `:contact`    |  0.575383                    |
| `:slow`    | `:shock`      |  0.902124                    |
| `:alfven`  | `:rotational` |  1.027452                    |
| `:fast`    | `:shock`      |  2.263788                    |

`sol.states` lists the eight constant states between them.
Left of the contact, `sol.states[4]` has ``\rho = 1.63430``, ``P = 1.93167`` and ``v_x = 0.57538``, as in Table 2A of Ryu & Jones (1995).
The same tube with `Bl = [2.0, 3.6, 2.0]`, `Br = [2.0, 4.0, 2.0]` and `gaussian_units = true` gives the same density, pressure and velocity, and fields that are larger by ``\sqrt{4\pi}``.


## The solution

`solve` returns an [`MHDRiemannSolution`](@ref):

```julia
struct MHDRiemannSolution
    x::Vector{Float64}          # positions
    rho::Vector{Float64}        # density
    P::Vector{Float64}          # thermal pressure
    P_tot::Vector{Float64}      # thermal plus magnetic pressure
    U::Vector{Float64}          # specific thermal energy
    vx::Vector{Float64}         # velocity
    vy::Vector{Float64}
    vz::Vector{Float64}
    Bx::Vector{Float64}         # magnetic field, in the units of the input
    By::Vector{Float64}
    Bz::Vector{Float64}
    waves::Vector{NamedTuple{(:family, :kind, :speed_left, :speed_right),Tuple{Symbol,Symbol,Float64,Float64}}}
    states::Vector{NamedTuple{(:rho, :P, :vx, :vy, :vz, :By, :Bz),NTuple{7,Float64}}}
end
```

* `waves` has the seven waves from left to right, with `family` ∈ (`:fast`, `:alfven`, `:slow`, `:contact`).
* `kind` is one of the following:
  * `:shock`, `:rotational` or `:contact`, at the position `speed_left` = `speed_right`;
  * `:rarefaction`, a fan between `speed_left` and `speed_right`;
  * `:none` if the wave is absent, at the characteristic speed it would have.
* `states[1]` is the left state, `states[8]` the right state, and `states[k + 1]` lies to the right of `waves[k]`.

Inside a rarefaction the solution is interpolated between the states of the integrated fan (at least 1000 steps).


## Zero transverse field and zero normal field

With ``\boldsymbol{B}_t = 0`` on one side, waves can switch the transverse field on or off (switch-on shocks, switch-off rarefactions).
Without a transverse field, fast and slow waves are gas-dynamic wherever the sound speed ``a`` lies above or below, respectively, the Alfvén speed ``c_A = |B_x| / \sqrt{\rho}``.
A gas-dynamic rarefaction that reaches ``a = c_A`` continues as a slow rarefaction.
An example is the Sod tube with a field along the tube:

```julia
par = RiemannParameters(rhol=1.0, rhor=0.125, Pl=1.0, Pr=0.1, Bl=[1.0, 0, 0], Br=[1.0, 0, 0],
                        t=0.2, x_contact=0.5)
```

The solution is the hydrodynamic one, with every wave gas-dynamic:

| Wave | Position in ξ | Notes |
|:-----|:--------------|:------|
| fast rarefaction | -1.290994 to -0.789471 | ends where ``a = c_A`` |
| slow rarefaction | -0.789471 to -0.169401 | |
| contact | 0.841195 | |
| slow shock | 1.844473 | upstream normal velocity between ``a`` and ``c_A`` |

The transverse field and velocity stay zero.

If the transverse field vanishes on both sides, the solution may still have to switch a field on.
That field can point in any direction perpendicular to ``x``: every rotation of a solution about the ``x``-axis is a solution as well, and the solver returns one of them.
A simulation that keeps the transverse field exactly zero cannot follow such a solution.

With ``B_x = 0`` the slow and rotational waves merge with the contact into a tangential discontinuity.
Only the total pressure and ``v_x`` are continuous across it.
They are listed as `:none` at the position of the contact, and the fast waves are magnetosonic.


## Coplanar field reversal: Brio & Wu

In coplanar problems in which the transverse field reverses its direction, such as Brio & Wu (1988) and test 5a of Ryu & Jones (1995), the regular solution turns the field by ``\pi`` in a rotational discontinuity:

```julia
par = RiemannParameters(rhol=1.0, rhor=0.125, Pl=1.0, Pr=0.1, Bl=[0.75, 1.0, 0.0], Br=[0.75, -1.0, 0.0],
                        t=0.1, x_contact=0.5, γ_th=2.0)
```

The waves of this solution are the following:

| Wave | Position in ξ | Notes |
|:-----|:--------------|:------|
| fast rarefaction | -1.792284 to -0.849061 | |
| rotational discontinuity | -0.280742 | turns ``B_y`` from 0.59005 to -0.59005 |
| slow shock | -0.117758 | |
| contact | 0.591547 | |
| slow shock | 1.419872 | |
| fast rarefaction | 3.315280 to 3.683666 | |

These are the positions of the regular solution of Torrilhon (2003) to ``10^{-6}``.

!!! warning
    Numerical schemes do not converge to the regular solution of such problems.
    They produce a slow compound wave, an intermediate shock attached to a slow rarefaction (Brio & Wu 1988; Torrilhon 2003).
    At every resolution, a second-order finite-volume scheme stays about ``3 \times 10^{-3}`` away from the regular solution of Ryu & Jones 5a (L1 error relative to the range of each variable).
    For these tubes compare with a converged high-resolution simulation instead.


## Method

The solver follows the formulation of Torrilhon (2003).
The unknowns are the strengths of the four fast and slow waves and the direction ``\psi^*`` of the transverse field between the slow waves.
The equations are the continuity of ``P``, ``v_x``, ``\boldsymbol{v}_t`` and ``|\boldsymbol{B}_t|`` across the contact.

* **Fast shocks** are parameterised by the upstream normal velocity (after Torrilhon 2003). The compression follows from the shock adiabatic.
* **Slow shocks** are parameterised by the downstream field ``b = b_a (1 - \tanh\sigma)`` (Takahashi & Yamada 2014). For fixed ``b`` the jump conditions reduce to a quadratic.
* **Rarefactions** are integrated with a fourth-order Runge–Kutta scheme along the integral curves, fast fans in ``\ln |\boldsymbol{B}_t|`` and slow fans in arc length.

The contact conditions are solved with a trust-region Newton method from a sequence of starting points. A root is accepted only if it passes all of the following checks:

* all shocks satisfy the Lax conditions;
* the characteristic speed varies monotonically in each fan;
* the waves are ordered;
* the states at the contact do not change when the integration steps are doubled.

If no root passes, `solve` throws an error that lists the problems of the best root found.


## Validation

The solutions have been checked against reference values and conservation laws:

* **Ryu & Jones (1995), Tables 1A, 2A, 4A–4D and 5A:** all intermediate states agree to within ``4 \times 10^{-5}``.
  * Ryu & Jones used small seed fields instead of zero fields in tests 4c and 4d.
  * The solutions with exactly zero fields agree with their tables to ``3 \times 10^{-5}`` (4c) and ``9 \times 10^{-4}`` (4d).
* **Brio & Wu (``\gamma = 2``):** the wave positions are those of Torrilhon's solver to ``10^{-6}``.
* **Jump conditions:** the Rankine–Hugoniot conditions hold across all shocks, rotational discontinuities and contacts to ``10^{-12}``.
* **Finite-volume convergence:** a second-order finite-volume scheme converges to the solutions of Ryu & Jones 1a, 2a and 4a–4d and of the Sod tube with a parallel field. The L1 errors decrease at orders between 0.5 and 1.3, as expected for solutions with discontinuities.


## References

* M. Brio & C. C. Wu (1988), J. Comput. Phys. 75, 400
* D. Ryu & T. W. Jones (1995), ApJ 442, 228
* M. Torrilhon (2003), J. Plasma Phys. 69, 253
* K. Takahashi & S. Yamada (2014), J. Plasma Phys. 80, 255
