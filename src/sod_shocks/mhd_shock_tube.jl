# Exact Riemann solver for 1D ideal MHD, regular solutions: fast and slow shocks and rarefactions,
# rotational discontinuities and the contact (Ryu & Jones 1995, ApJ 442, 228; Torrilhon 2003,
# J. Plasma Phys. 69, 253). The normal field Bx is constant; internally the magnetic pressure is B²/2.
#
# The solution consists of, from left to right: fast wave, rotational discontinuity, slow wave,
# contact, slow wave, rotational discontinuity, fast wave. Fast and slow waves keep the direction of
# the transverse field and change its magnitude b; rotational discontinuities turn it at fixed b.
# The unknowns are the strengths of the four fast and slow waves and the field direction ψ* between
# the slow waves; the equations are continuity of p, vx, vt and of the transverse field magnitude
# across the contact (Torrilhon 2003).
#
# Wave orientation: `dir = -1` for left-going waves, whose known (upstream) state is on the left,
# `dir = +1` for right-going waves, whose known state is on the right.

using NLsolve
using Roots

"""
    MHDState

Primitive state (ρ, p, vx) with transverse velocity `vt` and transverse field `bt` (2-vectors).
"""
struct MHDState
    ρ::Float64
    p::Float64
    vx::Float64
    vt::NTuple{2,Float64}
    bt::NTuple{2,Float64}
end

@inline norm2(v::NTuple{2,Float64}) = sqrt(v[1]^2 + v[2]^2)
@inline unit_angle(ψ) = (cos(ψ), sin(ψ))
@inline total_pressure(W::MHDState, Bx) = W.p + 0.5 * (Bx^2 + W.bt[1]^2 + W.bt[2]^2)

"""
    mhd_speeds(ρ, p, b, Bx, γ)

Squared sound, normal Alfvén, fast and slow speeds for transverse field magnitude `b`, and
c_f² - a² and c_f² - c_A², each evaluated without cancellation.
"""
@inline function mhd_speeds(ρ, p, b, Bx, γ)
    a2  = γ * p / ρ
    cA2 = Bx^2 / ρ
    ct2 = b^2 / ρ
    s   = a2 + cA2 + ct2
    disc = sqrt(max(s^2 - 4a2 * cA2, 0.0))
    cf2 = 0.5 * (s + disc)
    cs2 = cf2 > 0 ? a2 * cA2 / cf2 : 0.0
    # (c_f² - a²)(c_f² - c_A²) = c_f² c_t²: take the factor without cancellation directly
    if a2 >= cA2
        df_A = 0.5 * (a2 - cA2 + ct2 + disc)
        df_a = df_A > 0 ? cf2 * ct2 / df_A : 0.0
    else
        df_a = 0.5 * (cA2 - a2 + ct2 + disc)
        df_A = df_a > 0 ? cf2 * ct2 / df_a : 0.0
    end
    return a2, cA2, cf2, cs2, df_a, df_A
end

"""
    mhd_wave_speed(W, family, dir, Bx, γ)

Characteristic speed vx + dir c of the `:fast`, `:alfven` or `:slow` family in state `W`.
"""
function mhd_wave_speed(W::MHDState, family::Symbol, dir::Int, Bx, γ)
    a2, cA2, cf2, cs2 = mhd_speeds(W.ρ, W.p, norm2(W.bt), Bx, γ)
    c2 = family == :fast ? cf2 : family == :slow ? cs2 : cA2
    return W.vx + dir * sqrt(c2)
end


# Shocks

"""
    shock_downstream(Wa, τb, b, j, dir, Bx, ê)

State behind a shock with downstream specific volume `τb`, transverse field `b ê` and mass flux `j`,
and the shock speed, from the momentum and induction jump conditions.
"""
function shock_downstream(Wa::MHDState, τb, b, j, dir, Bx, ê::NTuple{2,Float64})
    τa = 1 / Wa.ρ
    ba = norm2(Wa.bt)
    pb = Wa.p - 0.5 * (b^2 - ba^2) - j^2 * (τb - τa)
    btb = (b * ê[1], b * ê[2])
    pTa = total_pressure(Wa, Bx)
    pTb = pb + 0.5 * (Bx^2 + b^2)
    vxb = Wa.vx + dir * (pTb - pTa) / j
    vtb = (Wa.vt[1] - dir * Bx * (btb[1] - Wa.bt[1]) / j, Wa.vt[2] - dir * Bx * (btb[2] - Wa.bt[2]) / j)
    return MHDState(1 / τb, pb, vxb, vtb, btb), Wa.vx + dir * j * τa
end

"""
    hugoniot_residual(Wa, τb, b, j2, γ)

Energy jump condition e_b - e_a + (p_a + p_b)(τ_b - τ_a)/2 + (τ_b - τ_a)(b - b_a)²/4 with p_b from
the normal momentum jump.
"""
@inline function hugoniot_residual(Wa::MHDState, τb, b, j2, γ)
    τa = 1 / Wa.ρ; pa = Wa.p; ba = norm2(Wa.bt)
    pb = pa - 0.5 * (b^2 - ba^2) - j2 * (τb - τa)
    return (pb * τb - pa * τa) / (γ - 1) + 0.5 * (pa + pb) * (τb - τa) + 0.25 * (τb - τa) * (b - ba)^2
end

"""
    fast_shock(Wa, w2, dir, Bx, γ, ê; w2_excess)

Fast shock with squared upstream normal velocity `w2 > c_f²` in the shock frame; `w2_excess` is
w² - c_A², which is needed to full precision near switch-on. The compression ratio X is the root of
the shock adiabatic with the trivial root X = 1 divided out, with downstream field
b = b_a X (w² - c_A²)/(w² - X c_A²) ≥ b_a and the fast Lax conditions downstream. With zero
upstream transverse field the shock is gas-dynamic if it stays super-Alfvénic downstream and a
switch-on shock (downstream normal velocity equal to the Alfvén speed) otherwise.
Returns `nothing` if no fast shock exists.
"""
function fast_shock(Wa::MHDState, w2, dir, Bx, γ, ê::NTuple{2,Float64}; w2_excess=w2 - Bx^2 / Wa.ρ)
    ρa = Wa.ρ; τa = 1 / ρa; pa = Wa.p
    ba = norm2(Wa.bt)
    cA2 = Bx^2 * τa
    a2 = γ * pa * τa
    Xmax = (γ + 1) / (γ - 1)
    j2 = ρa^2 * w2
    e = w2_excess
    if ba > 0
        b_of(X) = ba * X * e / (e - (X - 1) * cA2)
        G(X) = hugoniot_residual(Wa, τa / X, b_of(X), j2, γ) / (X - 1)
        X_up = min(Xmax, w2 / cA2) * (1 - 1e-13)
        # scan in log(X - 1) for sign changes and keep the root that satisfies the fast Lax conditions
        n = 200
        grid = [1 + (X_up - 1) * 10.0^(-12 + 12 * (i - 1) / (n - 1)) for i = 1:n]
        Gs = G.(grid)
        for i = n-1:-1:1
            (isfinite(Gs[i]) && isfinite(Gs[i+1]) && Gs[i] * Gs[i+1] <= 0) || continue
            X = find_zero(G, (grid[i], grid[i+1]), Bisection())
            b = b_of(X)
            Wb, s = shock_downstream(Wa, τa / X, b, sqrt(j2), dir, Bx, ê)
            Wb.p > 0 || continue
            _, cAb2, cfb2 = mhd_speeds(Wb.ρ, Wb.p, b, Bx, γ)
            wb2 = w2 / X^2
            (wb2 >= cAb2 * (1 - 1e-9) && wb2 <= cfb2 * (1 + 1e-9)) && return Wb, s
        end
        return nothing
    else
        # gas-dynamic shock with b = 0
        M2 = w2 / a2
        X = (γ + 1) * M2 / ((γ - 1) * M2 + 2)
        b = 0.0
        if w2 < X * cA2
            # switch-on shock: X = w²/c_A² = 1 + δ; the normal momentum and energy jumps give
            # b² = 2ρ_a δ (c_A² - a² - (γ - 1) c_A² δ/2)
            δ = e / cA2
            X = 1 + δ
            X >= Xmax && return nothing
            b2 = 2ρa * δ * (cA2 - a2 - 0.5(γ - 1) * cA2 * δ)
            b2 < 0 && return nothing
            b = sqrt(b2)
        end
        return shock_downstream(Wa, τa / X, b, sqrt(j2), dir, Bx, ê)
    end
end

"""
    slow_shock(Wa, b, dir, Bx, γ, ê)

Slow shock to the downstream transverse field magnitude `0 ≤ b < b_a`. For given b the jump
conditions give a quadratic in the downstream specific volume; the root that satisfies the slow
Lax conditions (c_s,a ≤ w_a ≤ c_A,a, w_b ≤ c_s,b) is used. Returns `nothing` if there is none.
"""
function slow_shock(Wa::MHDState, b, dir, Bx, γ, ê::NTuple{2,Float64})
    ρa = Wa.ρ; pa = Wa.p; τa = 1 / ρa
    ba = norm2(Wa.bt)
    k = 1 / (γ - 1)
    # Hugoniot × (b τ - b_a τ_a) with j² = Bx² (b - b_a)/(b τ - b_a τ_a) inserted: quadratic in τ
    function Q(τ)
        D = b * τ - ba * τa
        C = (k + 0.5) * τ - 0.5τa
        lhs = ((pa - 0.5 * (b^2 - ba^2)) * D - Bx^2 * (b - ba) * (τ - τa)) * C
        rhs = D * (pa * k * τa - 0.5pa * (τ - τa) - 0.25 * (τ - τa) * (b - ba)^2)
        return lhs - rhs
    end
    q0 = Q(0.0); q1 = Q(τa); q2 = Q(2τa)
    A2 = (q2 - 2q1 + q0) / (2τa^2)
    A1 = (q1 - q0) / τa - A2 * τa
    A0 = q0
    disc = A1^2 - 4A2 * A0
    disc < 0 && return nothing
    sq = sqrt(disc)
    qq = -0.5 * (A1 + copysign(sq, A1))
    roots = A2 != 0 ? (qq / A2, A0 / qq) : (-A0 / A1,)
    _, cAa2, _, csa2 = mhd_speeds(ρa, pa, ba, Bx, γ)
    tol = 1e-8
    for τb0 in roots
        (isfinite(τb0) && 0 < τb0 < τa) || continue
        # polish the root on the quadratic
        τb = τb0
        for _ = 1:3
            dQ = 2A2 * τb + A1
            dQ != 0 && (τb -= Q(τb) / dQ)
        end
        D = b * τb - ba * τa
        j2 = Bx^2 * (b - ba) / D
        j2 > 0 || continue
        Wb, s = shock_downstream(Wa, τb, b, sqrt(j2), dir, Bx, ê)
        Wb.p > 0 || continue
        wa2 = j2 * τa^2; wb2 = j2 * τb^2
        _, _, _, csb2 = mhd_speeds(Wb.ρ, Wb.p, b, Bx, γ)
        (wa2 >= csa2 * (1 - tol) && wa2 <= cAa2 * (1 + tol) && wb2 <= csb2 * (1 + tol)) && return Wb, s
    end
    return nothing
end

"""
    slow_shock_reach(Wa, dir, Bx, γ, ê)

Smallest downstream field magnitude reachable by a regular slow shock from `Wa` (0 if the
switch-off shock exists).
"""
function slow_shock_reach(Wa::MHDState, dir, Bx, γ, ê)
    ba = norm2(Wa.bt)
    slow_shock(Wa, 0.0, dir, Bx, γ, ê) === nothing || return 0.0
    lo = 0.0; hi = ba
    for _ = 1:60
        mid = 0.5(lo + hi)
        slow_shock(Wa, mid, dir, Bx, γ, ê) === nothing ? (lo = mid) : (hi = mid)
    end
    return hi
end


# Rarefactions

# Largest fan strength: |ln(b/b_a)| for fast fans, the arc length for slow fans. A fast fan of this
# strength has b/b_a = 4e-18 and is a complete switch-off for all purposes.
const MAX_FAN_STRENGTH = 40.0

# number of integration steps of a fan of the given strength: `nsteps`, refined so that a step is at
# most 8/nsteps long (a NaN strength gives NaN states, which the residual reports)
fan_steps(nsteps, strength) = isfinite(strength) ? nsteps * max(1, ceil(Int, abs(strength) / 8)) : nsteps

"""
    rarefaction_lnb(Wa, s_end, dir, Bx, γ, ê; nsteps)

Fast rarefaction integrated in s = ln(b/b_a) from 0 to `s_end < 0` (b_a > 0):
dρ/ds = ρ (c_f² - c_A²)/c_f², dvx = dir c_f dρ/ρ, dvt = -dir Bx b ds/(ρ c_f) along ê, isentropic
pressure. The right-hand sides stay finite at switch-off and in the gas-dynamic limit.
Returns the states along the path (`fan_steps(nsteps, s_end)` steps).
"""
function rarefaction_lnb(Wa::MHDState, s_end, dir::Int, Bx, γ, ê::NTuple{2,Float64}; nsteps::Int=1000)
    A = Wa.p / Wa.ρ^γ
    b0 = norm2(Wa.bt)
    vte0 = Wa.vt[1] * ê[1] + Wa.vt[2] * ê[2]
    vtperp = (Wa.vt[1] - vte0 * ê[1], Wa.vt[2] - vte0 * ê[2])
    function rhs(s, y)
        ρ, vx, vte = y
        b = b0 * exp(s)
        a2, cA2, cf2, cs2, df_a, df_A = mhd_speeds(ρ, A * ρ^γ, b, Bx, γ)
        c = sqrt(cf2)
        dρ = ρ * df_A / cf2
        return (dρ, dir * c * dρ / ρ, -dir * Bx * b / (ρ * c))
    end
    nfan = fan_steps(nsteps, s_end)
    path = Vector{MHDState}(undef, nfan + 1)
    path[1] = Wa
    h = s_end / nfan
    y = (Wa.ρ, Wa.vx, vte0); s = 0.0
    for k = 1:nfan
        y = rk4_step(rhs, s, y, h)
        s += h
        b = b0 * exp(s)
        path[k+1] = MHDState(y[1], A * y[1]^γ, y[2], (vtperp[1] + y[3] * ê[1], vtperp[2] + y[3] * ê[2]), (b * ê[1], b * ê[2]))
    end
    return path
end

"""
    rarefaction_acoustic(Wa, X, dir, γ; nsteps)

Fast rarefaction with zero transverse field (a gas-dynamic rarefaction) to density `X ρ_a`, with
characteristic speed vx + dir a. Along the fan vx - dir 2a/(γ - 1) is constant; the last state has
density exactly `X ρ_a`.
"""
function rarefaction_acoustic(Wa::MHDState, X, dir::Int, γ; nsteps::Int=1000)
    A = Wa.p / Wa.ρ^γ
    aa = sqrt(γ * Wa.p / Wa.ρ)
    path = Vector{MHDState}(undef, nsteps + 1)
    path[1] = Wa
    for k = 1:nsteps
        ρ = k == nsteps ? X * Wa.ρ : Wa.ρ * (1 + (X - 1) * k / nsteps)
        p = A * ρ^γ
        path[k+1] = MHDState(ρ, p, Wa.vx + dir * 2 * (sqrt(γ * p / ρ) - aa) / (γ - 1), Wa.vt, Wa.bt)
    end
    return path
end

"""
    slow_fan(Wa, ℓ_end, dir, Bx, γ, ê; nsteps)

Slow rarefaction integrated in the arc length ℓ of its path in the plane (ln ρ, b/√p_a), from 0 to
`ℓ_end > 0`. The tangent (d ln ρ, d(b/√p_a)) ∝ (-(c_f² - a²) √p_a, a² b) is regular where the slow
wave is gas-dynamic (zero field, a < c_A: pure density change) and at switch-on points (zero field,
a > c_A: pure field change). dvx = dir c_s d ln ρ, dvt = -dir Bx db/(ρ c_s) along ê.
Returns the states along the path (`fan_steps(nsteps, ℓ_end)` steps).
"""
function slow_fan(Wa::MHDState, ℓ_end, dir::Int, Bx, γ, ê::NTuple{2,Float64}; nsteps::Int=1000)
    A = Wa.p / Wa.ρ^γ
    bref = sqrt(Wa.p)
    vte0 = Wa.vt[1] * ê[1] + Wa.vt[2] * ê[2]
    vtperp = (Wa.vt[1] - vte0 * ê[1], Wa.vt[2] - vte0 * ê[2])
    function rhs(ℓ, y)
        lnρ, bh, vx, vte = y
        ρ = exp(lnρ); b = bref * max(bh, 0.0)
        a2, cA2, cf2, cs2, df_a, df_A = mhd_speeds(ρ, A * ρ^γ, b, Bx, γ)
        T1 = -df_a * bref; T2 = a2 * b
        n = sqrt(T1^2 + T2^2)
        if b == 0
            # zero field: gas-dynamic slow wave for a ≤ c_A (also at the triple umbilic a = c_A),
            # switch-on for a > c_A
            a2 <= cA2 * (1 + 1e-10) ? (T1 = -1.0; T2 = 0.0) : (T1 = 0.0; T2 = 1.0)
        else
            T1 /= n; T2 /= n
        end
        c = sqrt(cs2)
        return (T1, T2, dir * c * T1, -dir * Bx * bref * T2 / (ρ * c))
    end
    nfan = fan_steps(nsteps, ℓ_end)
    path = Vector{MHDState}(undef, nfan + 1)
    path[1] = Wa
    h = ℓ_end / nfan
    y = (log(Wa.ρ), norm2(Wa.bt) / bref, Wa.vx, vte0); ℓ = 0.0
    for k = 1:nfan
        y = rk4_step(rhs, ℓ, y, h)
        ℓ += h
        ρ = exp(y[1]); b = bref * max(y[2], 0.0)
        path[k+1] = MHDState(ρ, A * ρ^γ, y[3], (vtperp[1] + y[4] * ê[1], vtperp[2] + y[4] * ê[2]), (b * ê[1], b * ê[2]))
    end
    return path
end

"""Classical Runge-Kutta step for a tuple-valued right-hand side `rhs(s, y)`."""
@inline function rk4_step(rhs, s, y, h)
    k1 = rhs(s, y)
    k2 = rhs(s + h / 2, y .+ h / 2 .* k1)
    k3 = rhs(s + h / 2, y .+ h / 2 .* k2)
    k4 = rhs(s + h, y .+ h .* k3)
    return y .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end


# Waves of one side

"""
    fast_shock_excess(Wa, θ, Bx, γ)

w² - c_A² for the upstream normal velocity w of a fast shock of strength θ > 0:
√(w² - c_A²) = √(c_f² - c_A²) + c_f (ε θ + θ²) with ε = √(c_f² - c_A²)/c_f + 0.01 (after
Torrilhon 2003). The parameter grows linearly with the downstream field near switch-on; the linear
term resolves weak shocks on the scale √(c_f² - c_A²) and the quadratic term reaches strong shocks
at θ of order unity.
"""
@inline function fast_shock_excess(Wa::MHDState, θ, Bx, γ)
    _, cA2, cf2, _, _, df_A = mhd_speeds(Wa.ρ, Wa.p, norm2(Wa.bt), Bx, γ)
    cf = sqrt(cf2)
    ε = sqrt(df_A) / cf + 0.01
    return (sqrt(df_A) + cf * (ε * θ + θ^2))^2
end

"""
    fast_shock_speed2(Wa, θ, Bx, γ)

Squared upstream normal velocity of a fast shock of strength θ > 0 (see `fast_shock_excess`).
"""
@inline fast_shock_speed2(Wa::MHDState, θ, Bx, γ) = Bx^2 / Wa.ρ + fast_shock_excess(Wa, θ, Bx, γ)

"""
    fast_wave(Wa, θ, dir, Bx, γ, ê; nsteps)

Fast wave of strength θ: a shock with upstream normal velocity from `fast_shock_speed2(θ)` for
θ > 0, a rarefaction to b = b_a e^θ (or, for b_a = 0, a gas-dynamic rarefaction to ρ = ρ_a e^θ)
for θ < 0, with θ ≥ -MAX_FAN_STRENGTH. With zero field and a < c_A the fast wave is Alfvénic and
cannot expand the gas; θ < 0 then gives no wave and the expansion is carried by the slow wave.
Returns the downstream state and `(kind, speed or path)`.
"""
function fast_wave(Wa::MHDState, θ, dir, Bx, γ, ê; nsteps=1000)
    abs(θ) < 1e-13 && return Wa, (:none, mhd_wave_speed(Wa, :fast, dir, Bx, γ))
    if θ > 0
        e = fast_shock_excess(Wa, θ, Bx, γ)
        r = fast_shock(Wa, Bx^2 / Wa.ρ + e, dir, Bx, γ, ê; w2_excess=e)
        r === nothing && return Wa, (:invalid, NaN)
        return r[1], (:shock, r[2])
    elseif norm2(Wa.bt) > 0
        path = rarefaction_lnb(Wa, max(θ, -MAX_FAN_STRENGTH), dir, Bx, γ, ê; nsteps=nsteps)
        return path[end], (:rarefaction, path)
    elseif γ * Wa.p < Bx^2
        return Wa, (:none, mhd_wave_speed(Wa, :fast, dir, Bx, γ))
    else
        # the gas-dynamic fan is fast only while a ≥ c_A; it ends where they meet (triple umbilic,
        # γ A ρ^γ = Bx²), and further expansion is carried by the gas-dynamic slow fan
        ρ_u = (Bx^2 * Wa.ρ^γ / (γ * Wa.p))^(1 / γ)
        X = max(exp(θ), ρ_u / Wa.ρ)
        X >= 1 && return Wa, (:none, mhd_wave_speed(Wa, :fast, dir, Bx, γ))
        path = rarefaction_acoustic(Wa, X, dir, γ; nsteps=nsteps)
        return path[end], (:rarefaction, path)
    end
end

"""
    slow_wave(Wa, σ, dir, Bx, γ, ê; nsteps)

Slow wave of strength σ: a shock to the transverse field b = b_a (1 - tanh σ) for σ > 0
(Takahashi & Yamada 2014), a rarefaction with arc length min(-σ, MAX_FAN_STRENGTH) (see
`slow_fan`) for σ < 0. A shock below the smallest field a regular slow shock can reach returns
that limiting shock as `:shock_limit`, which keeps the contact residual continuous; converged
solutions are checked for it.
From zero field the slow shock is gas-dynamic (upstream Mach number 1 + σ, b = 0) if a < c_A; it is
slow only while upstream sub-Alfvénic, beyond which the limiting shock is returned. For a > c_A
no slow shock exists from zero field.
"""
function slow_wave(Wa::MHDState, σ, dir, Bx, γ, ê; nsteps=1000)
    b0 = norm2(Wa.bt)
    abs(σ) < 1e-13 && return Wa, (:none, mhd_wave_speed(Wa, :slow, dir, Bx, γ))
    if σ > 0 && b0 == 0
        a2 = γ * Wa.p / Wa.ρ; cA2 = Bx^2 / Wa.ρ
        a2 >= cA2 && return Wa, (:none, mhd_wave_speed(Wa, :slow, dir, Bx, γ))
        w2 = a2 * (1 + σ)^2
        kind = w2 > cA2 ? :shock_limit : :shock
        w2 = min(w2, cA2)
        M2 = w2 / a2
        X = (γ + 1) * M2 / ((γ - 1) * M2 + 2)
        Wb, s = shock_downstream(Wa, 1 / (X * Wa.ρ), 0.0, Wa.ρ * sqrt(w2), dir, Bx, ê)
        return Wb, (kind, s)
    elseif σ > 0
        b = b0 * (1 - tanh(σ))
        r = slow_shock(Wa, b, dir, Bx, γ, ê)
        r === nothing || return r[1], (:shock, r[2])
        reach = slow_shock_reach(Wa, dir, Bx, γ, ê)
        if b < reach
            r = slow_shock(Wa, reach, dir, Bx, γ, ê)
            r === nothing || return r[1], (:shock_limit, r[2])
        end
        return Wa, (:invalid, NaN)
    else
        path = slow_fan(Wa, min(-σ, MAX_FAN_STRENGTH), dir, Bx, γ, ê; nsteps=nsteps)
        return path[end], (:rarefaction, path)
    end
end

"""
    rotational_state(Wa, ψ, dir, Bx)

State behind a rotational discontinuity that turns the transverse field of `Wa` to the angle `ψ`
at constant magnitude; vt jumps by -dir sign(Bx) Δbt / √ρ.
"""
function rotational_state(Wa::MHDState, ψ, dir::Int, Bx)
    b = norm2(Wa.bt)
    e = unit_angle(ψ)
    btb = (b * e[1], b * e[2])
    f = -dir * sign(Bx) / sqrt(Wa.ρ)
    return MHDState(Wa.ρ, Wa.p, Wa.vx, (Wa.vt[1] + f * (btb[1] - Wa.bt[1]), Wa.vt[2] + f * (btb[2] - Wa.bt[2])), btb)
end

"""
    wave_chain(W, θ, σ, ψ, dir, Bx, γ; nsteps)

States behind the fast wave (strength θ), the rotational discontinuity (to angle ψ) and the slow
wave (strength σ) of one side, and the waves. A fast wave from zero transverse field takes the
direction e(ψ).
"""
function wave_chain(W::MHDState, θ, σ, ψ, dir, Bx, γ; nsteps=1000)
    eψ = unit_angle(ψ)
    ê = norm2(W.bt) > 0 ? W.bt ./ norm2(W.bt) : eψ
    W1, fw = fast_wave(W, θ, dir, Bx, γ, ê; nsteps=nsteps)
    W2 = rotational_state(W1, ψ, dir, Bx)
    W3, sw = slow_wave(W2, σ, dir, Bx, γ, eψ; nsteps=nsteps)
    # a rotation by (numerically) zero angle, or of a zero field, is no wave
    turned = norm2(W2.bt .- W1.bt) > 1e-12 * max(norm2(W1.bt), abs(Bx))
    rw = (turned ? :rotational : :none, mhd_wave_speed(W1, :alfven, dir, Bx, γ))
    return (W1, W2, W3), (fw, rw, sw)
end


# Outer solve

"""
    contact_residual(z, WL, WR, Bx, γ; nsteps)

Jumps of p, vx, vt and of the transverse field magnitude across the contact for the unknowns
z = (θ_L, σ_L, σ_R, θ_R, ψ*) (Torrilhon 2003). Both slow waves end with the field along e(ψ*), so
equal magnitudes make the transverse field continuous.
"""
function contact_residual(z, WL::MHDState, WR::MHDState, Bx, γ; nsteps=1000)
    θL, σL, σR, θR, ψ = z
    (_, _, L3), (fL, _, sL) = wave_chain(WL, θL, σL, ψ, -1, Bx, γ; nsteps=nsteps)
    (_, _, R3), (fR, _, sR) = wave_chain(WR, θR, σR, ψ, +1, Bx, γ; nsteps=nsteps)
    any(w[1] == :invalid for w in (fL, sL, fR, sR)) && return fill(1e3, 5)
    scale_p = max(WL.p, WR.p)
    scale_v = sqrt(max(WL.p / WL.ρ, WR.p / WR.ρ))
    scale_b = sqrt(scale_p)
    return [(L3.p - R3.p) / scale_p, (L3.vx - R3.vx) / scale_v, (L3.vt[1] - R3.vt[1]) / scale_v,
            (L3.vt[2] - R3.vt[2]) / scale_v, (norm2(L3.bt) - norm2(R3.bt)) / scale_b]
end

"""
    strength_guess(pT, pT_target)

Wave strength s ∈ [-8, 8] at which the total pressure `pT(s)` (increasing in s, NaN where the wave
does not exist) reaches `pT_target`, and whether it is reached. If it is out of reach, the strength
that covers 99% of the reachable change; this keeps the guess out of ranges in which the wave no
longer changes the state (a gas-dynamic fast fan beyond the triple umbilic, a fast fan near
switch-off).
"""
function strength_guess(pT, pT_target)
    function bisect(target)
        lo = -8.0; hi = 8.0
        for _ = 1:40
            mid = 0.5(lo + hi)
            v = pT(mid)
            (isnan(v) || v > target) ? (hi = mid) : (lo = mid)
        end
        return 0.5(lo + hi)
    end
    pT0 = pT(0.0)
    s = bisect(pT_target)
    ps = pT(s)
    isfinite(ps) || return 0.99s, false
    abs(ps - pT_target) <= 1e-6 * abs(pT_target - pT0) && return s, true
    return bisect(pT0 + 0.99 * (ps - pT0)), false
end

"""
    mhd_initial_guesses(WL, WR, Bx, γ)

Starting points (θ_L, σ_L, σ_R, θ_R, ψ*), in the order in which they are tried. The target is the
total pressure at the contact from the linearised problem. On each side the fast wave alone brings
the total pressure to the target, or as close as it can; the slow wave behind it then covers the
rest, or the slow wave alone carries the change. Each combination is paired with ψ* along the
bisector of the outer field directions, the bisector turned by π, the outer directions and their
reversals. Scaled fast strengths, weak slow waves and quasi-random points (R_d sequence,
Roberts 2018) follow as fallbacks. With `primary_only`, only the starts with the fast waves alone
are returned; the others take longer to set up and are needed only if those fail.
"""
function mhd_initial_guesses(WL::MHDState, WR::MHDState, Bx, γ; primary_only::Bool=false, nfallback::Int=60)
    cfL = sqrt(mhd_speeds(WL.ρ, WL.p, norm2(WL.bt), Bx, γ)[3]); cfR = sqrt(mhd_speeds(WR.ρ, WR.p, norm2(WR.bt), Bx, γ)[3])
    pTL = total_pressure(WL, Bx); pTR = total_pressure(WR, Bx)
    pTs = (pTL * WR.ρ * cfR + pTR * WL.ρ * cfL - WL.ρ * cfL * WR.ρ * cfR * (WR.vx - WL.vx)) / (WL.ρ * cfL + WR.ρ * cfR)
    bL = norm2(WL.bt); bR = norm2(WR.bt)
    ψL = bL > 0 ? atan(WL.bt[2], WL.bt[1]) : (bR > 0 ? atan(WR.bt[2], WR.bt[1]) : 0.0)
    ψR = bR > 0 ? atan(WR.bt[2], WR.bt[1]) : ψL
    direction(W) = norm2(W.bt) > 0 ? W.bt ./ norm2(W.bt) : unit_angle(ψL)
    function θ_of(W, dir)
        pT(θ) = (r = fast_wave(W, θ, dir, Bx, γ, direction(W); nsteps=200); r[2][1] == :invalid ? NaN : total_pressure(r[1], Bx))
        θ, reached = strength_guess(pT, pTs)
        # a wave that covers less than a tenth of the required pressure change over its whole range
        # (e.g. a nearly Alfvénic fast wave) starts weak
        pT0 = total_pressure(W, Bx)
        (!reached && abs(pT(θ) - pT0) < 0.1 * abs(pTs - pT0)) && return 0.0
        return θ
    end
    function σ_of(W, θ, dir)
        W1 = fast_wave(W, θ, dir, Bx, γ, direction(W); nsteps=100)[1]
        pT(σ) = (r = slow_wave(W1, σ, dir, Bx, γ, direction(W1); nsteps=100); r[2][1] == :invalid ? NaN : total_pressure(r[1], Bx))
        return strength_guess(pT, pTs)[1]
    end
    θL0 = θ_of(WL, -1); θR0 = θ_of(WR, +1)
    ψmid = ψL + 0.5 * rem2pi(ψR - ψL, RoundNearest)
    ψs = (ψmid, ψmid + π, ψL, ψR, ψL + π, ψR + π)
    starts = Vector{Vector{Float64}}()
    add!(z) = any(s -> maximum(abs.(s .- z)) < 1e-10, starts) || push!(starts, z)
    for ψ in ψs
        add!([θL0, 0.0, 0.0, θR0, ψ])
    end
    primary_only && return starts
    σL1 = σ_of(WL, θL0, -1); σR1 = σ_of(WR, θR0, +1)
    σL2 = σ_of(WL, 0.0, -1); σR2 = σ_of(WR, 0.0, +1)
    for (θL, σL, σR, θR) in ((θL0, σL1, σR1, θR0), (0.0, σL2, σR1, θR0), (θL0, σL1, σR2, 0.0), (0.0, σL2, σR2, 0.0)), ψ in ψs
        add!([θL, σL, σR, θR, ψ])
    end
    for (f, σ0) in ((0.5, 0.0), (1.5, 0.0), (1.0, 0.2), (1.0, -0.2)), ψ in ψs
        add!([f * θL0, σ0, σ0, f * θR0, ψ])
    end
    # R_d sequence: g is the root of x^6 = x + 1
    g = 1.0
    for _ = 1:40; g = (1 + g)^(1 / 6); end
    for k = 1:nfallback
        u = [mod(0.5 + k / g^j, 1.0) for j = 1:5]
        add!([4u[1] - 2, 3u[2] - 1.5, 3u[3] - 1.5, 4u[4] - 2, 2π * u[5]])
    end
    return starts
end

"""
    mhd_solution_issues(sol, Bx, γ; tol)

Reasons why a root of the contact conditions is not a regular solution: residual, wave ordering,
non-monotonic characteristic speed in a fan, a slow shock beyond its reach, and a gas-dynamic fast
fan in the Alfvén regime. An empty list means the solution is valid.
"""
function mhd_solution_issues(sol, Bx, γ; tol=1e-7)
    issues = String[]
    maximum(abs.(sol.residual)) > tol && push!(issues, "contact residual $(maximum(abs.(sol.residual)))")
    families = (:fast, :alfven, :slow)
    for (side, waves, dir) in (("left", sol.wavesL, -1), ("right", sol.wavesR, +1)), (k, w) in enumerate(waves)
        w[1] == :invalid && push!(issues, "$side $(families[k]) wave does not exist")
        w[1] == :shock_limit && push!(issues, "$side slow shock below the smallest reachable field")
        w[1] == :rarefaction || continue
        path = w[2]
        λ = [mhd_wave_speed(W, families[k], dir, Bx, γ) for W in path]
        all(diff(λ) .* sign(λ[end] - λ[1]) .>= -1e-12 * maximum(abs.(λ))) || push!(issues, "$side $(families[k]) fan not monotonic")
        if k == 1 && norm2(path[1].bt) == 0
            # a clamped fan ends at a = c_A up to round-off
            any(Bx^2 > γ * W.p * (1 + 1e-10) for W in path) && push!(issues, "$side gas-dynamic fast fan enters the Alfvén regime")
        end
    end
    sp = mhd_wave_edges(sol, Bx, γ)
    all(diff(sp) .>= -1e-9 * maximum(abs.(sp))) || push!(issues, "waves not ordered: $(round.(sp, digits=5))")
    return issues
end

"""
    mhd_wave_edges(sol, Bx, γ)

Positions in x/t of all waves from left to right, with both edges of rarefaction fans.
"""
function mhd_wave_edges(sol, Bx, γ)
    families = (:fast, :alfven, :slow)
    sp = Float64[]
    for k = 1:3
        w = sol.wavesL[k]
        w[1] == :rarefaction ? append!(sp, (mhd_wave_speed(w[2][1], families[k], -1, Bx, γ), mhd_wave_speed(w[2][end], families[k], -1, Bx, γ))) : push!(sp, w[2])
    end
    push!(sp, sol.statesL[3].vx)
    for k = 3:-1:1
        w = sol.wavesR[k]
        w[1] == :rarefaction ? append!(sp, (mhd_wave_speed(w[2][end], families[k], 1, Bx, γ), mhd_wave_speed(w[2][1], families[k], 1, Bx, γ))) : push!(sp, w[2])
    end
    return sp
end

"""
    polish_root(f, z, ftol; iterations)

Levenberg-Marquardt iterations on f(z) = 0 with a forward-difference Jacobian, until the largest
component of f is below `ftol` or no step reduces |f|. The damping keeps the steps bounded where the
Jacobian is singular: where a wave strength no longer changes the state, or where ψ* is
undetermined because the transverse field vanishes at the contact.
"""
function polish_root(f, z, ftol; iterations::Int=50)
    z = copy(z)
    F = f(z)
    n = length(z)
    λ = 1e-8
    for _ = 1:iterations
        maximum(abs, F) <= ftol && break
        J = zeros(length(F), n)
        for k = 1:n
            zk = copy(z)
            zk[k] += 1e-7 * max(1.0, abs(z[k]))
            J[:, k] = (f(zk) .- F) ./ (zk[k] - z[k])
        end
        JtJ = J' * J
        g = J' * F
        scale = maximum(JtJ[k, k] for k = 1:n) + floatmin(Float64)
        improved = false
        while λ < 1e8
            A = copy(JtJ)
            for k = 1:n
                A[k, k] += λ * scale
            end
            zn = z .- A \ g
            Fn = f(zn)
            if sum(abs2, Fn) < sum(abs2, F)
                z, F = zn, Fn
                λ = max(λ / 10, 1e-14)
                improved = true
                break
            end
            λ *= 10
        end
        improved || break
    end
    return z
end

"""
    mhd_root(z0, WL, WR, Bx, γ, nsteps, ftol; resolution_tol)

Root of the contact conditions from the starting point `z0` (trust-region Newton method, followed
by `polish_root` if the residual lies between `ftol` and 1e-2), the waves and states of both
sides, and the issues of `mhd_solution_issues`. The rarefactions count as resolved if twice the
steps change the states at the contact by at most `resolution_tol` (`state_distance`).
Returns `nothing` if the iteration fails.
"""
function mhd_root(z0, WL::MHDState, WR::MHDState, Bx, γ, nsteps, ftol; resolution_tol=1e-6)
    f(z) = contact_residual(z, WL, WR, Bx, γ; nsteps=nsteps)
    z = try
        nlsolve((F, z) -> (F .= f(z)), z0; method=:trust_region, ftol=ftol, iterations=200).zero
    catch
        return nothing
    end
    # polish near-roots only; far from a root the damped steps do not help
    if ftol < maximum(abs, f(z)) < 1e-2
        z = try polish_root(f, z, ftol) catch; z end
    end
    statesL, wavesL = wave_chain(WL, z[1], z[2], z[5], -1, Bx, γ; nsteps=nsteps)
    statesR, wavesR = wave_chain(WR, z[4], z[3], z[5], +1, Bx, γ; nsteps=nsteps)
    sol = (; z, residual=f(z), statesL, wavesL, statesR, wavesR)
    issues = mhd_solution_issues(sol, Bx, γ)
    if isempty(issues)
        (_, _, L3), _ = wave_chain(WL, z[1], z[2], z[5], -1, Bx, γ; nsteps=2nsteps)
        (_, _, R3), _ = wave_chain(WR, z[4], z[3], z[5], +1, Bx, γ; nsteps=2nsteps)
        d = max(state_distance(statesL[3], L3), state_distance(statesR[3], R3))
        d > resolution_tol && push!(issues, "rarefactions not resolved: states at the contact change by $d with twice the steps")
    end
    return sol, issues
end

"""
    solve_mhd_riemann(WL, WR, Bx, γ; z0, nsteps, ftol)

Regular solution of the MHD Riemann problem. The contact conditions are solved from the starting
points of `mhd_initial_guesses` (or from `z0` only), with rarefactions integrated in at most 200
steps, until a root passes `mhd_solution_issues` and a loose resolution check (1e-3); that root is
then solved again with `nsteps` steps and checked with a resolution tolerance of 1e-6. If no root
passes, an error lists the issues of the best root.
"""
function solve_mhd_riemann(WL::MHDState, WR::MHDState, Bx, γ; z0=nothing, nsteps=1000, ftol=1e-12)
    primary = z0 === nothing ? mhd_initial_guesses(WL, WR, Bx, γ; primary_only=true) : [z0]
    Bx == 0 && return solve_mhd_riemann_bx0(WL, WR, γ, primary[1][[1, 4]]; nsteps=nsteps, ftol=ftol)
    nsearch = min(nsteps, 200)
    best = nothing
    for stage = 1:2
        # the further starting points are set up only if the primary ones fail
        starts = stage == 1 ? primary :
                 z0 === nothing ? mhd_initial_guesses(WL, WR, Bx, γ)[length(primary)+1:end] : Vector{Float64}[]
        for z_start in starts
            # under-resolved fans can produce spurious roots, which differ by O(0.1) under refinement
            r = mhd_root(z_start, WL, WR, Bx, γ, nsearch, ftol; resolution_tol=nsearch < nsteps ? 1e-3 : 1e-6)
            r === nothing && continue
            if isempty(r[2]) && nsearch < nsteps
                r = mhd_root(r[1].z, WL, WR, Bx, γ, nsteps, ftol)
                r === nothing && continue
            end
            sol, issues = r
            isempty(issues) && return without_weak_shocks(sol, WL, WR, Bx, γ)
            if best === nothing || maximum(abs.(sol.residual)) < maximum(abs.(best[1].residual))
                best = (sol, issues)
            end
        end
    end
    best === nothing && error("No regular MHD Riemann solution found: the contact conditions could not be evaluated.")
    error("No regular MHD Riemann solution found. Best root: " * join(best[2], "; "))
end

"""
    state_distance(Wa, Wb)

Largest difference between two states relative to the density, pressure, isothermal sound speed
and √p of `Wa`.
"""
function state_distance(Wa::MHDState, Wb::MHDState)
    c = sqrt(Wa.p / Wa.ρ)
    return max(abs(Wb.ρ - Wa.ρ) / Wa.ρ, abs(Wb.p - Wa.p) / Wa.p, abs(Wb.vx - Wa.vx) / c,
               norm2(Wb.vt .- Wa.vt) / c, norm2(Wb.bt .- Wa.bt) / sqrt(Wa.p))
end

"""
    without_weak_shocks(sol, WL, WR, Bx, γ; tol)

Report fast and slow shocks whose jumps are all below `tol` (`state_distance` from the upstream
state) as `:none`. Such shocks appear when the root lands next to, instead of on, a zero wave
strength.
"""
function without_weak_shocks(sol, WL::MHDState, WR::MHDState, Bx, γ; tol=1e-6)
    function relabel(W, states, waves, dir)
        up = (W, states[1], states[2])
        return ntuple(k -> (k != 2 && waves[k][1] == :shock && state_distance(up[k], states[k]) < tol) ?
                           (:none, mhd_wave_speed(up[k], (:fast, :alfven, :slow)[k], dir, Bx, γ)) : waves[k], 3)
    end
    return (; sol.z, sol.residual, sol.statesL, wavesL=relabel(WL, sol.statesL, sol.wavesL, -1),
            sol.statesR, wavesR=relabel(WR, sol.statesR, sol.wavesR, +1))
end

"""
    solve_mhd_riemann_bx0(WL, WR, γ, θ0; nsteps, ftol)

Riemann problem with Bx = 0: a fast wave on each side and a tangential discontinuity at which only
the total pressure and vx are continuous. The rotational and slow waves coincide with the contact
and are returned as empty waves.
"""
function solve_mhd_riemann_bx0(WL::MHDState, WR::MHDState, γ, θ0; nsteps=1000, ftol=1e-12)
    dirn(W) = norm2(W.bt) > 0 ? W.bt ./ norm2(W.bt) : (1.0, 0.0)
    function resid(z)
        L1, fL = fast_wave(WL, z[1], -1, 0.0, γ, dirn(WL); nsteps=nsteps)
        R1, fR = fast_wave(WR, z[2], +1, 0.0, γ, dirn(WR); nsteps=nsteps)
        (fL[1] == :invalid || fR[1] == :invalid) && return [1e3, 1e3]
        sp = max(WL.p, WR.p); sv = sqrt(max(WL.p / WL.ρ, WR.p / WR.ρ))
        return [(total_pressure(L1, 0.0) - total_pressure(R1, 0.0)) / sp, (L1.vx - R1.vx) / sv]
    end
    res = nlsolve((F, z) -> (F .= resid(z)), collect(θ0); method=:trust_region, ftol=ftol, iterations=200)
    z = res.zero
    L1, fL = fast_wave(WL, z[1], -1, 0.0, γ, dirn(WL); nsteps=nsteps)
    R1, fR = fast_wave(WR, z[2], +1, 0.0, γ, dirn(WR); nsteps=nsteps)
    sol = (; z, residual=resid(z), statesL=(L1, L1, L1), wavesL=(fL, (:none, L1.vx), (:none, L1.vx)),
           statesR=(R1, R1, R1), wavesR=(fR, (:none, R1.vx), (:none, R1.vx)))
    issues = mhd_solution_issues(sol, 0.0, γ)
    isempty(issues) || error("No regular MHD Riemann solution found: " * join(issues, "; "))
    return sol
end


# Sampling

"""
    sample_mhd(sol, WL, WR, Bx, γ, ξ)

State of the solution at ξ = (x - x_contact)/t. In fans the state is interpolated linearly along the
path in the characteristic speed.
"""
function sample_mhd(sol, WL::MHDState, WR::MHDState, Bx, γ, ξ)
    families = (:fast, :alfven, :slow)
    L = (WL, sol.statesL...); R = (WR, sol.statesR...)
    for k = 1:3
        w = sol.wavesL[k]
        if w[1] == :rarefaction
            ξ < mhd_wave_speed(w[2][1], families[k], -1, Bx, γ) && return L[k]
            ξ <= mhd_wave_speed(w[2][end], families[k], -1, Bx, γ) && return interp_fan(w[2], families[k], -1, Bx, γ, ξ)
        else
            ξ < w[2] && return L[k]
        end
    end
    ξ < L[4].vx && return L[4]
    for k = 3:-1:1
        w = sol.wavesR[k]
        if w[1] == :rarefaction
            ξ < mhd_wave_speed(w[2][end], families[k], +1, Bx, γ) && return R[k+1]
            ξ <= mhd_wave_speed(w[2][1], families[k], +1, Bx, γ) && return interp_fan(w[2], families[k], +1, Bx, γ, ξ)
        else
            ξ < w[2] && return R[k+1]
        end
    end
    return WR
end

function interp_fan(path, family, dir, Bx, γ, ξ)
    λ = [mhd_wave_speed(W, family, dir, Bx, γ) for W in path]
    if λ[end] < λ[1]; λ = reverse(λ); path = reverse(path); end
    i = clamp(searchsortedlast(λ, ξ), 1, length(λ) - 1)
    w = (ξ - λ[i]) / (λ[i+1] - λ[i])
    A, B = path[i], path[i+1]
    mix(a, b) = a + w * (b - a)
    return MHDState(mix(A.ρ, B.ρ), mix(A.p, B.p), mix(A.vx, B.vx), (mix(A.vt[1], B.vt[1]), mix(A.vt[2], B.vt[2])),
                    (mix(A.bt[1], B.bt[1]), mix(A.bt[2], B.bt[2])))
end


# Public interface

"""
    MHDRiemannParameters

Parameters of an MHD shock tube. Construct with the keyword constructor
`MHDRiemannParameters(; kwargs...)` or via [`RiemannParameters`](@ref).
"""
struct MHDRiemannParameters
    rhol::Float64                   # density left
    rhor::Float64                   # density right
    Pl::Float64                     # thermal pressure left
    Pr::Float64                     # thermal pressure right
    Ul::Float64                     # specific thermal energy left
    Ur::Float64                     # specific thermal energy right
    vl::NTuple{3,Float64}           # velocity left
    vr::NTuple{3,Float64}           # velocity right
    Bl::NTuple{3,Float64}           # magnetic field left, in the units of the input
    Br::NTuple{3,Float64}           # magnetic field right, in the units of the input
    t::Float64                      # time of the solution
    x_contact::Float64              # initial position of the discontinuity
    γ_th::Float64                   # adiabatic index of the gas
    B_unit::Float64                 # input field per field with magnetic pressure B²/2 (1 or √(4π))
end

"""
    MHDRiemannParameters(; rhol=1.0, rhor=0.125, Pl=0.0, Pr=0.0, Ul=0.0, Ur=0.0,
                           vl=zeros(3), vr=zeros(3), Bl=zeros(3), Br=zeros(3),
                           t, x_contact=70.0, γ_th=5/3, gaussian_units=false)

Set up an MHD shock tube along x. Each thermal state is given by its pressure `P` or specific energy
`U`. The normal field `Bl[1] = Br[1]` is constant. Fields are in units with magnetic pressure B²/2
(as in Ryu & Jones 1995 and Athena), or B²/(8π) with `gaussian_units = true`.
"""
function MHDRiemannParameters(; rhol::Float64=1.0, rhor::Float64=0.125,
                                Pl::Float64=0.0, Pr::Float64=0.0,
                                Ul::Float64=0.0, Ur::Float64=0.0,
                                vl::AbstractVector{<:Real}=zeros(3), vr::AbstractVector{<:Real}=zeros(3),
                                Bl::AbstractVector{<:Real}=zeros(3), Br::AbstractVector{<:Real}=zeros(3),
                                t::Float64, x_contact::Float64=70.0,
                                γ_th::Float64=5.0 / 3.0, gaussian_units::Bool=false)
    Pl, Ul = pressure_and_energy(Pl, Ul, rhol, γ_th, "Pl", "Ul")
    Pr, Ur = pressure_and_energy(Pr, Ur, rhor, γ_th, "Pr", "Ur")
    (length(vl) == 3 && length(vr) == 3 && length(Bl) == 3 && length(Br) == 3) ||
        error("vl, vr, Bl and Br must have three components.")
    Bl[1] == Br[1] || error("The normal field must be the same on both sides: Bl[1] = $(Bl[1]), Br[1] = $(Br[1]).")
    return MHDRiemannParameters(rhol, rhor, Pl, Pr, Ul, Ur, Tuple(Float64.(vl)), Tuple(Float64.(vr)),
                                Tuple(Float64.(Bl)), Tuple(Float64.(Br)), t, x_contact, γ_th,
                                gaussian_units ? sqrt(4π) : 1.0)
end

"""
    MHDRiemannSolution

Solution of an MHD shock tube at the positions `x`. `waves` lists the seven waves from left to right
(`family` ∈ `:fast`, `:alfven`, `:slow`, `:contact`; `kind` ∈ `:shock`, `:rarefaction`, `:rotational`,
`:contact`, `:none`; `speed_left`, `speed_right` are the positions in x/t of the wave or the edges of
the fan). `states` lists the eight constant states between them, outer states included.
"""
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

"""
    solveMHDShock(x::Vector{Float64}; par::MHDRiemannParameters)

Exact regular solution of the MHD shock tube at the positions `x`.
"""
function solveMHDShock(x::Vector{Float64}; par::MHDRiemannParameters)
    u = par.B_unit
    WL = MHDState(par.rhol, par.Pl, par.vl[1], (par.vl[2], par.vl[3]), (par.Bl[2] / u, par.Bl[3] / u))
    WR = MHDState(par.rhor, par.Pr, par.vr[1], (par.vr[2], par.vr[3]), (par.Br[2] / u, par.Br[3] / u))
    Bx = par.Bl[1] / u
    γ = par.γ_th
    sol = solve_mhd_riemann(WL, WR, Bx, γ)

    N = length(x)
    rho = zeros(N); P = zeros(N); vx = zeros(N); vy = zeros(N); vz = zeros(N); By = zeros(N); Bz = zeros(N)
    for i = 1:N
        W = sample_mhd(sol, WL, WR, Bx, γ, (x[i] - par.x_contact) / par.t)
        rho[i] = W.ρ; P[i] = W.p; vx[i] = W.vx; vy[i] = W.vt[1]; vz[i] = W.vt[2]; By[i] = W.bt[1] * u; Bz[i] = W.bt[2] * u
    end
    P_tot = @. P + 0.5 * ((Bx * u)^2 + By^2 + Bz^2) / u^2
    U = @. P / ((γ - 1) * rho)

    families = (:fast, :alfven, :slow)
    waves = NamedTuple{(:family, :kind, :speed_left, :speed_right),Tuple{Symbol,Symbol,Float64,Float64}}[]
    edge(w, k, dir) = w[1] == :rarefaction ? extrema((mhd_wave_speed(w[2][1], families[k], dir, Bx, γ), mhd_wave_speed(w[2][end], families[k], dir, Bx, γ))) : (w[2], w[2])
    for k = 1:3
        l, r = edge(sol.wavesL[k], k, -1)
        push!(waves, (family=families[k], kind=sol.wavesL[k][1], speed_left=l, speed_right=r))
    end
    push!(waves, (family=:contact, kind=:contact, speed_left=sol.statesL[3].vx, speed_right=sol.statesL[3].vx))
    for k = 3:-1:1
        l, r = edge(sol.wavesR[k], k, +1)
        push!(waves, (family=families[k], kind=sol.wavesR[k][1], speed_left=l, speed_right=r))
    end
    named(W) = (rho=W.ρ, P=W.p, vx=W.vx, vy=W.vt[1], vz=W.vt[2], By=W.bt[1] * u, Bz=W.bt[2] * u)
    states = [named(WL), named.(sol.statesL)..., named.(reverse(sol.statesR))..., named(WR)]

    return MHDRiemannSolution(copy(x), rho, P, P_tot, U, vx, vy, vz, fill(Bx * u, N), By, Bz, waves, states)
end
