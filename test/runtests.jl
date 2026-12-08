using AnalyticMHDTestSolutions, Test

@testset "Shocktubes" begin
    
    @testset "Riemann Sod-Shock" begin

        par = RiemannParameters(Ul=100.0, Mach=10.0, t=1.5)

        x = collect(50.0:0.01:100.0)

        sol = solve(x, par)

        @test sol.rho3 ≈ 0.37667409437005994
        @test sol.rho4 ≈ 0.4854368932038835
        @test sol.P34  ≈ 13.097397114653086

        # parameter tests
        @test_nowarn par = RiemannParameters(Pl=100.0, Mach=10.0, t=1.5)
        #@test_nowarn par = RiemannParameters(Pr=1.0, Mach=10.0, t=1.5)
        #@test_nowarn par = RiemannParameters(Ur=1.0, Mach=10.0, t=1.5)

        #@test_throws ErrorException("No initial Pressure or energy values given!") par = RiemannParameters(Mach=10.0, t=1.5)

        #@test_nowarn par = RiemannParameters(Pr=1.0, Mach=10.0, t=1.5)
    
        #@test_throws ErrorException("Ur, Pr and Mach are zero! Can't find solution!") par = RiemannParameters(Ul=100.0, t=1.5)
        #@test_throws ErrorException("Ul, Pl and Mach are zero! Can't find solution!") par = RiemannParameters(Ur=1.0, t=1.5)

        @test_nowarn par = RiemannParameters(Ul=100.0, Ur=1.0, t=1.5)

    end

    @testset "Riemann CR-Shock" begin

        par = RiemannParameters(Pl=63.400, Pr=0.1, Mach=10.0, dsa_model=4, t=1.5)

        x = collect(50.0:0.01:100.0)

        sol = solve(x, par)

        @test sol.rho3    ≈ 0.3699882303652922
        @test sol.rho4    ≈ 0.5925766595991485
        @test sol.P34_tot ≈ 12.089335761741005
        @test sol.P4_cr   ≈ 3.583255961157783

    end

    @testset "Riemann CR-Shock with seed CRs" begin

        # Pfrommer+17, MNRAS 465, 4500, Table 1: P_cr/P_th = 2 left, 1 right
        Pth_l = 51.516 / 3
        x = collect(0.0:0.5:10.0)

        # without CR acceleration
        par = RiemannParameters(Pl=Pth_l, Pr=0.05, P_cr_l=2Pth_l, P_cr_r=0.05,
                                Mach=10.0, t=0.35, x_contact=5.0)
        @test par isa AnalyticMHDTestSolutions.SodCRParameters_withCRs
        sol = solve(x, par)
        @test round(sol.xs, digits=2)   == 3.90
        @test round(sol.Mach, digits=2) == 10.00
        @test sol.xs      ≈ 3.900106738177547  rtol = 1.e-8
        @test sol.rho3    ≈ 0.3456414022857202 rtol = 1.e-8
        @test sol.P34_tot ≈ 11.25400699332839  rtol = 1.e-8
        @test sol.P3_cr   ≈ 8.330771450481901  rtol = 1.e-8
        @test sol.P4_cr   ≈ 0.05 * sol.xs^(4 / 3) rtol = 1.e-12
        # rarefaction fan
        @test sol.rho[7]  ≈ 0.7529734011868291 rtol = 1.e-8
        @test sol.v[7]    ≈ 2.3694876795192483 rtol = 1.e-8

        # with CR acceleration, ζ ≈ 0.5
        par = RiemannParameters(Pl=Pth_l, Pr=0.05, P_cr_l=2Pth_l, P_cr_r=0.05,
                                Mach=10.0, t=0.35, x_contact=5.0, dsa_model=4)
        sol = solve(x, par)
        @test round(sol.xs, digits=2)   == 4.78
        @test round(sol.Mach, digits=2) == 9.56
        @test sol.xs    ≈ 4.7802709088892    rtol = 1.e-8
        @test sol.P4_cr ≈ 3.6883491829437434 rtol = 1.e-8

        # jump conditions in the shock frame and injected fraction of the dissipated energy
        γt, γc = par.γ_th, par.γ_cr
        w1, w2 = sol.vs, sol.vs - sol.v34
        P1, P2 = par.Pr + par.P_cr_r, sol.P4_th + sol.P4_cr
        ε1 = par.Pr / (γt - 1) + par.P_cr_r / (γc - 1)
        ε2 = sol.P4_th / (γt - 1) + sol.P4_cr / (γc - 1)
        @test par.rhor * w1 ≈ sol.rho4 * w2 rtol = 1.e-12
        @test par.rhor * w1^2 + P1 ≈ sol.rho4 * w2^2 + P2 rtol = 1.e-12
        @test w1 * (0.5par.rhor * w1^2 + ε1 + P1) ≈ w2 * (0.5sol.rho4 * w2^2 + ε2 + P2) rtol = 1.e-12
        ε_inj  = (sol.P4_cr - par.P_cr_r * sol.xs^γc) / (γc - 1)
        ε_diss = ε2 - par.Pr / (γt - 1) * sol.xs^γt - par.P_cr_r / (γc - 1) * sol.xs^γc
        @test ε_inj / ε_diss ≈ par.ζ rtol = 1.e-12

        # seeds on one side only, or given as specific energy
        @test RiemannParameters(Pl=Pth_l, Pr=0.05, P_cr_l=1.0, t=0.35) isa AnalyticMHDTestSolutions.SodCRParameters_withCRs
        @test RiemannParameters(Pl=Pth_l, Pr=0.05, E_cr_r=0.5, t=0.35) isa AnalyticMHDTestSolutions.SodCRParameters_withCRs

        # no CRs and no acceleration reduces to the pure hydro solution (Toro test 1)
        par = AnalyticMHDTestSolutions.SodCRParameters_withCRs(Pl=1.0, Pr=0.1, t=0.2, γ_th=1.4)
        sol = solve([70.0], par)
        @test sol.P34_tot ≈ 0.30313 atol = 1.e-5
        @test sol.v34     ≈ 0.92745 atol = 1.e-5
        @test sol.rho3    ≈ 0.42632 atol = 1.e-5
        @test sol.rho4    ≈ 0.26557 atol = 1.e-5

    end

end

"""
Maximum relative residual of the Rankine-Hugoniot conditions s [U] = [F] across all discontinuities
of an MHD shock-tube solution (magnetic pressure B²/2).
"""
function mhd_jump_residual(sol, γ)
    Bx = sol.Bx[1]
    cons(S) = (S.rho, S.rho * S.vx, S.rho * S.vy, S.rho * S.vz,
               S.P / (γ - 1) + 0.5S.rho * (S.vx^2 + S.vy^2 + S.vz^2) + 0.5 * (Bx^2 + S.By^2 + S.Bz^2), S.By, S.Bz)
    function flux(S)
        pT = S.P + 0.5 * (Bx^2 + S.By^2 + S.Bz^2)
        E = cons(S)[5]
        return (S.rho * S.vx, S.rho * S.vx^2 + pT - Bx^2, S.rho * S.vx * S.vy - Bx * S.By, S.rho * S.vx * S.vz - Bx * S.Bz,
                (E + pT) * S.vx - Bx * (S.vx * Bx + S.vy * S.By + S.vz * S.Bz), S.By * S.vx - Bx * S.vy, S.Bz * S.vx - Bx * S.vz)
    end
    worst = 0.0
    for (k, w) in enumerate(sol.waves)
        w.kind in (:shock, :rotational, :contact) || continue
        a, b, s = sol.states[k], sol.states[k+1], w.speed_left
        r = s .* (cons(b) .- cons(a)) .- (flux(b) .- flux(a))
        worst = max(worst, maximum(abs.(r)) / (maximum(abs.(flux(a))) + abs(s) * maximum(abs.(cons(a)))))
    end
    return worst
end

@testset "MHD shock tubes" begin

    s4π = sqrt(4π)
    x = collect(range(0.0, 1.0, length=11))
    # intermediate states (ρ, vx, vy, vz, By, Bz, P) of Ryu & Jones (1995), Tables 1A-5A; states[2:7]
    # are the zones behind the left fast wave ... between the right rotational and fast wave
    row(S) = [S.rho, S.vx, S.vy, S.vz, S.By, S.Bz, S.P]
    dev(c, t) = maximum(abs(a - b) / max(abs(b), 1.0) for (a, b) in zip(c, t))

    @testset "Ryu & Jones 2a" begin
        par = RiemannParameters(rhol=1.08, rhor=1.0, Pl=0.95, Pr=1.0, vl=[1.2, 0.01, 0.5],
                                Bl=[2, 3.6, 2] ./ s4π, Br=[2, 4, 2] ./ s4π, t=0.2, x_contact=0.5)
        @test par isa AnalyticMHDTestSolutions.MHDRiemannParameters
        sol = solve(x, par)
        @test [w.kind for w in sol.waves] == [:shock, :rotational, :shock, :contact, :shock, :rotational, :shock]
        table = ([1.4903, 0.60588, 0.11235, 0.55686, 1.4383, 0.79907, 1.6558],
                 [1.4903, 0.60588, 0.22157, 0.30125, 1.5716, 0.48702, 1.6558],
                 [1.6343, 0.57538, 4.7602e-2, 0.24734, 1.4126, 0.43772, 1.9317],
                 [1.4735, 0.57538, 4.7601e-2, 0.24734, 1.4126, 0.43772, 1.9317],
                 [1.3090, 0.53432, -0.18411, 0.17554, 1.6103, 0.49899, 1.5844],
                 [1.3090, 0.53432, -9.4572e-2, -4.7286e-2, 1.5078, 0.75392, 1.5844])
        for k = 1:6
            @test dev(row(sol.states[k+1]), table[k]) < 1.e-4
        end
        # wave positions in x/t of Torrilhon's solver (contact excluded)
        speeds = [w.speed_left for w in sol.waves if w.kind != :contact]
        @test speeds ≈ [-0.957840, 0.143728, 0.259691, 0.902124, 1.027452, 2.263788] atol = 2.e-6
        @test mhd_jump_residual(sol, 5 / 3) < 1.e-10
        # the same tube with magnetic pressure B²/(8π)
        parG = RiemannParameters(rhol=1.08, rhor=1.0, Pl=0.95, Pr=1.0, vl=[1.2, 0.01, 0.5],
                                 Bl=[2, 3.6, 2], Br=[2, 4, 2], t=0.2, x_contact=0.5, gaussian_units=true)
        solG = solve(x, parG)
        @test solG.rho ≈ sol.rho rtol = 1.e-10
        @test solG.By ≈ s4π .* sol.By rtol = 1.e-10
    end

    @testset "Ryu & Jones 1a, 4d, 5a" begin
        # 1a: colliding flows
        sol = solve(x, RiemannParameters(rhol=1.0, rhor=1.0, Pl=20.0, Pr=1.0, vl=[10.0, 0, 0], vr=[-10.0, 0, 0],
                                         Bl=[5, 5, 0] ./ s4π, Br=[5, 5, 0] ./ s4π, t=0.08, x_contact=0.5))
        @test dev(row(sol.states[4]), [2.6713, 0.72376, 0.35684, 0, 4.0380, 0, 150.19]) < 1.e-4
        @test dev(row(sol.states[5]), [3.8508, 0.72376, 0.35684, 0, 4.0380, 0, 150.19]) < 1.e-4
        @test mhd_jump_residual(sol, 5 / 3) < 1.e-10
        # 4d with zero field on the left (switch-on slow rarefaction); RJ's table used a seed field of
        # 1e-3, so the states agree to that level
        sol = solve(x, RiemannParameters(rhol=1.0, rhor=0.3, Pl=1.0, Pr=0.2, vr=[0, 0, 1.0],
                                         Bl=[0.7, 0, 0], Br=[0.7, 1, 0], t=0.16, x_contact=0.5))
        @test [w.kind for w in sol.waves][1:3] == [:rarefaction, :none, :rarefaction]
        @test dev(row(sol.states[4]), [0.65148, 0.32269, 0.80687, 0.44276, 0.66037, 0.36192, 0.48959]) < 2.e-3
        @test dev(row(sol.states[5]), [0.49728, 0.32268, 0.80687, 0.44276, 0.66037, 0.36192, 0.48959]) < 2.e-3
        # 5a: coplanar field reversal, solved with a rotational discontinuity that turns the field by π
        sol = solve(x, RiemannParameters(rhol=1.0, rhor=0.125, Pl=1.0, Pr=0.1,
                                         Bl=[0.75, 1, 0], Br=[0.75, -1, 0], t=0.1, x_contact=0.5))
        @test dev(row(sol.states[3]), [0.65673, 0.65790, -1.6235, 0, -0.54966, 0, 0.49618]) < 1.e-4
        @test dev(row(sol.states[4]), [0.66535, 0.64841, -1.6053, 0, -0.53799, 0, 0.50709]) < 1.e-4
        @test mhd_jump_residual(sol, 5 / 3) < 1.e-10
        # Brio & Wu with γ = 2: wave positions of Torrilhon's solver (left edges; contact excluded)
        sol = solve(x, RiemannParameters(rhol=1.0, rhor=0.125, Pl=1.0, Pr=0.1, Bl=[0.75, 1, 0], Br=[0.75, -1, 0],
                                         t=0.1, x_contact=0.5, γ_th=2.0))
        edges = [w.speed_left for w in sol.waves if w.kind ∉ (:contact, :none)]
        @test edges ≈ [-1.792285, -0.280742, -0.117758, 1.419872, 3.315279] atol = 2.e-6
    end

    @testset "MHD limits and errors" begin
        # no field: gas dynamics (Toro test 1)
        par = AnalyticMHDTestSolutions.MHDRiemannParameters(rhol=1.0, rhor=0.125, Pl=1.0, Pr=0.1, t=0.2, γ_th=1.4, x_contact=0.5)
        sol = solve([0.5], par)
        @test sol.states[4].P  ≈ 0.30313 atol = 1.e-5
        @test sol.states[4].vx ≈ 0.92745 atol = 1.e-5
        @test sol.states[4].rho ≈ 0.42632 atol = 1.e-5
        @test sol.states[5].rho ≈ 0.26557 atol = 1.e-5
        # field along the tube: gas dynamics with zero transverse field; the left fan crosses the triple
        # umbilic a = c_A, where it continues as a slow fan, and the right shock is a slow shock
        xs = collect(range(0.02, 0.98, length=97))
        hydro = solve(xs, RiemannParameters(rhol=1.0, rhor=0.125, Pl=1.0, Pr=0.1, t=0.2, x_contact=0.5, γ_th=5 / 3))
        sol = solve(xs, RiemannParameters(rhol=1.0, rhor=0.125, Pl=1.0, Pr=0.1, Bl=[1.0, 0, 0], Br=[1.0, 0, 0],
                                          t=0.2, x_contact=0.5, γ_th=5 / 3))
        @test [w.kind for w in sol.waves] == [:rarefaction, :none, :rarefaction, :contact, :shock, :none, :none]
        @test maximum(abs.(sol.rho .- hydro.rho)) < 1.e-6
        @test maximum(abs.(sol.P .- hydro.P)) < 1.e-6
        @test maximum(abs.(sol.vx .- hydro.v)) < 1.e-6
        @test maximum(abs, [sol.By; sol.Bz; sol.vy; sol.vz]) < 1.e-12
        # coplanar reversal with a strong normal field: the solution turns the field with a rotational
        # discontinuity; complete switch-off fast fans on both sides do not satisfy the contact conditions
        par = RiemannParameters(rhol=0.8169709919329378, rhor=0.6364587794653325, Pl=1.7326203757068768, Pr=1.2481287513314943,
                                vl=[-0.3962986023374677, 0.5158696923062068, 0], vr=[0.45482579570515996, 0.8017193283566999, 0],
                                Bl=[-2.0040309037084385, 0.5027933081296434, 0], Br=[-2.0040309037084385, -0.7994593441168716, 0],
                                t=0.1, x_contact=0.5, γ_th=1.4)
        sol = solve(x, par)
        @test [w.kind for w in sol.waves] == [:rarefaction, :rotational, :rarefaction, :contact, :rarefaction, :none, :rarefaction]
        @test mhd_jump_residual(sol, 1.4) < 1.e-10
        AMS = AnalyticMHDTestSolutions
        WL = AMS.MHDState(par.rhol, par.Pl, par.vl[1], (par.vl[2], 0.0), (par.Bl[2], 0.0))
        WR = AMS.MHDState(par.rhor, par.Pr, par.vr[1], (par.vr[2], 0.0), (par.Br[2], 0.0))
        z_switchoff = [-2AMS.MAX_FAN_STRENGTH, 0.0257163, 0.0269045, -2AMS.MAX_FAN_STRENGTH, 0.0]
        @test maximum(abs.(AMS.contact_residual(z_switchoff, WL, WR, par.Bl[1], 1.4))) > 1.e-2
        @test_throws ErrorException RiemannParameters(Pl=1.0, Pr=0.1, Bl=[1.0, 1, 0], Br=[1.0, 1, 0], P_cr_l=1.0, t=0.1)
        @test_throws ErrorException RiemannParameters(Pl=1.0, Pr=0.1, Bl=[1.0, 1, 0], Br=[0.5, 1, 0], t=0.1)
    end

end

@testset "Sedov" begin
    
    @testset "SedovParameters" begin
        
        sedov_par = SedovParameters(0.05, Ndim=2)

        @test sedov_par.rho_s ≈ 4.0
        @test sedov_par.cs_out ≈ 0.10540925533894599

    end

    @testset "Solve Sedov" begin
        
        sedov_par = SedovParameters(0.05, Ndim=2)

        r = collect(0:1.e-6:1)
        sedov_solution = solve(r, sedov_par)

        @test sedov_solution.r_shock ≈ 0.2579946345475619
        @test sedov_solution.v_shock ≈ 1.9349597591067142

        @test maximum(sedov_solution.rho) ≈ 3.999918836390594
        @test maximum(sedov_solution.P) ≈ 4.992021760159045
        @test maximum(sedov_solution.vr) ≈ 1.9349514306830518

        # shock Mach number from the shock speed Ṙ = 2R / ((ndim + 2) t)
        @test sedov_solution.mach ≈ 2sedov_solution.r_shock / (4 * 0.05) / sedov_par.cs_out

    end

    @testset "Sedov energy constant" begin

        # reference values from an independent integration of the similarity ODEs
        get_fit = AnalyticMHDTestSolutions.get_ideal_sedov_fit
        @test get_fit(3, γ=1.4).alpha   ≈ 0.851072 rtol = 1.e-5
        @test get_fit(2, γ=1.4).alpha   ≈ 0.984074 rtol = 1.e-5
        @test get_fit(1, γ=1.4).alpha   ≈ 1.077486 rtol = 1.e-5
        @test get_fit(3, γ=5/3).alpha   ≈ 0.493590 rtol = 1.e-5
        @test get_fit(3, γ=1.1).alpha   ≈ 3.419543 rtol = 1.e-5
        @test get_fit(3, γ=2.0).alpha   ≈ 0.311988 rtol = 1.e-5

    end

end