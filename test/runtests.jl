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

        # reference values from an independent integration of the similarity ODEs;
        # the γ = 1.4 values agree with Kamm & Timmes (2007)
        get_fit = AnalyticMHDTestSolutions.get_ideal_sedov_fit
        @test get_fit(3, γ=1.4).alpha   ≈ 0.851072 rtol = 1.e-5
        @test get_fit(2, γ=1.4).alpha   ≈ 0.984074 rtol = 1.e-5
        @test get_fit(1, γ=1.4).alpha   ≈ 1.077486 rtol = 1.e-5
        @test get_fit(3, γ=5/3).alpha   ≈ 0.493590 rtol = 1.e-5
        @test get_fit(3, γ=1.1).alpha   ≈ 3.419543 rtol = 1.e-5
        @test get_fit(3, γ=2.0).alpha   ≈ 0.311988 rtol = 1.e-5

    end

end