@testset "Fields" begin
    delta, kappa, eps = 0.0007, 0.0004, 0.009
    @testset "constant drive" begin
        a = constant_field(delta, kappa, eps)
        @test a(0.0) == 0
        @test abs2(a(1e6)) ≈ steady_photons(delta, kappa, eps)
        @test steady_photons(0, kappa, eps) ≈ (2eps / kappa)^2          # on resonance
        # da/dt = -2pi [(i delta + kappa/2) a + i eps]
        t, h = 300.0, 1e-3
        @test (a(t + h) - a(t - h)) / 2h ≈ -2pi * ((im * delta + kappa / 2) * a(t) + im * eps) rtol = 1e-6
        @test constant_field(delta, kappa, eps; a0 = 2.0)(0.0) == 2.0
    end
    @testset "pulses = the old sampled solution" begin
        w = 2pi
        for (shape, kw) in ((:square, (;)), (:three_step, (first = 100.0, third = 80.0)))
            p = Pulse(shape; Du = 3000.0, kw...)
            a, _ = pulsed_field(delta, kappa, eps, p)
            for t in (10.0, 99.0, 700.0, 2999.0, 3050.0, 4000.0)
                @test a(t) ≈ Reference.pulsed_field(w * delta, w * kappa, w * eps, shape, t; Du = 3000.0, kw...) rtol = 1e-9
            end
        end
    end
    @testset "what the shaping is for" begin
        p = Pulse(:three_step; ti = 50.0, Du = 3000.0, first = 100.0, third = 80.0, phase_correction = true)
        a, v = pulsed_field(delta, kappa, eps, p)
        ss = steady_photons(delta, kappa, eps)
        @test a(49.0) == 0
        @test abs2(a(150.0)) ≈ ss && abs2(a(1500.0)) ≈ ss               # steady at the end of the first step
        @test abs2(a(3130.0)) < 1e-12 * ss                              # empty at the end of the last
        @test v(1000.0) == 1 && v(4000.0) == 0 && field_edges(p) == [50.0, 150.0, 3050.0, 3130.0]
        @test occursin("first", errmsg(() -> Pulse(:two_step; Du = 10.0)))
        @test occursin("shape", errmsg(() -> Pulse(:round; Du = 10.0)))
    end
    @testset "a given photon number" begin
        a, edges = square_photons(40.0; ti = 10.0, Du = 100.0, rise = 20.0)
        @test abs2.(a.([0.0, 20.0, 50.0, 120.0, 131.0])) ≈ [0, 20, 40, 20, 0]
        @test edges == [10.0, 30.0, 110.0, 130.0]
        @test square_photons(4.0; Du = 5.0)[1](5.0) == 0
    end
end
