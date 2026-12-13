@testset "Controls" begin
    design = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
    d = parse_device(design)

    @testset "OpPoint construction" begin
        @test OpPoint(; c1_z = 0.012) == OpPoint(Dict("c1_z" => 0.012))
        @test OpPoint(; q1 = (ng = 0.25,)) == OpPoint(Dict("q1" => Dict("ng" => 0.25)))
        @test_throws ArgumentError OpPoint(Dict("c1_z" => "0.012"))
    end

    @testset "flux" begin
        pp = resolve(d, OpPoint())
        @test flux(pp, :q1) == 0.0                     # offset only, lines at 0 V
        @test flux(pp, :c1) == 0.0

        pp = resolve(d, OpPoint(; c1_z = 0.012))
        @test flux(pp, :c1) ≈ 1.1 * 0.012
        @test flux(pp, :q1) == 0.0

        pp = resolve(d, OpPoint(; q1_z = 0.1, c1_z = 0.012))  # q1_z reaches c1 (crosstalk)
        @test flux(pp, :q1) ≈ 0.8 * 0.1
        @test flux(pp, :c1) ≈ 0.02 * 0.1 + 1.1 * 0.012

        pp = resolve(d, OpPoint(; q1 = (flux = 0.25,), c1_z = 0.012))
        @test flux(pp, :q1) == 0.25
        @test occursin("one or the other",
                       errmsg(() -> resolve(d, OpPoint(; q1 = (flux = 0.25,), q1_z = 0.1))))
        @test occursin("no flux", errmsg(() -> resolve(d, OpPoint(; q2 = (flux = 0.1,)))))
        @test occursin("has no physical quantity flux", errmsg(() -> flux(resolve(d, OpPoint()), :q2)))

        nooff = deepcopy(design)
        delete!(nooff["elements"]["c1"], "flux_offset")
        pp = resolve(parse_device(nooff), OpPoint(; c1_z = 0.012))
        @test occursin("flux_offset is unknown", errmsg(() -> flux(pp, :c1)))
        @test flux(pp, :q1) == 0.0                     # other elements unaffected
    end

    @testset "ng" begin
        pp = resolve(d, OpPoint())
        @test ng(pp, :q2) == 0.0
        @test occursin("marginalize", errmsg(() -> ng(pp, :q1)))
        @test ng(resolve(d, OpPoint(; q1 = (ng = 0.25,))), :q1) == 0.25
    end

    @testset "drives" begin
        pp = resolve(d, OpPoint(; q1_xy = (amp = 0.2, freq = 4.9)))
        @test length(pp.drives) == 1
        dr = only(pp.drives)
        @test dr.target == :q1 && dr.rabi ≈ 0.05 * 0.2 && dr.freq == 4.9
        @test only(resolve(d, OpPoint(; q1_xy = (rabi = 0.02, freq = 4.9))).drives).rabi == 0.02
        @test occursin("missing freq", errmsg(() -> resolve(d, OpPoint(; q1_xy = (amp = 0.2,)))))
        @test occursin("give { amp, freq }",
                       errmsg(() -> resolve(d, OpPoint(; q1_xy = (amp = 0.2, rabi = 0.1, freq = 4.9)))))
    end

    @testset "validation" begin
        @test occursin("neither an element nor a control line",
                       errmsg(() -> resolve(d, OpPoint(; q9_z = 0.1))))
        @test occursin("takes a voltage", errmsg(() -> resolve(d, OpPoint(; q1_z = (amp = 0.1,)))))
        @test occursin("unknown override", errmsg(() -> resolve(d, OpPoint(; q1 = (Ej = 0.1,)))))
    end

    @testset "equal operating points are one key" begin
        a, b = OpPoint(; q1_z = 0.1, q1 = (ng = 0.2,)), OpPoint(; q1 = (ng = 0.2,), q1_z = 0.1)
        @test a == b && hash(a) == hash(b) && length(unique([a, b])) == 1
    end
end
