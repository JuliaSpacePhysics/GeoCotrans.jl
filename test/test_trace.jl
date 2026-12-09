@testitem "trace" begin
    using OrdinaryDiffEqTsit5
    using Dates
    using LinearAlgebra
    t = DateTime(2020, 1, 1)

    @testset "Tracing in both directions" begin
        pos = [3.0, 0.0, 0.5]
        from = (GEO, Cartesian3)

        # Trace parallel to B
        sol_fwd = trace(pos, t, Tsit5(); dir = 1, from)

        # Trace anti-parallel to B
        sol_bwd = trace(pos, t, Tsit5(); dir = -1, from)

        # Both should reach inner boundary in opposite hemispheres
        @test norm(sol_fwd.u[end]) ≈ 1.0 atol = 1.0e-6
        @test norm(sol_bwd.u[end]) ≈ 1.0 atol = 1.0e-6
        @test sign(sol_fwd.u[end][3]) != sign(sol_bwd.u[end][3])
    end

    @testset "Outer boundary reached" begin
        pos = GEO(-5.0, 0.0, 3.0)
        sol = trace(pos, t, Tsit5(); rmax = 6, dir = -1)

        # Should eventually hit outer boundary
        @test length(sol.u) > 1
        r_end = norm(sol.u[end])
        @test 5.9 < r_end <= 6.1
    end

    @testset "Tracing limits" begin
        pos = GEO(3.0, 0.0, 0.0)
        sol = trace(pos, t, Tsit5(); rmax = Inf)
        @test norm(sol.u[end]) ≈ 1.0 atol = 1.0e-6
    end

    @testset "non-Cartesian input" begin
        g = GeodeticPoint(60.0, 5.0, 10000.0)
        sol = trace(GEO(GeoCotrans.gdz2car(g)), t, Tsit5())
        @test trace(g, t, Tsit5()).u[end] ≈ sol.u[end]
        @test trace(collect(Tuple(g)), t, Tsit5(); from = Geodetic).u[end] ≈ sol.u[end]
        @test_throws ArgumentError trace([3.0, 0.0, 0.0], t, Tsit5())
        @test_throws ArgumentError trace(GEO(3.0, 0.0, 0.0), t, Tsit5(); dir = 2)
    end

    @testset "boundary start heading out of domain" begin
        # northern mid-latitude on r = rmin: B points inward (dir = 1 exits immediately)
        p_north = SphericalPoint(GEO, 1.0, deg2rad(35), 0.0)
        sol_in = trace(p_north, t, Tsit5(); dir = 1, rmin = 1.0)
        @test sol_in.t[end] == 0.0 && norm(sol_in.u[end]) ≈ 1.0
    end
end

@testitem "find_magequator" begin
    using OrdinaryDiffEqTsit5, Dates, LinearAlgebra
    t = DateTime(2020, 1, 1)
    pos = GEO(3.0, 0.5, 1.2)
    eq = find_magequator(pos, t, Tsit5())
    @test eq.pos isa FrameVector{typeof(GEO)}
    @test norm(IGRF()(eq.pos, t)) ≈ eq.Bmin
    # IRBEM Fortran e7cecb0 `find_magequator(t, collect(pos); coord = "GEO", kext = 0)`
    @test eq.pos ≈ GEO(3.6137059160487484, 0.7826024395774225, 0.06390538785274343) rtol = 1.0e-3
    @test eq.Bmin ≈ 567.5666905062388 rtol = 1.0e-3

    # open field lines (incl. z-axis) and boundary starts heading outward -> nothing
    @test isnothing(find_magequator(GEO(0.3, 0.0, 1.5), t, Tsit5()))
    @test isnothing(find_magequator(GEO(0.0, 0.0, 1.5), t, Tsit5()))
    outer = GEO(3.0, 0.0, 0.5)
    @test isnothing(find_magequator(outer, t, Tsit5(); rmax = norm(outer)))

    # model native to GSM: positions and field pass through the GSM transform
    struct GSMModel <: GeoCotrans.MagneticFieldModel end
    GeoCotrans.frame(::GSMModel) = GSM
    GeoCotrans.evalmodel(::GSMModel, x, y, z, t) = IGRF()([x, y, z], t; from = GSM) + GSM(0, 0, -20)
    model = GSMModel()
    tt = DateTime(2001, 1, 1, 2, 3, 4)
    eq = find_magequator(GSM(-4.0, 0.0, 0.5), tt, Tsit5(); model)
    @test eq.pos isa FrameVector{typeof(GSM)}
    Bmag(r) = norm(model(r, tt; from = GSM, to = GSM))
    @test norm(model(eq.pos, tt)) ≈ eq.Bmin
    for dir in (1, -1)
        sol = trace(eq.pos, tt, Tsit5(); model, dir, maxs = 0.3)
        @test Bmag(sol.u[end]) > eq.Bmin
    end
end
