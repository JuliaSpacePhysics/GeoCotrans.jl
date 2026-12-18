@testitem "field line tracing" begin
    using OrdinaryDiffEqTsit5, Dates, LinearAlgebra
    t = DateTime(2020, 1, 1)
    p_north = SphericalPoint(GEO, 1.0, deg2rad(35), 0.0)  # B points inward at r = 1
    outer = GEO(3.0, 0.0, 0.5)

    @testset "trace" begin
        sol_fwd = trace([3.0, 0.0, 0.5], t, Tsit5(); dir = 1, from = (GEO, Cartesian3))
        sol_bwd = trace([3.0, 0.0, 0.5], t, Tsit5(); dir = -1, from = (GEO, Cartesian3))
        @test norm(sol_fwd.u[end]) ≈ 1.0 atol = 1.0e-6
        @test sign(sol_fwd.u[end][3]) != sign(sol_bwd.u[end][3])

        # outer boundary & unbounded rmax
        sol_out = trace(GEO(-5.0, 0.0, 3.0), t, Tsit5(); rmax = 6, dir = -1)
        @test length(sol_out.u) > 1
        @test norm(sol_out.u[end]) ≈ 6.0 atol = 1.0e-6
        @test norm(trace(GEO(3.0, 0.0, 0.0), t, Tsit5(); rmax = Inf).u[end]) ≈ 1.0 atol = 1.0e-6

        # non-Cartesian input & validation
        g = GeodeticPoint(60.0, 5.0, 10000.0)
        sol_g = trace(GEO(GeoCotrans.gdz2car(g)), t, Tsit5())
        @test trace(g, t, Tsit5()).u[end] ≈ sol_g.u[end]
        @test trace(collect(Tuple(g)), t, Tsit5(); from = Geodetic).u[end] ≈ sol_g.u[end]
        @test_throws ArgumentError trace([3.0, 0.0, 0.0], t, Tsit5())
        @test_throws ArgumentError trace(GEO(3.0, 0.0, 0.0), t, Tsit5(); dir = 2)

        # boundary start heading out of domain
        sol_in = trace(p_north, t, Tsit5(); dir = 1, rmin = 1.0)
        @test sol_in.t[end] == 0.0 && norm(sol_in.u[end]) ≈ 1.0

        # `t` omitted: needs a static model and frame conversion
        static = GeoCotrans.freeze(IGRF(), t)
        @test trace(outer, Tsit5(); model = static).u[end] ≈ trace(outer, t, Tsit5()).u[end]
        @test_throws ArgumentError trace(outer, Tsit5())
        @test_throws ArgumentError trace(GSM(3.0, 0.5, 1.2), Tsit5(); model = static)
    end

    @testset "find_footpoint" begin
        pos = GSM(3.0, 0.0, 0.5)
        fp_n = find_footpoint(pos, t, Tsit5(); dir = 1)
        @test norm(fp_n.pos) ≈ 1.0 atol = 1.0e-6
        @test fp_n.pos[3] > 0 && fp_n.s > 0
        @test fp_n.pos ≈ GSM(trace(pos, t, Tsit5(); dir = 1).u[end])

        # open / outward-boundary starts -> nothing
        @test isnothing(find_footpoint(GEO(0.0, 0.0, 1.5), t, Tsit5(); dir = -1, rmax = 5.0))
        @test isnothing(find_footpoint(outer, t, Tsit5(); dir = -1, rmax = norm(outer)))

        # starting on rmin: inward returns immediately, outward traces to conjugate footpoint
        fp0 = find_footpoint(p_north, t, Tsit5(); dir = 1, rmin = 1.0)
        @test fp0.pos == GEO(GeoCotrans.to_cartesian(Spherical, p_north)) && fp0.s == 0.0
        fp_conj = find_footpoint(p_north, t, Tsit5(); dir = -1, rmin = 1.0)
        @test norm(fp_conj.pos) ≈ 1.0 atol = 1.0e-6
        @test fp_conj.pos[3] < 0 && fp_conj.s > 1.0
    end

    @testset "find_magnetic_equator" begin
        pos = GEO(3.0, 0.5, 1.2)
        eq = find_magnetic_equator(pos, t, Tsit5())
        @test eq.pos isa FrameVector{typeof(GEO)}
        @test norm(IGRF()(eq.pos, t)) ≈ eq.Bmin
        # IRBEM Fortran e7cecb0 `find_magequator(t, collect(pos); coord = "GEO", kext = 0)`
        @test eq.pos ≈ GEO(3.6137059160487484, 0.7826024395774225, 0.06390538785274343) rtol = 1.0e-3
        @test eq.Bmin ≈ 567.5666905062388 rtol = 1.0e-3

        # open field lines (incl. z-axis) and boundary starts heading outward -> nothing
        @test isnothing(find_magnetic_equator(GEO(0.3, 0.0, 1.5), t, Tsit5()))
        @test isnothing(find_magnetic_equator(GEO(0.0, 0.0, 1.5), t, Tsit5()))
        @test isnothing(find_magnetic_equator(outer, t, Tsit5(); rmax = norm(outer)))

        # model native to GSM: positions and field pass through the GSM transform
        struct GSMModel <: GeoCotrans.MagneticFieldModel end
        GeoCotrans.frame(::GSMModel) = GSM
        GeoCotrans.evalmodel(::GSMModel, x, y, z, t) = IGRF()([x, y, z], t; from = GSM) + GSM(0, 0, -20)
        model = GSMModel()
        tt = DateTime(2001, 1, 1, 2, 3, 4)
        eq = find_magnetic_equator(GSM(-4.0, 0.0, 0.5), tt, Tsit5(); model)
        @test eq.pos isa FrameVector{typeof(GSM)}
        Bmag(r) = norm(model(r, tt; from = GSM, to = GSM))
        @test norm(model(eq.pos, tt)) ≈ eq.Bmin
        for dir in (1, -1)
            sol = trace(eq.pos, tt, Tsit5(); model, dir, maxs = 0.3)
            @test Bmag(sol.u[end]) > eq.Bmin
        end
    end
end
