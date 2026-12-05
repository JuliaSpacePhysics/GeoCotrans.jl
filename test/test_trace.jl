@testitem "trace" begin
    using OrdinaryDiffEqTsit5
    using Dates
    using LinearAlgebra
    t = DateTime(2020, 1, 1)

    @testset "Tracing in both directions" begin
        pos = [3.0, 0.0, 0.5]
        from = (GEO(), Cartesian3())

        # Trace parallel to B
        sol_fwd = trace(pos, t, Tsit5(); dir = 1, from)

        # Trace anti-parallel to B
        sol_bwd = trace(pos, t, Tsit5(); dir = -1, from)

        # Both should reach inner boundary for dipole-like field
        r_fwd_end = norm(sol_fwd.u[end])
        r_bwd_end = norm(sol_bwd.u[end])
        @test r_fwd_end ≈ 1.0 rtol = 0.1
        @test r_bwd_end ≈ 1.0 rtol = 0.1

        # The endpoints should be in different hemispheres (approximately)
        z_fwd = sol_fwd.u[end][3]
        z_bwd = sol_bwd.u[end][3]
        @test sign(z_fwd) != sign(z_bwd) || abs(z_fwd) < 0.5 || abs(z_bwd) < 0.5
    end

    @testset "Outer boundary reached" begin
        pos = GEO(-5.0, 0.0, 3.0)
        sol = trace(pos, t, Tsit5(); rlim = 6.0, dir = -1)

        # Should eventually hit outer boundary
        @test length(sol.u) > 1
        r_end = norm(sol.u[end])
        @test 5.9 < r_end <= 6.1
    end

    @testset "CoordinateVector input interface" begin
        pos = GEO(3.0, 0.0, 0.0)
        sol = trace(pos, t, Tsit5(); rlim = 10.0, r0 = 1.0)

        @test norm(sol.u[end]) ≈ 1.0 rtol = 0.1
        @test length(sol.u) > 10
    end

    @testset "non-Cartesian input" begin
        g = GDZ(60.0, 5.0, 10000.0)
        sol = trace(GEO(GeoCotrans.gdz2car(60.0, 5.0, 10000.0)), t, Tsit5())
        @test trace(g, t, Tsit5()).u[end] ≈ sol.u[end]
        @test trace(collect(g), t, Tsit5(); from = GDZ()).u[end] ≈ sol.u[end]
        @test_throws ArgumentError trace(GEO(3.0, 0.0, 0.0), t, Tsit5(); dir = 2)
    end
end


@testitem "find_magequator" begin
    using OrdinaryDiffEqTsit5, Dates, LinearAlgebra
    t = DateTime(2020, 1, 1)
    pos = GEO(3.0, 0.5, 1.2)
    eq = find_magequator(pos, t, Tsit5())
    @test norm(IGRF()(eq.pos, t; from = GEO())) ≈ eq.Bmin
    # IRBEM Fortran e7cecb0 `find_magequator(t, collect(pos); coord = "GEO", kext = 0)`
    @test eq.pos ≈ [3.6137059160487484, 0.7826024395774225, 0.06390538785274343] rtol = 1.0e-3
    @test eq.Bmin ≈ 567.5666905062388 rtol = 1.0e-3

    # open field lines (incl. exactly on the z-axis) -> nothing
    @test isnothing(find_magequator(GEO(0.3, 0.0, 1.5), t, Tsit5()))
    @test isnothing(find_magequator(GEO(0.0, 0.0, 1.5), t, Tsit5()))

    # model native to GSM: positions and field pass through the GSM transform
    struct GSMModel <: GeoCotrans.MagneticFieldModel end
    GeoCotrans.native_csys(::GSMModel) = (GSM(), Cartesian3())
    GeoCotrans.evalmodel(::GSMModel, x, y, z, t) = IGRF()([x, y, z], t; from = GSM()) + [0, 0, -20]
    model = GSMModel()
    tt = DateTime(2001, 1, 1, 2, 3, 4)
    eq = find_magequator(GSM(-4.0, 0.0, 0.5), tt, Tsit5(); model)
    Bmag(r) = norm(model(r, tt; from = GSM(), to = GSM()))
    @test Bmag(eq.pos) ≈ eq.Bmin
    for dir in (1, -1)
        sol = trace(eq.pos, tt, Tsit5(); model, dir, maxs = 0.3)
        @test Bmag(sol.u[end]) > eq.Bmin
    end
end
