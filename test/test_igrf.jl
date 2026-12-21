@testitem "SphericalHarmonicModel" begin
    using Dates
    using GeoCotrans: SphericalHarmonicModel, GaussCoefficients, TimeVaryingGaussCoefficients, IGRF_COEFFS, freeze, at, RE
    (; g, h) = freeze(IGRF(), Date(2015)).coeffs
    earth = (; radius = RE, frame = GEO)
    matrix = SphericalHarmonicModel("IGRF2015", GaussCoefficients(g, h); earth...)
    @test matrix.degree == matrix.order == 13
    field = at(matrix; from = (GEO, Spherical))
    longitudes = [0.0, 2.0]
    @test field.(1.0, 0.7, longitudes) ≈ [matrix(SphericalPoint(GEO, 1.0, 0.7, φ)) for φ in longitudes]
    axisym = SphericalHarmonicModel("axisymmetric", GaussCoefficients(g[:, 1:1], h[:, 1:1]); frame = GEO)
    @test axisym.order == 0
    @test matrix.coeffs[4, 2] == (g = g[5, 3], h = h[5, 3])
    @test_throws BoundsError matrix.coeffs[14, 0]
    @test_throws BoundsError matrix.coeffs[1, 2]
    @test_throws BoundsError IGRF_COEFFS(DateTime(2020))[14, 0]
    p = SphericalPoint(GEO, 1.0, 0.7, 2.0)
    m = IGRF()
    B = m(p, Date(2015))
    @test matrix(p) ≈ B
    @test matrix(hcat(collect(Tuple(p)), collect(Tuple(p))); dim = 2, from = (GEO, Spherical)) ≈ hcat(Vector(B), Vector(B))

    # degree/order truncation matches zeroing higher coefficients
    zeroed(nmax, mmax = nmax) = GaussCoefficients(
        [n <= nmax && m <= mmax ? g[n + 1, m + 1] : 0.0 for n in 0:13, m in 0:13],
        [n <= nmax && m <= mmax ? h[n + 1, m + 1] : 0.0 for n in 0:13, m in 0:13],
    )
    @test axisym(p) ≈ SphericalHarmonicModel("zonal", zeroed(13, 0); frame = GEO)(p)
    @test SphericalHarmonicModel("trunc", GaussCoefficients(g, h); frame = GEO, degree = 3, order = 2)(p) ≈
        SphericalHarmonicModel("zeroed", zeroed(3, 2); frame = GEO)(p)
    @test IGRF(; degree = 1)(p, Date(2015)) ≈ SphericalHarmonicModel("dipole", zeroed(1); frame = GEO)(p)

    snapshot(y) = freeze(m, DateTime(y))(p)
    t0, t, t1 = DateTime(2025), DateTime(2027, 7, 2, 12), DateTime(2030)
    α = (t - t0) / (t1 - t0)
    @test m(p, t) ≈ (1 - α) * snapshot(2025) + α * snapshot(2030)
    @test m(p, DateTime(2030)) isa FrameVector
    @test_throws DomainError m(p, DateTime(2030, 1, 2))
    @test_throws DomainError m(p, DateTime(1964, 12, 31))
    @test_throws ArgumentError m([1.0, 0.5, 0.5], DateTime(2020))

    # a bound field matches the direct call at the coefficients' precision
    for T in (Float64, BigFloat)
        c = GaussCoefficients(T.(g), T.(h))
        model = SphericalHarmonicModel("varying", TimeVaryingGaussCoefficients([t0, t1], [c, c]); frame = GEO)
        B = @inferred at(model, t)(p)
        @test eltype(B) === T
        @test B ≈ model(p, t)
    end
end

@testitem "IGRF calculation" begin
    using Dates
    using GeoCotrans: IGRF
    using GeoCotrans: Spherical, car2sph, sph2car, gdz2sph
    using Chairmarks, LinearAlgebra

    # Test IGRF magnetic field calculation
    r = 1.0
    θ = deg2rad(45)
    φ = deg2rad(45)
    t = Date(2015)
    model = IGRF()
    p = SphericalPoint(GEO, r, θ, φ)
    B = model(p, t)
    B_true = [-45469.44626375856, -21942.539310375545, 2933.49091800253]
    @test Vector(B) ≈ B_true
    @test_throws ArgumentError IGRF(; degree = 14)

    # Cartesian output
    @test model(p, t; to = Cartesian3) ≈ GEO(sph2car(B, [r, θ, φ]))
    @test (@b $model($p, $t; to = Cartesian3)).allocs == 0

    @testset "GeodeticPoint and Array input" begin
        𝐫 = GeodeticPoint(60.39299, 5.32415)
        t = Date(2021, 3, 28)
        B_true = [458.89660058, 14996.72893889, -49019.55372591]
        enu_expected(g) = let lat = g.lat, lon = g.lon, rθφ = gdz2sph(g)
            B_car = sph2car(model(SphericalPoint(GEO, rθφ), t), rθφ)
            e = [-sind(lon), cosd(lon), 0]
            n = [-sind(lat) * cosd(lon), -sind(lat) * sind(lon), cosd(lat)]
            u = [cosd(lat) * cosd(lon), cosd(lat) * sind(lon), sind(lat)]
            GeoCotrans.ENUBasis(g)(e ⋅ B_car, n ⋅ B_car, u ⋅ B_car)
        end
        @test Vector(model(𝐫, t)) ≈ B_true
        # pole rows of a lat/lon grid
        for lat in (90, -90), lon in (0, 45, 200)
            g = GeodeticPoint(lat, lon, 100)
            @test model(g, t) ≈ enu_expected(g) atol = 1.0e-8
        end
        gdz_col = collect(Tuple(𝐫))
        gdz_array = [gdz_col;; gdz_col]
        @test model(gdz_array, [t, t]; dim = 2, from = Geodetic) ≈ [B_true B_true]
        @test model(gdz_array, t; dim = 2, from = Geodetic) ≈ [B_true B_true]
        # `Geodetic` implies GEO, whatever the input frame
        @test Vector(model(transform(GSM, GEO(𝐫), t), t; to = Geodetic)) ≈ B_true
        @test_throws ArgumentError model(𝐫, t; to = (GSM, Geodetic))
    end

    @testset "(GSM, Cartesian3) input" begin
        t = DateTime("1970-01-01T00:01:40")
        r = GSM(1, 2, 3)
        B_true = [-548.8914669609419, -572.8115580345975, -319.8510173486891]
        @test model(r, t) ≈ GSM(B_true)
        @test_throws ArgumentError model(r, t; from = Spherical)
        @test_throws ArgumentError model(typeof(r)[], t; from = GEO)
        # Test (GSM, Spherical) input
        rθφ = car2sph(r)
        in_csys = (GSM, Spherical)
        @test Vector(model(rθφ, t; from = in_csys)) ≈ car2sph(B_true, r)
        @test Vector(model(SphericalPoint(GSM, rθφ), t)) ≈ car2sph(B_true, r)
    end

    @testset "Cartesian input on the polar axis" begin
        t = DateTime(2020)
        for 𝐫 in (GEO(0.0, 0.0, 1.5), GEO(0.0, 0.0, -1.5))
            rθφ = car2sph(𝐫)
            @test model(𝐫, t) ≈ GEO(sph2car(model(rθφ, t; from = (GEO, Spherical)), rθφ))
        end
    end
end
