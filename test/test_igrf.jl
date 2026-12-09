@testitem "IGRF epochs" begin
    using Dates
    m = IGRF()
    # 2025–2030: IGRF-14 secular variation, g10 changes by 12.6 nT/yr
    @test GeoCotrans.freeze(m, DateTime(2027, 7, 2, 12)).coeffs.g[2] ≈ -29350.0 + 2.5 * 12.6 atol = 0.05
    p = SphericalPoint(GEO, 1.0, 0.5, 0.5)
    @test m(p, DateTime(2030)) isa FrameVector
    @test_throws DomainError m(p, DateTime(2030, 1, 2))
    @test_throws DomainError m(p, DateTime(1964, 12, 31))
    @test_throws ArgumentError m(GEO(3.0, 0.0, 0.0))
    @test_throws ArgumentError m([1.0, 0.5, 0.5], DateTime(2020))
end

@testitem "SphericalHarmonicModel" begin
    using Dates
    using GeoCotrans: SphericalHarmonicModel, GaussCoefficients, IGRF_COEFFS, igrf_ga, igrf_ha, get_coeff, R🜨, ENUBasis
    g, h = igrf_ga[2015], igrf_ha[2015]
    G, H = ([m <= n ? get_coeff(c, n, m) : 0.0 for n in 0:13, m in 0:13] for c in (g, h))
    earth = (; radius = R🜨, frame = GEO)
    packed = SphericalHarmonicModel("IGRF2015", GaussCoefficients(g, h); earth...)
    matrix = SphericalHarmonicModel("IGRF2015", GaussCoefficients(G, H); earth...)
    @test packed.degree == packed.order == 13
    @test SphericalHarmonicModel("axisymmetric", GaussCoefficients(G[:, 1:1], H[:, 1:1]); earth...).order == 0
    @test packed.coeffs[4, 2] == matrix.coeffs[4, 2] == (g = G[5, 3], h = H[5, 3])
    @test_throws BoundsError matrix.coeffs[14, 0]
    @test_throws BoundsError packed.coeffs[1, 2]
    @test_throws BoundsError IGRF_COEFFS(DateTime(2020))[14, 0]
    @test_throws ArgumentError GaussCoefficients(g[2:end], h[2:end])
    p = SphericalPoint(GEO, 1.0, 0.7, 2.0)
    B = IGRF()(p, Date(2015))
    @test packed(p) ≈ B
    @test matrix(p) ≈ B
    @test packed(hcat(collect(Tuple(p)), collect(Tuple(p))); dim = 2, from = (GEO, Spherical)) ≈ hcat(Vector(B), Vector(B))

    snapshot(y) = SphericalHarmonicModel("IGRF$y", GaussCoefficients(igrf_ga[y], igrf_ha[y]); earth...)(p)
    t0, t, t1 = DateTime(2025), DateTime(2027, 7, 2, 12), DateTime(2030)
    α = (t - t0) / (t1 - t0)
    @test IGRF()(p, t) ≈ (1 - α) * snapshot(2025) + α * snapshot(2030)
end

@testitem "Unitful positions" begin
    using Dates, Unitful
    using GeoCotrans: SphericalHarmonicModel, SphericalBasis, IGRF_COEFFS, R🜨
    t = DateTime(2020)
    r, θ, φ = 1.5, 0.7, 2.0
    x = r * R🜨 * u"km"
    m = IGRF()
    @test m(SphericalPoint(GEO, uconvert(u"m", x), θ, φ), t) ≈ m(SphericalPoint(GEO, r, θ, φ), t)
    @test m(SphericalPoint(GSM, x, θ, φ), t) ≈ m([r, θ, φ], t; from = (GSM, Spherical))
    @test_throws ArgumentError m(SphericalPoint(GSM, x, θ, φ), t; from = GEO)
    @test SphericalPoint(GSM, x, θ, φ) ≈ SphericalPoint(GSM, uconvert(u"m", x), θ, φ)
    @test m([x, 0u"km", 2x], t; from = GSM) ≈ m(GSM(r, 0.0, 2r), t)
    @test_throws ArgumentError m([x, 0u"km", 2x], t)
    @test_throws ArgumentError m([x, 0u"km", 2x], t; from = (GSM, Spherical))
    @test m(GeodeticPoint(60.0, 5.0, 100.0u"km"), t) ≈ m(GeodeticPoint(60.0, 5.0, 100.0), t)
    @test transform(GSM, GeodeticPoint(60.0, 5.0, 500.0u"m"), t) ≈ transform(GSM, GeodeticPoint(60.0, 5.0, 0.5), t)
    gsw = GSW([-400.0, -40.0, 0.0])
    @test m(gsw(x, 0u"km", 2x), t) ≈ m(gsw(r, 0.0, 2r), t)
    @test_throws ArgumentError m(gsw(x, 0u"km", 2x), t; from = GEO)
    @test (@inferred SphericalBasis(GSM(x, -x, 2x))) ≈ SphericalBasis(GSM(r, -r, 2r))
    a = GeoCotrans.at(m, t; from = GEO)
    @test a(SphericalPoint(GEO, uconvert(u"m", x), θ, φ)) ≈ m(SphericalPoint(GEO, r, θ, φ), t)
    @test a([x, 0u"km", 2x]) ≈ m(GEO(r, 0.0, 2r), t)
    @test (m + m)(GEO(x, 0u"km", 2x), t) ≈ 2 * m(GEO(r, 0.0, 2r), t)
    other = SphericalHarmonicModel("other", GeoCotrans.freeze(m, t).coeffs; radius = 1.0, frame = GEO)
    @test isnothing(GeoCotrans.reference_radius(m + other))
    @test_throws ArgumentError (m + other)(GEO(x, 0u"km", 2x), t)
end

@testitem "evalsph is -∇V" begin
    using Dates
    using ForwardDiff
    using SatelliteToolboxLegendre: legendre
    using GeoCotrans: evalsph, get_coeff

    # Reference independent of evalsph's fused recursion: V from SatelliteToolboxLegendre, differentiated by AD
    function V(G, H, (r, θ, φ), n, mmax)
        P = legendre(Val(:schmidt), θ, n)
        return sum(
            (1 / r)^(l + 1) * P[l + 1, m + 1] * (get_coeff(G, l, m) * cos(m * φ) + get_coeff(H, l, m) * sin(m * φ))
                for l in 1:n for m in 0:min(l, mmax)
        )
    end
    function B_ref(G, H, r, θ, φ, n, mmax = n)
        dV = ForwardDiff.gradient(x -> V(G, H, x, n, mmax), [r, θ, φ])
        return [-dV[1], -dV[2] / r, -dV[3] / (r * sin(θ))]
    end

    (; g, h) = GeoCotrans.freeze(IGRF(), Date(2015)).coeffs
    G, H = randn(31, 31), randn(31, 31)
    for r in (1.0, 2.5), θ in (1.0e-6, 0.3, π / 4, 2.0, π - 1.0e-6), φ in (0.0, 1.0, 4.0)
        @test evalsph((; g, h), r, θ, φ, 13) ≈ B_ref(g, h, r, θ, φ, 13)
        @test evalsph((; g = G, h = H), r, θ, φ, 30, 7) ≈ B_ref(G, H, r, θ, φ, 30, 7)
        @test evalsph((; g = G, h = H), r, θ, φ, 30, 8) ≈ B_ref(G, H, r, θ, φ, 30, 8)
        @test evalsph((; g, h), big(r), θ, φ, 13) ≈ B_ref(g, h, r, θ, φ, 13)  # generic (non-Float64) path
    end
    @test_throws BoundsError evalsph((; g, h), 1.0, 0.5, 0.5, 14)
    # At the poles B_θ, B_φ are the limits along the meridian φ
    for φ in (0.0, 1.0)
        @test evalsph((; g, h), 1.0, 0.0, φ, 13) ≈ evalsph((; g, h), 1.0, 1.0e-9, φ, 13)
        @test evalsph((; g, h), 1.0, π, φ, 13) ≈ evalsph((; g, h), 1.0, π - 1.0e-9, φ, 13)
    end
end

@testitem "IGRF calculation" begin
    using Dates
    using GeoCotrans: IGRF, R🜨, evalsph, freeze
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
    @test Vector(IGRF(; degree = 1)(p, t)) ≈ evalsph(freeze(model, t).coeffs, r, θ, φ, 1)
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

@testitem "LazyPoly" begin
    using GeoCotrans: LazyPoly
    p = LazyPoly(([1, 2], [3, 4]), 0.5)
    @test p == [2.5, 4.0]
    @test eltype(p) == Float64
end
