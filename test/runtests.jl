using Test
using TestItems, TestItemRunner

@run_package_tests

@testitem "JET static analysis" begin
    using JET
    if isdefined(JET, :JET_AVAILABLE) && JET.JET_AVAILABLE  # undefined in the old JET that Julia 1.10 resolves
        @test_call GeoCotrans.workload()
        @test_opt target_modules = (GeoCotrans,) GeoCotrans.workload()
    end
end

@testitem "Frames, points and FrameVectors" begin
    using Dates, LinearAlgebra
    using GeoCotrans: Frame, frame, representation, SVector

    @test isequal(GSW([NaN, 0.0, 0.0]), GSW([NaN, 0.0, 0.0]))
    @test frame(:GSE) === frame(:gse) === frame("gse") === frame("Gse") === GSE
    @test all(f -> frame(Symbol(f)) === f, (GEO, GEI, GSE, GSM, SM, MAG, J2000))
    @test frame("foo") === nothing
    @test repr((GEO, Spherical)) == "(GEO, Spherical)"
    @test repr(GSW([-400.0, 0.0, 0.0])) == "GSW([-400.0, 0.0, 0.0])"

    # points carry frame and representation but are not vectors
    g = GeodeticPoint(; lon = 60, lat = 0, alt = 5)
    (; lat, lon, alt) = g
    @test (lat, lon, alt) == (0, 60, 5)
    @test (frame(g), representation(g)) == (GEO, Geodetic)
    @test g == GeodeticPoint(0.0, 60.0, 5.0) && isequal(g, GeodeticPoint(0.0, 60.0, 5.0)) && hash(g) == hash(GeodeticPoint(0.0, 60.0, 5.0))
    @test g != SphericalPoint(GEO, 0, 60, 5)
    @test !(SphericalPoint(GSM, 2, 0.5, 1) ≈ SphericalPoint(GEO, 2, 0.5, 1))
    @test SphericalPoint(GEO, 2.0, 0.5, 0.0) ≈ SphericalPoint(GEO, 2.0, 0.5, 2π - 1.0e-15)
    @test GeodeticPoint(60.0, 180.0, 0.0) ≈ GeodeticPoint(60.0, -180.0, 1.0e-12)
    @test GeodeticPoint(90.0, 0.0, 100.0) ≈ GeodeticPoint(90.0, 45.0, 100.0)

    v = GEO(1, 2, 3)
    @test sizeof(GEO(1.0, 2.0, 3.0)) == 24
    @test 2v - GEO(1, 1, 1) === GEO(1, 3, 5)
    @test GEO(1, 0, 0) × GEO(0, 1, 0) === GEO(0, 0, 1)
    @test zero(v) === GEO(0, 0, 0) && zero(typeof(v)) === GEO(0, 0, 0)
    @test zero(GSW([-400.0, 0.0, 0.0])(1.0, 2.0, 3.0)) === GSW([-400.0, 0.0, 0.0])(0.0, 0.0, 0.0)
    @test_throws MethodError zero(FrameVector{GSW{Float64}, Float64})
    @test repr("text/plain", v) == "GEO(1, 2, 3)"
    @test v .* 2 === GEO(2, 4, 6) && v .+ GEO(1, 1, 1) === GEO(2, 3, 4)
    @test [v, v] .+ GEO(1, 0, 0) == [GEO(2, 2, 3), GEO(2, 2, 3)]
    @test SphericalPoint.(GEO, [1.0, 2.0], [0.5, 1.0], [0.0, 1.0]) ==
        [SphericalPoint(GEO, 1.0, 0.5, 0.0), SphericalPoint(GEO, 2.0, 1.0, 1.0)]
    @test transform.(Spherical, [GEO(1.0, 0.0, 0.0), GEO(0.0, 1.0, 0.0)]) ==
        [transform(Spherical, GEO(1.0, 0.0, 0.0)), transform(Spherical, GEO(0.0, 1.0, 0.0))]
    @test IGRF().(GEO(1.5, 0.0, 0.0), [DateTime(2020), DateTime(2021)]) isa Vector{FrameVector{Frame{:GEO}, Float64}}
    @test SVector(v) === SVector(1, 2, 3) && SVector{3, Float64}(v) === SVector(1.0, 2.0, 3.0) && Vector(v) == [1, 2, 3] && Tuple(v) === (1, 2, 3)
    @test_throws MethodError rotation(GEO => GSM, DateTime(2020)) * v
    # tagged operands must share the frame; equality and hashing are transitive
    @test_throws ArgumentError v + GSM(1, 2, 3)
    @test dot(v, v) == 14
    @test_throws ArgumentError dot(v, [1, 2, 3])
    @test_throws ArgumentError dot((1, 2, 3), v)
    @test_throws MethodError v + [1, 2, 3]
    @test v != GSM(1, 2, 3) && !(v ≈ GSM(1, 2, 3)) && !(v ≈ SphericalPoint(GEO, 1, 2, 3))
    @test v != [1, 2, 3] && !isequal(v, [1, 2, 3])
    @test_throws MethodError v ≈ [1, 2, 3]
    @test_throws MethodError [v] ≈ [[1, 2, 3]]
    @test [v] ≈ Any[GEO(1.0, 2.0, 3.0)]
    @test length(Set(Any[v, GSM(1, 2, 3), [1, 2, 3]])) == 3
    @test hash(v) == hash(GEO(1.0, 2.0, 3.0)) && v == GEO(1.0, 2.0, 3.0)
    # promotion, conversion, and constructor validation
    @test [v, GEO(1.0, 2.0, 3.0)] isa Vector{FrameVector{Frame{:GEO}, Float64}}
    @test [SphericalPoint(GEO, 1, 0, 0), SphericalPoint(GEO, 1.0, 0.0, 0.0)] isa Vector{SphericalPoint{Frame{:GEO}, Float64}}
    @test [g, GeodeticPoint(0.0, 60.0, 5.0)] isa Vector{GeodeticPoint{Float64}}
    @test GeodeticPoint((0, 60, 5)) === g && GeodeticPoint(g) === g
    @test_throws ArgumentError GeodeticPoint(GEO(0, 60, 5))
    @test_throws MethodError convert(FrameVector{Frame{:GEO}, Float64}, [1, 2, 3])
    @test_throws ArgumentError FrameVector(GEO, GSM(1, 2, 3))
    @test_throws ArgumentError FrameVector(GEO, SphericalPoint(GEO, 2, 0.5, 1))
    @test SphericalPoint(GEO, SphericalPoint(GEO, 2, 0.5, 1)) === SphericalPoint(GEO, 2, 0.5, 1)
    @test_throws ArgumentError SphericalPoint(GEO, SphericalPoint(GSM, 2, 0.5, 1))
    @test_throws ArgumentError SphericalPoint(GEO, GEO(2, 0.5, 1))
    @test GSW(GSE(-400.0, 0.0, 0.0)) == GSW([-400.0, 0.0, 0.0])
    @test_throws ArgumentError GSW(GSM(2, 0.5, 1))
end

@testitem "gse2gsm" begin
    using Dates
    using DimensionalData

    t = Date(2021, 1, 1)

    # Test GSE->GSM transformation
    # Data from Python test case
    data = [
        [775.0, 10.0, -10.0],
        [245.0, -102.0, 251.0],
        [121.0, 545.0, -1.0],
        [304.65, -205.3, 856.1],
        [464.34, -561.55, -356.22],
    ]

    # Convert Unix timestamps to DateTime objects
    timestamps = [
        unix2datetime(1577308800),
        unix2datetime(1577112800),
        unix2datetime(1577598800),
        unix2datetime(1577608800),
        unix2datetime(1577998800),
    ]

    # Create a DimArray with the test data
    da = DimArray(permutedims(hcat(data...)), (Ti(timestamps), Y(1:3)))
    gsm_da = GeoCotrans.gse2gsm(da)

    # Check that the transformation worked correctly
    expected_gsm = [775.0, 11.70357713, -7.93890939]
    @test gsm_da[Ti = 1] ≈ expected_gsm rtol = 1.0e-6

    # scalar time with a dimension type selecting the second dimension
    daT = permutedims(da)
    @test GeoCotrans.gse2gsm(daT, t; dim = Ti) ≈ permutedims(GeoCotrans.gse2gsm(da, t; dim = Ti))

    # field models take times from the container
    X = gsm_da ./ GeoCotrans.RE
    @test parent(IGRF()(X; from = GSM)) ≈ IGRF()(parent(X), timestamps; dim = 1, from = GSM)
end

@testitem "Geodetic to Cartesian" begin
    using GeoCotrans: gdz2car, gdz2sph, car2sph
    using LinearAlgebra
    lat, lon, alt = 60, 5, 0
    𝐫 = gdz2car(lat, lon, alt)
    @test 𝐫 ≈ [0.4998961951811961, 0.043735250018097305, 0.8633345576875061]
    @test gdz2sph(60, -5, 0) ≈ car2sph(gdz2car(60, -5, 0))
    # CoordRefSystems 0.21: `convert(Spherical, convert(Cartesian, GeodeticLatLonAlt{WGS84{2139}}(60, 5, 0)))`, r in RE
    @test gdz2sph(lat, lon, alt) ≈ [0.998576755461624, 0.5265121463723058, deg2rad(5)] rtol = 1.0e-12
    for gdz in ([60, 5, 0], [90, 0, 100], [-90, 0, 100])
        @test GeoCotrans.car2gdz(gdz2car(gdz...)) ≈ gdz atol = 1.0e-6
    end
    @test GeoCotrans.car2gdz(GEO(𝐫)) ≈ [lat, lon, alt] atol = 1.0e-6
    @test_throws ArgumentError GeoCotrans.car2gdz(GSM(𝐫))
    @test_throws ArgumentError gdz2sph(GEO(𝐫))
end


@testitem "geo2mag" begin
    using Dates, Chairmarks
    using GeoCotrans: calc_dipole_geo

    t = DateTime(2001, 1, 1, 2, 3, 4)

    # Test that dipole direction in MAG is along Z-axis
    dipole_geo = calc_dipole_geo(t)
    dipole_mag = rotation(GEO => MAG, t) * dipole_geo
    @test dipole_mag ≈ [0, 0, 1]
    @test (@b calc_dipole_geo($t)).allocs == 0

    # Test vector transformation
    geo = [2.8011944117533565, -2.4048913761357267, 4.5066403602406275]
    mag = GeoCotrans.geo2mag(geo, t)
    r_mag = [2.298686529948157, 1.8997853069109853, 5.004683409035982]
    @test mag ≈ r_mag
end

@testitem "mlt" begin
    using Dates

    # SM azimuth directly defines MLT (time-independent): +X noon, +Y dusk, -X midnight, -Y dawn
    @test magnetic_local_time([SM(1, 0, 5), SM(0, 1, 0), SM(-1, 0, -2), SM(0, -1, 0)]) == [12.0, 18.0, 0.0, 6.0]
    @test magnetic_local_time((0.0, 1.0, 0.0); from = SM) == 18.0

    # External reference (IRBEM) and frame/input dispatch
    r = [2.195517156287977, 2.834061428571752, 0.34759070278576953]
    t = DateTime("2015-02-02T06:12:43")
    mlt = magnetic_local_time(r, t; from = GEO)
    @test mlt ≈ 9.56999052595853 rtol = 1.0e-4
    @test magnetic_local_time(GEO(r...), t) == mlt
    @test magnetic_local_time(GSM(GeoCotrans.geo2gsm(r, t)), t) ≈ mlt
    @test magnetic_local_time(SM(GeoCotrans.geo2sm(r, t))) ≈ mlt
    @test_throws ArgumentError magnetic_local_time(r, t)
    @test_throws ArgumentError magnetic_local_time(GEO(r...), t; from = GSM)
    @test_throws "needs a time" magnetic_local_time(GEO(r...))
end

@testitem "gsm2sm" begin
    using Dates
    using GeoCotrans: calc_dipole_gei

    t = DateTime(2001, 1, 1, 2, 3, 4)
    M = rotation(GSM => SM, t)
    # Test that dipole in GSM transforms to Z-axis in SM
    dipole_gsm = rotation(GEI => GSM, t) * calc_dipole_gei(t)
    dipole_sm = M * dipole_gsm
    @test dipole_sm ≈ [0, 0, 1]
    # Verify dipole tilt angle is consistent with dipole in GSM and reference value
    μ = dipole_tilt(t)
    @test μ ≈ -0.533585131 rtol = 1.0e-4
    @test dipole_gsm ≈ [sin(μ), 0, cos(μ)]

    # Test vector transformation
    gsm = [-5.1, 0.3, 2.8]
    sm = GeoCotrans.gsm2sm(gsm, t)
    sm_geopack_true = [-2.9670092644479498, 0.3, 5.004683409035982]
    @test sm ≈ sm_geopack_true rtol = 1.0e-7
end

@testitem "rotation graph" begin
    using Dates
    using LinearAlgebra

    t = DateTime(2001, 1, 1, 2, 3, 4)

    # identity
    @test rotation(GEI => GEI, t) == I
    @test_throws "no rotation is defined" rotation(GeoCotrans.Frame{:FOO}() => GEO, t)

    frames = (GEI, GEO, GSM, GSE, MAG, SM, J2000)
    for F1 in frames, F2 in frames
        @test rotation(F2 => F1, t) ≈ transpose(rotation(F1 => F2, t))
        for F3 in frames
            @test rotation(F2 => F3, t) * rotation(F1 => F2, t) ≈ rotation(F1 => F3, t)
        end
    end
end

@testitem "at" begin
    using Dates
    using GeoCotrans: at, evalmodel, frame, representation

    t = DateTime(2001, 1, 1, 2, 3, 4)
    x = GSM(3.0, 0.0, 1.0)
    @test at(IGRF(), t)(x) ≈ IGRF()(x, t)
    @test_throws ArgumentError at(IGRF(), t)([3.0, 1.0, 0.5])
    @test_throws ArgumentError at(IGRF(), t)(3.0, 1.0, 0.5)
    a = at(IGRF(), t; from = GSM)
    @test a(3, 0.0, 1.0; to = GEO) ≈ IGRF()(x, t; to = GEO)
    native = (frame(a), representation(a))
    @test Vector(a([3.0, 0.5, 1.0]; from = native)) ≈ evalmodel(IGRF(), 3.0, 0.5, 1.0, t)
    @test a([3.0, 0.0, 1.0]) ≈ IGRF()(x, t)
    @test a(GEO(1.5, 0.5, -0.5)) ≈ IGRF()(GEO(1.5, 0.5, -0.5), t)
    @test a(GEO(1.5, 0.5, -0.5); to = GSM) ≈ IGRF()(GEO(1.5, 0.5, -0.5), t; to = GSM)
    s = SphericalPoint(GSM, 3.0, 0.5, 1.0)
    @test a(s) ≈ IGRF()(s, t)
    A = [3.0 4.0; 0.0 0.5; 1.0 1.5]
    expected = hcat((Vector(IGRF()(p, t; from = GSM)) for p in eachcol(A))...)
    @test a(A; dim = 2) ≈ expected
    @test_throws DimensionMismatch a(ones(4, 2); dim = 2)
    @test a(permutedims(A); dim = 1) ≈ permutedims(expected)
    gsm = [GSM(c) for c in eachcol(A)]
    @test IGRF()(gsm, t) ≈ at(IGRF(), t).(gsm) ≈ a.(gsm)
    @test IGRF()([s, SphericalPoint(GEO, 3.0, 0.5, 1.0)], t; from = Spherical) ≈ [IGRF()(s, t), IGRF()(SphericalPoint(GEO, 3.0, 0.5, 1.0), t)]
    @test_throws ArgumentError IGRF()(A, t; dim = 2)
end

@testitem "model sum" begin
    using Dates
    using GeoCotrans: at, frame, representation, SA, MagneticFieldModel

    mutable struct LinearField{F} <: MagneticFieldModel
        f::F
        freezes::Int
    end
    LinearField(f) = LinearField(f, 0)
    GeoCotrans.frame(m::LinearField) = m.f
    GeoCotrans.freeze(m::LinearField, t) = (m.freezes += 1; m)
    GeoCotrans.evalmodel(::LinearField, x, y, z, t) = SA[x, 2y, 3z]

    t = DateTime(2001, 1, 1, 2, 3, 4)
    m, l = IGRF(), LinearField(GSM)
    s = m + l + m
    terms(r, t; kw...) = 2 * m(r, t; kw...) + l(r, t; kw...)
    r = [1.2, 0.3, -0.5]
    @test isnothing(frame(s)) && isnothing(representation(s))
    @test frame(m + m) === GEO && representation(m + m) === Spherical
    @test_throws ArgumentError s(r, t)
    @test (m + l)(GSM(r...), t) ≈ (l + m)(GSM(r...), t)
    @test s(GSM(r...), t; to = (GEO, Spherical)) ≈ terms(GSM(r...), t; to = (GEO, Spherical))
    @test at(s, t; from = GSM)(r; to = GEO) ≈ terms(r, t; from = GSM, to = GEO)
    bound, framed = at(s, t), at(s, t; from = GEO)
    expected = terms(r, t; from = GSM)
    calls = l.freezes
    @test only(bound.([GSM(r...)])) ≈ expected
    @test at(framed; from = GSM)(r) ≈ expected
    @test l.freezes == calls
    @test_throws ArgumentError at(framed, t + Day(1))

    struct DeferredFrame{F} <: MagneticFieldModel
        frames::F
    end
    GeoCotrans.freeze(d::DeferredFrame, t) = LinearField(d.frames[t])

    t1 = t + Hour(1)
    f0, f1 = GSW([-400.0, -20.0, 5.0]), GSW([-400.0, -30.0, 5.0])
    d, p = DeferredFrame(Dict(t => f0, t1 => f1)), GEO(r...)
    b0 = LinearField(f0)(p, t)
    b1 = LinearField(f1)(p, t1)
    @test (@inferred d(p, t)) ≈ b0
    @test (d + m)([r r], [t, t1]; dim = 2, from = GEO) ≈ hcat(Vector(b0 + m(p, t)), Vector(b1 + m(p, t1)))

    unframed = LinearField(nothing)
    @test_throws ArgumentError unframed(p, t)
    @test_throws ArgumentError at(unframed, t; from = GEO)
end

@testitem "SphericalGrid" begin
    using Dates
    using GeoCotrans: at, frame, representation, MagneticFieldModel, SA

    # stands in for an external field model, native to GSM
    struct LinearGSM <: MagneticFieldModel end
    GeoCotrans.frame(::LinearGSM) = GSM
    GeoCotrans.evalmodel(::LinearGSM, x, y, z, t) = SA[x, 2y, 3z]

    t = DateTime(2001, 1, 1, 2, 3, 4)
    θs, φs = range(0, π, 5), range(-π, π, 7)
    surface = [(1 - 0.00335 * cos(θ)^2, θ) for θ in θs]  # flattened Earth
    lats, lons = Float32[60, 0, -45], Float32[-120, 5, 90]  # axes as read from a data file
    cases = (
        "global map" => (SphericalGrid(GEO, 1.0, θs, φs), [SphericalPoint(GEO, 1.0, θ, φ) for θ in θs, φ in φs]),
        "GSM volume" => (SphericalGrid(GSM, [2, 5], θs, φs), [SphericalPoint(GSM, r, θ, φ) for r in [2, 5], θ in θs, φ in φs]),
        "ellipsoid" => (SphericalGrid(GEO, surface, φs), [SphericalPoint(GEO, r, θ, φ) for (r, θ) in surface, φ in φs]),
        "Float32 axes" => (
            SphericalGrid(GEO, 1.0, deg2rad.(90 .- lats), deg2rad.(lons)),
            [SphericalPoint(GEO, 1.0, deg2rad(90 - lat), deg2rad(lon)) for lat in lats, lon in lons],
        ),
    )
    @testset "$name" for (name, (grid, points)) in cases
        for model in (IGRF(), IGRF() + LinearGSM()), to in (nothing, GSM, Geodetic)
            B, ref = model(grid, t; to), at(model, t).(points; to)
            @test B ≈ ref
        end
    end

    # a field bound to one frame accepts grids in another; an explicit `from` must match the grid
    grid, points = last(cases[2])
    @test (frame(grid), representation(grid), size(grid)) == (GSM, Spherical, (2, 5, 7))
    @test repr(grid) == "SphericalGrid(GSM, size=(2, 5, 7))"
    field = at(IGRF(), t; from = GEO)
    @test field(grid) ≈ field.(points)
    @test_throws ArgumentError field(grid; from = GEO)
end

@testitem "GSW" begin
    using Dates
    using LinearAlgebra

    t = DateTime(2015, 4, 15, 7, 5)
    @test rotation(GSM => GSW([-400, 0, 0]), t) ≈ I
    # Tsyganenko's 2015_OMNI_5m_with_GEO_RBF_TA17_drivers.dat: IMF (5.88, -7.21, -0.84) nT and tilt 0.0560 in GSW of
    # OMNI's V (without Earth's orbital motion) from OMNI's Bx (GSE), By, Bz (GSM) and V (GSE)
    f = GSW([-416.5, -44.6, 0.5])
    @test transform(GSM => f, [6.61, -6.56, -0.68], t) ≈ [5.88, -7.21, -0.84] atol = 0.02
    @test rotation(f => f, t) ≈ I
    R32 = @inferred rotation(GSE => GSW(Float32[-416.5, -44.6, 0.5]), t)
    @test R32 ≈ rotation(GSE => GSW(Float64.(Float32[-416.5, -44.6, 0.5])), t) rtol = 1.0e-14
    @test dipole_tilt(t, f) ≈ 0.0560 atol = 1.0e-4
    @test dipole_tilt(t, GSM) == dipole_tilt(t)
end

@testitem "transform interface" begin
    using Dates
    using GeoCotrans: Frame, ENUBasis, SphericalBasis
    using LinearAlgebra
    using DimensionalData

    t = DateTime(2001, 1, 1, 2, 3, 4)
    R = rotation(GEI => GSM, t)

    x = [1.0, 2.0, 3.0]
    @test transform(GEI => GSM, x, t) ≈ R * x
    @test transform(GEI => GSM, Tuple(x), t) ≈ R * x

    # FrameVector: frame inferred from tagged vector
    gei = GEI(1.0, 2.0, 3.0)
    gsm = transform(GSM, gei, t)
    @test gsm isa FrameVector{Frame{:GSM}} && gsm ≈ GeoCotrans.gei2gsm(gei, t)
    @test transform(GEI => GSM, gei, t) === gsm

    # GSW tagged vectors preserve frame through transform
    gsw_frame = GSW([-400.0, -40.0, 0.0])
    v_gsw = transform(gsw_frame, gsm, t)
    @test v_gsw isa FrameVector{typeof(gsw_frame)}
    @test gsw_frame(1, 2, 3) + GSW([-400, -40, 0])(1, 2, 3) == gsw_frame(2, 4, 6)
    @test transform(GSM, v_gsw, t) ≈ gsm
    @test_throws ArgumentError transform(GSW([-500.0, 0.0, 0.0]) => GSM, v_gsw, t)

    # non-Cartesian representations are converted first
    g = GeodeticPoint(60.0, 5.0, 100.0)
    g_raw = collect(Tuple(g))
    @test transform(GEO => GSM, g, t) ≈ GSM(GeoCotrans.geo2gsm(GeoCotrans.gdz2car(g), t))
    s_gei = SphericalPoint(GEI, 2.0, 0.5, 1.0)
    @test transform(GEI => GSM, s_gei, t) ≈ GSM(R * sph2car(2.0, 0.5, 1.0))
    @test transform((GSM, Spherical), gei, t) ≈ SphericalPoint(GSM, car2sph(R * x))
    @test GEI(s_gei) ≈ GEI(sph2car(2.0, 0.5, 1.0))
    g_gsm = GeoCotrans.geo2gsm(GeoCotrans.gdz2car(g), t)
    g_back = transform(Geodetic, GSM(g_gsm), t)
    @test g_back ≈ g
    # raw components take the spec's representation
    @test transform(Geodetic => GSM, g_raw, t) ≈ g_gsm
    @test transform(GEI => (GSM, Spherical), x, t) ≈ car2sph(R * x)
    @test transform(GSM => Spherical, x) ≈ car2sph(x)
    @test transform(Spherical, gei) ≈ SphericalPoint(GEI, car2sph(gei))
    @test transform(GEO => Geodetic, [x x]; dim = 2) ≈ hcat(GeoCotrans.car2gdz(x), GeoCotrans.car2gdz(x))
    @test transform(GEO => Geodetic, [x, x]) ≈ [GeoCotrans.car2gdz(x), GeoCotrans.car2gdz(x)]
    @test_throws "needs a time" transform(GSM, gei)
    @test_throws "needs a time" rotation(GEO => MAG)
    @test_throws ArgumentError transform(Spherical, ENUBasis(g)(1, 2, 3))
    @test transform(Geodetic => GSM, [g_raw g_raw], t; dim = 2) ≈ [g_gsm g_gsm]
    @test transform(GSM => Geodetic, [g_gsm g_gsm], [t, t]; dim = 2) ≈ [g_raw g_raw]

    # local bases: IGRF's own ENU and spherical outputs as references
    m = IGRF()
    enu = ENUBasis(g)
    B_enu, B_gsm = m(g, t), m(g, t; to = GSM)
    @test B_enu isa FrameVector{<:ENUBasis} && B_gsm isa FrameVector{Frame{:GSM}}
    @test transform(GSM, B_enu, t) ≈ B_gsm
    B_rt = m(GSM(g_gsm), t; to = Geodetic)
    @test B_enu ≈ B_rt
    @test_throws "transform" B_enu - B_rt
    @test isapprox(B_enu - m(GSM(g_gsm), t; to = enu), zero(B_enu); atol = 1.0e-5)
    @test transform(GSM, m(g_gsm, t; from = GSM, to = (GSE, Spherical)), t) ≈ m(GSM(g_gsm), t)
    s_geo = SphericalPoint(GEO, 1.5, 0.5, -0.5)
    @test transform(SphericalBasis(s_geo) => GSM, m(s_geo, t), t) ≈ m(s_geo, t; to = GSM)
    @test SphericalBasis(GEO(s_geo)) ≈ SphericalBasis(s_geo) && SphericalBasis(g) ≈ SphericalBasis(GEO(g))
    @test ENUBasis(60, 5) == ENUBasis(60.0, 5.0) && hash(ENUBasis(60, 5)) == hash(ENUBasis(60.0, 5.0))
    @test ENUBasis(60.0, 180.0) ≈ ENUBasis(60.0, -180.0)
    # Float32 parameters: exact Float64 rotation of those angles, compared at Float32 tolerance
    @test rotation(ENUBasis(30.1f0, 40.3f0) => GEO) ≈ rotation(ENUBasis(Float64(30.1f0), Float64(40.3f0)) => GEO) rtol = 1.0e-14
    @test ENUBasis(30.1f0, 40.3f0) ≈ ENUBasis(30.1, 40.3)
    @test !isapprox(SphericalBasis(gsw_frame, 0.5, 1.0), SphericalBasis(GSW([-401.0, -40.0, 0.0]), 0.5, 1.0); atol = 10.0)
    @test (@inferred rotation(SphericalBasis(gsw_frame, 0.5f0, 1.0f0) => SphericalBasis(gsw_frame, 0.7f0, 1.2f0))) ≈
        rotation(SphericalBasis(GEO, 0.5f0, 1.0f0) => SphericalBasis(GEO, 0.7f0, 1.2f0))
    @test_throws ArgumentError transform(enu, g, t)
    @test_throws ArgumentError m(B_enu, t)
    @test_throws ArgumentError magnetic_local_time(B_enu, t)

    tagged = only(transform(GSM, [g], t))
    @test tagged isa FrameVector{Frame{:GSM}} && tagged ≈ GSM(g_gsm)
    @test transform(GSM, [v_gsw], [t]) ≈ [gsm]
    @test_throws ArgumentError transform(GSE => GSM, [gei], t)
    @test_throws ArgumentError transform(GSE => GSM, FrameVector[gei], t)  # tags behind an abstract eltype
    @test_throws ArgumentError transform(GSE => GSM, Any[gei, gei, gei], t)
    @test_throws ArgumentError sph2car(GEO(1, 2, 3))
    @test_throws ArgumentError car2sph(SphericalPoint(GEO, 1, 0.5, 1))

    # frame and representation mismatch are caught
    @test_throws ArgumentError transform(GSE => GSM, gei, t)
    @test_throws ArgumentError transform((GEO, Spherical) => GSM, g, t)
    @test_throws "missing reference frame" transform(Spherical => GSM, [1.0, 0.0, 0.0], t)

    # identity
    @test transform(GEI => GEI, x, t) isa GeoCotrans.SVector{3} && transform(GEI => GEI, x, t) == x

    # matrix path: scalar time builds rotation once
    A = rand(3, 5)
    @test transform(GEI => GSM, A, t; dim = 2) ≈ R * A

    # matrix path: per-sample times
    ts = [t + Hour(i) for i in 0:4]
    B = transform(GEI => GSM, A, ts; dim = 2)
    @test B ≈ stack(rotation(GEI => GSM, ti) * v for (v, ti) in zip(eachcol(A), ts))

    # matrix path: dim = 1
    A1 = permutedims(A)
    @test transform(GEI => GSM, A1, t; dim = 1) ≈ A1 * R'
    @test transform(GEI => GSM, A1, ts; dim = 1) ≈ permutedims(B)

    # vectors of vectors: one sample per element
    vs = [A[:, i] for i in 1:3]
    @test transform(GEI => GSM, vs, t) ≈ [R * v for v in vs]
    @test transform(GEI => GSM, vs, ts[1:3]) ≈ [rotation(GEI => GSM, ti) * v for (v, ti) in zip(vs, ts[1:3])]

    # keyed containers keep their axes with a single time
    v = DimArray(x, Y(1:3))
    @test transform(GEI => GSM, v, t) == DimArray(R * x, Y(1:3))
    da = DimArray(A1, (Ti(ts), Y(1:3)))
    @test transform(GEI => GSM, da, t) == DimArray(permutedims(R * A), (Ti(ts), Y(1:3)))

    # time-indexed DimVector of tagged points; non-time axes are not mistaken for times
    dv = DimArray([GEO(A[:, i]) for i in 1:5], Ti(ts))
    @test transform(GSM, dv) ≈ DimArray([transform(GSM, GEO(A[:, i]), ts[i]) for i in 1:5], Ti(ts))
    @test magnetic_local_time(dv) ≈ DimArray([magnetic_local_time(GEO(A[:, i]), ts[i]) for i in 1:5], Ti(ts))
    @test IGRF()(dv) ≈ DimArray([IGRF()(GEO(A[:, i]), ts[i]) for i in 1:5], Ti(ts))
    de = DimArray(A1, (Dim{:Epoch}(ts), Y(1:3)))
    @test transform(GEI => GSM, de; dim = 1) ≈ DimArray(transform(GEI => GSM, A1, ts; dim = 1), (Dim{:Epoch}(ts), Y(1:3)))
    @test_throws ArgumentError transform(GEI => GSM, A1; dim = 1)
    @test_throws ArgumentError transform(GEI => GSM, DimArray(A1, (Ti(1:5), Y(1:3))))
end

@testitem "Aqua" begin
    using Aqua
    Aqua.test_all(GeoCotrans; persistent_tasks = false)
end

@testitem "J2000" begin
    using Dates, LinearAlgebra
    x = normalize([1.0, 2.0, 3.0])
    arcsec(a, b) = rad2deg(acos(clamp(dot(normalize(a), normalize(b)), -1, 1))) * 3600
    # IRBEM Fortran e7cecb0 `coord_trans("J2000", "GEI", t, x)`: IAU 1976 precession, full IAU 1980 nutation.
    # Precession alone reaches ~1000″ by these dates
    ref = (
        DateTime(1985, 3, 1) => [0.2702382632081289, 0.5335923814770139, 0.801405297916069],
        DateTime(2000, 1, 1, 12) => [0.2673158741653187, 0.534528373316755, 0.801761586469803],
        DateTime(2026, 7, 4, 5) => [0.26198929418336253, 0.5360711560245921, 0.8024894550159279],
    )
    for (t, y) in ref
        @test arcsec(transform(J2000 => GEI, x, t), y) < 0.5
    end
end
