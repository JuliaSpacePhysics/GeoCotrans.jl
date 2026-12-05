@testitem "get_dipole_terms" begin
    using Dates
    using GeoCotrans: calc_dipole_angle, get_dipole_terms

    # Test with known IGRF coefficients from a specific date
    t = DateTime(2015)
    (; g, h) = GeoCotrans.freeze(IGRF(), t).coeffs

    result = get_dipole_terms(g, h)

    # Verify b0 (dipole strength) is physically reasonable for Earth (~30,000 nT)
    @test 29800 < result.b0 < 30000
    # Verify offset terms (x0, y0, z0) are small compared to Earth's radius
    # These represent the dipole offset in Earth radii, should be << 1
    @test abs(result.x0) < 0.1
    @test abs(result.y0) < 0.1
    @test abs(result.z0) < 0.1

    @test calc_dipole_angle(-30000.0, -1500.0, 5000.0)[2] ≈ atan(-5000.0, 1500.0)
    @test calc_dipole_angle(-30000.0, 1500.0, -5000.0)[2] ≈ atan(5000.0, -1500.0)

end

@testitem "calc_dipole_geo" begin
    using Dates
    using LinearAlgebra
    using GeoCotrans: calc_dipole_geo, dipole_tilt

    @test dipole_tilt(DateTime(2001, 1, 1, 2, 3, 4)) ≈ -0.533585131 rtol = 1.0e-4

    # Test dipole direction calculation
    t = Date(2015)
    dipole_dir = calc_dipole_geo(t)

    # Verify it's a unit vector
    @test norm(dipole_dir) ≈ 1.0
    # Verify components are reasonable (dipole is tilted ~10-11 degrees from rotation axis)
    # z-component should be dominant (close to 1) since dipole is nearly aligned with rotation axis
    @test 0.98 < dipole_dir[3] < 1.0

    using Chairmarks

    @test (@b calc_dipole_geo($t)).allocs == 0
end
