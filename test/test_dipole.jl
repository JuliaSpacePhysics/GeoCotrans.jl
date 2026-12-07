@testitem "calc_dipole_angle" begin
    using GeoCotrans: calc_dipole_angle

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
